#!/usr/bin/env python3
"""Offline Sequence Until replay and reshuffled-replicate coverage evaluator.

Mirrors the exact stopping rule implemented in src/sequence_until.c:
  - Taxon grouping via --taxon-map or TAXON|contig prefix in --ref FASTA
  - Simultaneous Bonferroni-adjusted Wilson confidence intervals across all K taxa
  - Per-taxon delta-method variance in --unit samples mode (exact pore-time weighting)
  - Mapped-taxa-only split-half stationarity guard (G-test in reads mode;
    Rao-Scott per-taxon variance chi^2 test in samples mode)

Subcommands:
  replay     Replay the stopping rule on a non-SU PAF in stream order and optionally
             assert exact prefix equality against a C --sequence-until PAF.
  reshuffle  Estimate stop-point distribution and empirical within-tolerance coverage
             by randomly reshuffling (or bootstrapping) real held-out PAF outcomes.
"""

import argparse
import math
import random
import statistics
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple


def norm_ppf(p: float) -> float:
    """Acklam's rational approximation to standard normal inverse CDF (matches C)."""
    a = (
        -3.969683028665376e+01,  2.209460984245205e+02,
        -2.759285104469687e+02,  1.383577518672690e+02,
        -3.066479806614716e+01,  2.506628277459239e+00,
    )
    b = (
        -5.447609879822406e+01,  1.615858368580409e+02,
        -1.556989798598866e+02,  6.680131188771972e+01,
        -1.328068155288572e+01,
    )
    c = (
        -7.784894002430293e-03, -3.223964580411365e-01,
        -2.400758277161838e+00, -2.549732539343734e+00,
         4.374664141464968e+00,  2.938163982698783e+00,
    )
    d = (
         7.784695709041462e-03,  3.224671290700398e-01,
         2.445134137142996e+00,  3.754408661907416e+00,
    )
    plow = 0.02425
    phigh = 1.0 - plow
    if p <= 0.0:
        return -1e9
    if p >= 1.0:
        return 1e9
    if p < plow:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) / \
               ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0)
    if p > phigh:
        q = math.sqrt(-2.0 * math.log(1.0 - p))
        return -(((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) / \
                 ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0)
    q = p - 0.5
    r = q * q
    return (((((a[0]*r + a[1])*r + a[2])*r + a[3])*r + a[4])*r + a[5]) * q / \
           (((((b[0]*r + b[1])*r + b[2])*r + b[3])*r + b[4])*r + 1.0)


def chi2_upper_crit(df: int, alpha: float) -> float:
    if df <= 0 or alpha <= 0.0:
        return 1e30
    if df == 1:
        z = norm_ppf(1.0 - alpha * 0.5)
        return z * z
    if df == 2:
        return -2.0 * math.log(alpha)
    z = norm_ppf(1.0 - alpha)
    h = 2.0 / (9.0 * df)
    t = 1.0 - h + z * math.sqrt(h)
    return df * t * t * t if t > 0.0 else 0.0


def wilson_ci(c: float, n: float, z: float) -> Tuple[float, float]:
    if n <= 0.0:
        return 0.0, 1.0
    p = min(1.0, max(0.0, c / n))
    z2 = z * z
    denom = 1.0 + z2 / n
    mid = (p + z2 / (2.0 * n)) / denom
    rad = max(0.0, p * (1.0 - p) / n + z2 / (4.0 * n * n))
    hw = (z / denom) * math.sqrt(rad)
    return max(0.0, mid - hw), min(1.0, mid + hw)


def weighted_prop_var(w_k: float, b_k: float, s_tot: float, b_tot: float) -> float:
    if s_tot <= 0.0:
        return 0.0
    pk = w_k / s_tot
    num = b_k * (1.0 - 2.0 * pk) + b_tot * pk * pk
    return (num / (s_tot * s_tot)) if num > 0.0 else 0.0


def load_taxa_mapping(ref_fa: Optional[str], taxon_map: Optional[str]) -> Tuple[List[str], Dict[str, int]]:
    """Build (taxon_names, contig_to_tid) matching ri_su_init() order."""
    tmap: Dict[str, str] = {}
    if taxon_map:
        with open(taxon_map, "rt") as fh:
            for ln in fh:
                s = ln.strip()
                if not s or s.startswith("#"):
                    continue
                parts = s.split("\t")
                if len(parts) < 2:
                    parts = s.split()
                if len(parts) >= 2:
                    tmap[parts[0]] = parts[1]

    contigs: List[str] = []
    if ref_fa:
        with open(ref_fa, "rt") as fh:
            for ln in fh:
                if ln.startswith(">"):
                    contigs.append(ln[1:].strip().split()[0])
    elif tmap:
        contigs = list(tmap.keys())
    else:
        sys.exit("ERROR: Provide --ref FASTA and/or --taxon-map TSV.")

    has_pipe = any("|" in c for c in contigs)
    taxa: List[str] = []
    t2id: Dict[str, int] = {}
    c2tid: Dict[str, int] = {}
    for c in contigs:
        if c in tmap:
            t = tmap[c]
        elif has_pipe and "|" in c:
            t = c.split("|", 1)[0]
        else:
            t = c
        if t not in t2id:
            t2id[t] = len(taxa)
            taxa.append(t)
        c2tid[c] = t2id[t]
    return taxa, c2tid


def load_paf_outcomes(paf_path: str, c2tid: Dict[str, int]) -> List[Tuple[int, int]]:
    """Return list of (tid or -1 if unmapped, sl_samples) in PAF order."""
    outcomes: List[Tuple[int, int]] = []
    with open(paf_path, "rt") as fh:
        for ln in fh:
            if not ln.strip():
                continue
            c = ln.rstrip("\n").split("\t")
            sl = 1
            for tok in c[12:]:
                if tok.startswith("sl:i:"):
                    sl = max(1, int(tok[5:]))
                    break
            if c[5] == "*" or c[5] not in c2tid:
                outcomes.append((-1, sl))
            else:
                outcomes.append((c2tid[c[5]], sl))
    return outcomes


def run_rule(
    outcomes: List[Tuple[int, int]],
    n_taxa: int,
    rel_tol: float = 0.20,
    min_abund: float = 0.01,
    alpha: float = 0.05,
    drift_alpha: float = 0.01,
    min_reads: int = 1000,
    test_freq: int = 500,
    use_samples: bool = False,
):
    """Exact replica of ri_su_update() over a stream of (tid, n_samples) pairs."""
    K = n_taxa
    z = norm_ppf(1.0 - alpha / (2.0 * K))
    tw = [0.0] * K
    tw2 = [0.0] * K
    tn = [0] * K
    tot_r = 0
    m_r = 0
    u_r = 0
    tot_w = 0.0
    tot_w2 = 0.0
    snaps = []
    drift_holds = 0
    stopped = False

    for tid, nsamp in outcomes:
        w = float(nsamp if nsamp > 0 else 1) if use_samples else 1.0
        tot_r += 1
        if tid >= 0:
            m_r += 1
            tn[tid] += 1
            tw[tid] += w
            tw2[tid] += w * w
            tot_w += w
            tot_w2 += w * w
        else:
            u_r += 1

        if (tot_r % test_freq) != 0:
            continue
        snaps.append((list(tw), list(tw2), list(tn)))

        if tot_r < min_reads or m_r < 100 or tot_w <= 0.0:
            continue
        n_kish = (tot_w * tot_w) / tot_w2 if use_samples else float(m_r)
        if n_kish < 100.0:
            continue

        ok = True
        for i in range(K):
            pk = tw[i] / tot_w
            if not use_samples:
                ne = float(m_r)
            elif tn[i] == 0 or pk <= 0.0 or pk >= 1.0:
                ne = n_kish
            else:
                vk = weighted_prop_var(tw[i], tw2[i], tot_w, tot_w2)
                ne = (pk * (1.0 - pk) / vk) if vk > 0.0 else n_kish
                if tn[i] < 2 and n_kish < ne:
                    ne = n_kish
            lo, hi = wilson_ci(pk * ne, ne, z)
            if hi < min_abund:
                continue
            if pk <= 0.0 or max(hi - pk, pk - lo) > rel_tol * pk:
                ok = False
                break
        if not ok:
            continue

        drift = False
        if drift_alpha > 0.0 and len(snaps) >= 2 and K >= 2:
            cur = len(snaps) - 1
            half = cur // 2
            wa, b2a, na = snaps[half]
            wc, b2c, nc = snaps[cur]
            wb = [max(0.0, wc[i] - wa[i]) for i in range(K)]
            b2b = [max(0.0, b2c[i] - b2a[i]) for i in range(K)]
            nb = [max(0, nc[i] - na[i]) for i in range(K)]
            sa = sum(x for x in wa if x > 0.0)
            sb = sum(x for x in wb if x > 0.0)
            ba = sum(b2a[i] for i in range(K) if wa[i] > 0.0)
            bb = sum(b2b[i] for i in range(K) if wb[i] > 0.0)
            if sa > 0.0 and sb > 0.0:
                if not use_samples:
                    tot = sa + sb
                    g = 0.0
                    act = 0
                    for i in range(K):
                        cs = wa[i] + wb[i]
                        if cs < 5.0:
                            continue
                        act += 1
                        ea = sa * cs / tot
                        eb = sb * cs / tot
                        if wa[i] > 0.0 and ea > 0.0:
                            g += 2.0 * wa[i] * math.log(wa[i] / ea)
                        if wb[i] > 0.0 and eb > 0.0:
                            g += 2.0 * wb[i] * math.log(wb[i] / eb)
                    if act >= 2 and g > chi2_upper_crit(act - 1, drift_alpha):
                        drift = True
                else:
                    s_tot = sa + sb
                    q = 0.0
                    act = 0
                    for i in range(K):
                        if na[i] + nb[i] < 5:
                            continue
                        pa = wa[i] / sa
                        pb = wb[i] / sb
                        pbar = (wa[i] + wb[i]) / s_tot
                        va = weighted_prop_var(wa[i], b2a[i], sa, ba)
                        vb = weighted_prop_var(wb[i], b2b[i], sb, bb)
                        if va + vb <= 0.0:
                            continue
                        act += 1
                        q += (1.0 - pbar) * ((pa - pb) ** 2) / (va + vb)
                    if act >= 2 and q > chi2_upper_crit(act - 1, drift_alpha):
                        drift = True
        if drift:
            drift_holds += 1
            continue

        stopped = True
        break

    n_kish_final = ((tot_w * tot_w) / tot_w2) if (use_samples and tot_w2 > 0.0) else float(m_r)
    phats = [(tw[i] / tot_w if tot_w > 0.0 else 0.0) for i in range(K)]
    return {
        "stopped": stopped,
        "total_reads": tot_r,
        "mapped_reads": m_r,
        "unmapped_reads": u_r,
        "n_eff_kish": n_kish_final,
        "drift_holds": drift_holds,
        "phats": phats,
        "taxon_n": tn,
        "taxon_w": tw,
        "taxon_w2": tw2,
        "tot_w": tot_w,
        "tot_w2": tot_w2,
    }


def _strip_mt(path: str) -> List[str]:
    out = []
    with open(path, "rt") as fh:
        for ln in fh:
            if not ln.strip():
                continue
            out.append("\t".join(x for x in ln.rstrip("\n").split("\t") if not x.startswith("mt:f:")))
    return out


def cmd_replay(args) -> None:
    taxa, c2tid = load_taxa_mapping(args.ref, args.taxon_map)
    outcomes = load_paf_outcomes(args.paf, c2tid)
    use_samples = (args.unit == "samples")
    res = run_rule(
        outcomes, len(taxa),
        rel_tol=args.rel_tol, min_abund=args.min_abund, alpha=args.alpha,
        drift_alpha=args.drift_alpha, min_reads=args.min_reads, test_freq=args.test_freq,
        use_samples=use_samples,
    )
    status = "STOP triggered" if res["stopped"] else "Stream ended (criterion not reached)"
    unm_pct = 100.0 * res["unmapped_reads"] / res["total_reads"] if res["total_reads"] else 0.0
    print(
        f"[replay] {status} after {res['total_reads']} total reads "
        f"({res['mapped_reads']} mapped, {res['unmapped_reads']} unmapped [{unm_pct:.2f}%], "
        f"n_eff_kish={res['n_eff_kish']:.1f}, unit={args.unit}, K={len(taxa)}, "
        f"rel_tol={args.rel_tol:.3f}, min_abund={args.min_abund:.4f}, alpha={args.alpha:.3f}, "
        f"drift_holds={res['drift_holds']})"
    )
    z = norm_ppf(1.0 - args.alpha / (2.0 * len(taxa)))
    ci_pct = 100.0 * (1.0 - args.alpha)
    for i, t in enumerate(taxa):
        pk = res["phats"][i]
        if not use_samples:
            ne = float(res["mapped_reads"])
        elif res["taxon_n"][i] == 0 or pk <= 0.0 or pk >= 1.0:
            ne = res["n_eff_kish"]
        else:
            vk = weighted_prop_var(res["taxon_w"][i], res["taxon_w2"][i], res["tot_w"], res["tot_w2"])
            ne = (pk * (1.0 - pk) / vk) if vk > 0.0 else res["n_eff_kish"]
            if res["taxon_n"][i] < 2 and res["n_eff_kish"] < ne:
                ne = res["n_eff_kish"]
        lo, hi = wilson_ci(pk * ne, ne, z)
        print(f"  taxon {t:24s} : {pk:.4f} ({100*pk:5.2f}%, {ci_pct:.0f}% sim-CI [{100*lo:5.2f}%, {100*hi:5.2f}%], n={res['taxon_n'][i]}, n_eff={ne:.1f})")

    if args.su_paf:
        c_lines = _strip_mt(args.su_paf)
        py_prefix = _strip_mt(args.paf)[:res["total_reads"]]
        ok = (c_lines == py_prefix)
        print(f"[verify] c_lines={len(c_lines)} py_stop={res['total_reads']} exact_prefix_match={ok}")
        if not ok:
            sys.exit(1)


def cmd_reshuffle(args) -> None:
    taxa, c2tid = load_taxa_mapping(args.ref, args.taxon_map)
    outcomes = load_paf_outcomes(args.paf, c2tid)
    use_samples = (args.unit == "samples")
    K = len(taxa)

    # Full-stream mapped proportions as asymptotic target p_star
    tot_w = [0.0] * K
    for tid, ns in outcomes:
        if tid >= 0:
            tot_w[tid] += float(ns if ns > 0 else 1) if use_samples else 1.0
    s_all = sum(tot_w)
    if s_all <= 0.0:
        sys.exit("ERROR: No mapped reads in input PAF.")
    p_star = [w / s_all for w in tot_w]
    active = [i for i in range(K) if p_star[i] >= args.min_abund]

    rng = random.Random(args.seed)
    stops: List[int] = []
    n_stopped = 0
    n_within = 0
    n_held = 0
    max_rel_errs: List[float] = []
    n_src = len(outcomes)

    for _ in range(args.n_reps):
        if args.bootstrap_len > 0:
            stream = [outcomes[rng.randrange(n_src)] for _ in range(args.bootstrap_len)]
        else:
            stream = list(outcomes)
            rng.shuffle(stream)
        res = run_rule(
            stream, K,
            rel_tol=args.rel_tol, min_abund=args.min_abund, alpha=args.alpha,
            drift_alpha=args.drift_alpha, min_reads=args.min_reads, test_freq=args.test_freq,
            use_samples=use_samples,
        )
        if res["stopped"]:
            n_stopped += 1
        if res["drift_holds"] > 0:
            n_held += 1
        stops.append(res["total_reads"])
        mre = max(abs(res["phats"][i] - p_star[i]) / p_star[i] for i in active) if active else 0.0
        max_rel_errs.append(mre)
        if mre <= args.rel_tol:
            n_within += 1

    stops.sort()
    p25 = stops[int(0.25 * (len(stops) - 1))]
    p50 = stops[len(stops) // 2]
    p75 = stops[int(0.75 * (len(stops) - 1))]
    p90 = stops[int(0.90 * (len(stops) - 1))]
    print(
        f"[reshuffle] n_reps={args.n_reps} seed={args.seed} unit={args.unit} "
        f"rel_tol={args.rel_tol:.3f} min_abund={args.min_abund:.4f} alpha={args.alpha:.3f} | "
        f"stopped={n_stopped}/{args.n_reps} ({100*n_stopped/args.n_reps:.1f}%) | "
        f"stop_reads: med={p50} IQR=[{p25},{p75}] p90={p90} | "
        f"within_tol={n_within}/{args.n_reps} ({100*n_within/args.n_reps:.1f}%) | "
        f"med_max_rel_err={100*statistics.median(max_rel_errs):.2f}% | "
        f"drift_held>=1={100*n_held/args.n_reps:.1f}%"
    )
    print("  target_p_star:", ", ".join(f"{taxa[i]}={100*p_star[i]:.2f}%" for i in range(K)))


def add_common_su_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--paf", required=True, help="Non-SU PAF file (carrying sl:i: signal length tags)")
    p.add_argument("--ref", default=None, help="Reference FASTA (for TAXON|contig grouping)")
    p.add_argument("--taxon-map", default=None, help="Optional contig<TAB>taxon TSV")
    p.add_argument("--unit", choices=["reads", "samples"], default="reads", help="Weighting unit [reads]")
    p.add_argument("--rel-tol", type=float, default=0.20, help="Relative CI half-width tolerance [0.20]")
    p.add_argument("--min-abund", type=float, default=0.01, help="Abundance exemption floor [0.01]")
    p.add_argument("--alpha", type=float, default=0.05, help="Simultaneous CI error rate [0.05]")
    p.add_argument("--drift-alpha", type=float, default=0.01, help="Split-half drift alpha (0 disables) [0.01]")
    p.add_argument("--min-reads", type=int, default=1000, help="Min total reads before first check [1000]")
    p.add_argument("--test-freq", type=int, default=500, help="Check interval in total reads [500]")


def main() -> None:
    ap = argparse.ArgumentParser(description="Offline Sequence Until replay and reshuffled-replicate evaluator.")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_rep = sub.add_parser("replay", help="Replay SU stopping rule on a single stream and optionally verify C PAF")
    add_common_su_args(p_rep)
    p_rep.add_argument("--su-paf", default=None, help="Optional C --sequence-until PAF to assert exact prefix parity")
    p_rep.set_defaults(func=cmd_replay)

    p_sh = sub.add_parser("reshuffle", help="Reshuffled replicates of a held-out PAF to estimate coverage and stop IQR")
    add_common_su_args(p_sh)
    p_sh.add_argument("--n-reps", type=int, default=500, help="Number of reshuffled replicates [500]")
    p_sh.add_argument("--seed", type=int, default=42, help="PRNG seed [42]")
    p_sh.add_argument("--bootstrap-len", type=int, default=0, help="If >0, bootstrap with replacement to this stream length instead of permuting")
    p_sh.set_defaults(func=cmd_reshuffle)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
