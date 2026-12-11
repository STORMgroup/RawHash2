#!/usr/bin/env python3
"""
Method 1 GFA Read-Layout Assembly Evaluator (GFA a lines + both-strand truth PAF)

Evaluates miniasm unitig layouts directly against ground-truth read-to-reference
alignments (minimap2 -x map-ont, both strands, no --for-only) without slicing
basecalled sequences at estimated raw-signal coordinates.

Collinearity rules per unitig (with >= 3 reads), maximizing over reference
direction d in {+1, -1}:
  1. Same chromosome, strictly monotonic reference order, and consistent strand
     orientation: (utg_strand != ref_strand) == (d == -1).
  2. Adjacent mapped reads (idx_j == idx_k + 1): require physical reference
     overlap or tight clipping tolerance (gap <= --tol, default 1000 bp).
  3. Bridging skipped intermediate reads (idx_j > idx_k + 1):
     - Truth-unmapped intermediates only: allow bridging up to
       min(alpha * delta_utg_bp + tol, sum(L_unmapped_bp) + tol).
     - Any mapped-elsewhere intermediate read: no large gap jump allowed
       (gap <= tol), so real local misjoins/chimeras break contiguity.

Usage:
  python3 evaluate_gfa.py <assembly.gfa> <true_mappings_both.paf> [--ref ref.fa] [--tol 1000]
"""

import argparse
import sys
from collections import defaultdict
from typing import Dict, List, Optional, Tuple


def parse_ref_len(ref_fa: str) -> int:
    total = 0
    with open(ref_fa, "rt") as fh:
        for ln in fh:
            if not ln.startswith(">"):
                total += len(ln.strip())
    return total


def parse_gfa(path: str):
    """Return unitig lengths (from S lines) and ordered a lines per unitig."""
    utg_lens: Dict[str, int] = {}
    unitigs: Dict[str, List[Tuple[int, str, str, int]]] = defaultdict(list)
    with open(path, "rt") as fh:
        for ln in fh:
            if ln.startswith("S\t"):
                p = ln.rstrip("\n").split("\t")
                utg = p[1]
                seq = p[2]
                ln_val = len(seq) if seq != "*" else 0
                for tok in p[3:]:
                    if tok.startswith("LN:i:"):
                        ln_val = int(tok[5:])
                        break
                utg_lens[utg] = ln_val
            elif ln.startswith("a\t"):
                p = ln.rstrip("\n").split("\t")
                utg = p[1]
                off = int(p[2])
                read_id = p[3].split(":", 1)[0]
                strand = p[4]
                rlen = int(p[5])
                unitigs[utg].append((off, read_id, strand, rlen))
    ordered = {u: sorted(v, key=lambda x: x[0]) for u, v in unitigs.items()}
    return utg_lens, ordered


def parse_paf(path: str, wanted: set, min_bl: int = 500):
    """Load both-strand truth alignments for wanted reads, filtering tiny fragments."""
    raw: Dict[str, List[Tuple[str, int, int, str, int, int]]] = defaultdict(list)
    with open(path, "rt") as fh:
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            q = p[0]
            if q not in wanted:
                continue
            qlen = int(p[1])
            strand = p[4]
            chrom = p[5]
            tstart = int(p[7])
            tend = int(p[8])
            bl = int(p[10])
            if bl < min_bl:
                continue
            raw[q].append((chrom, tstart, tend, strand, bl, qlen))

    maps: Dict[str, List[Tuple[str, int, int, str, int, int]]] = {}
    for q, hits in raw.items():
        max_bl = max(h[4] for h in hits)
        if max_bl >= 1000:
            kept = [h for h in hits if h[4] >= 0.3 * max_bl]
        else:
            kept = hits
        maps[q] = kept
    return maps


def estimate_bp_scale(unitigs, maps) -> float:
    """Median ratio of truth read bp to GFA a-line length (handles event-scaled v2.2 GFAs)."""
    ratios = []
    for rows in unitigs.values():
        for _off, r, _st, gl in rows:
            if gl > 0 and r in maps:
                qlen = maps[r][0][5]
                if qlen > 0:
                    ratios.append(qlen / float(gl))
    if not ratios:
        return 1.0
    ratios.sort()
    med = ratios[len(ratios) // 2]
    return med if abs(med - 1.0) > 0.15 else 1.0


def best_chain_method1(path, maps, tol: int = 1000, alpha: float = 1.25, bp_scale: float = 1.0):
    """
    Find longest collinear, strand-consistent chain in `path` over directions d in {+1, -1}.
    Returns (best_k, best_chr, best_intervals, n_mapped, nc_unmap, nc_misplaced).
    """
    n = len(path)
    mapped_flags = [r in maps for (_off, r, _st, _ln) in path]
    n_mapped = sum(1 for x in mapped_flags if x)
    n_unmapped = n - n_mapped
    if n_mapped == 0:
        return 0, "*", [], 0, n_unmapped, 0

    best_k = 0
    best_chr = "*"
    best_chain_nodes = []

    for d in (+1, -1):
        # Collect candidate anchors matching direction d
        # anchor tuple: (idx, chrom, rs, re, off)
        anchors = []
        for idx, (off, r, ust, _ln) in enumerate(path):
            if r not in maps:
                continue
            for chrom, rs, re, rst, _bl, _qlen in maps[r]:
                flip = (ust != rst)
                if flip != (d == -1):
                    continue
                anchors.append((idx, chrom, rs, re, off))
        if not anchors:
            continue

        m = len(anchors)
        dp = [1] * m
        prv = [-1] * m
        best_j = 0

        for j in range(m):
            idx_j, chr_j, rs_j, re_j, off_j = anchors[j]
            bj = 1
            bp_j = -1
            for k in range(j):
                idx_k, chr_k, rs_k, re_k, off_k = anchors[k]
                if chr_k != chr_j or idx_k >= idx_j:
                    continue
                if d == +1:
                    if rs_j < rs_k:
                        continue
                    gap = rs_j - re_k
                else:
                    if re_j > re_k:
                        continue
                    gap = rs_k - re_j

                if idx_j == idx_k + 1:
                    max_gap = tol
                else:
                    has_mapped_mid = any(mapped_flags[t] for t in range(idx_k + 1, idx_j))
                    if has_mapped_mid:
                        max_gap = tol
                    else:
                        delta_utg = max(0.0, (off_j - off_k) * bp_scale)
                        sum_unmap = sum(path[t][3] * bp_scale for t in range(idx_k + 1, idx_j))
                        max_gap = min(alpha * delta_utg + tol, sum_unmap + tol)

                if gap > max_gap:
                    continue
                cand = dp[k] + 1
                if cand > bj:
                    bj = cand
                    bp_j = k
            dp[j] = bj
            prv[j] = bp_j
            if dp[j] > dp[best_j]:
                best_j = j

        if dp[best_j] > best_k:
            best_k = dp[best_j]
            best_chr = anchors[best_j][1]
            nodes = []
            cur = best_j
            while cur != -1:
                nodes.append(anchors[cur])
                cur = prv[cur]
            nodes.reverse()
            best_chain_nodes = nodes

    # Compute maximal contiguous coherent genomic spans (split on any non-adjacent jump > tol)
    spans = []
    if best_chain_nodes:
        cur_s = best_chain_nodes[0][2]
        cur_e = best_chain_nodes[0][3]
        for a in best_chain_nodes[1:]:
            s, e = a[2], a[3]
            if s < cur_s:
                cur_s = s
            if e > cur_e:
                cur_e = e
        spans.append((best_chr, cur_s, cur_e))

    nc_misplaced = n_mapped - best_k
    return best_k, best_chr, spans, n_mapped, n_unmapped, nc_misplaced


def adj_pair_stats(unitigs, maps, tol: int = 1000):
    tot_adj = ov_ok = tol_ok = 0
    for rows in unitigs.values():
        if len(rows) < 3:
            continue
        for i in range(len(rows) - 1):
            _, r1, st1, _ = rows[i]
            _, r2, st2, _ = rows[i + 1]
            if r1 not in maps or r2 not in maps:
                continue
            tot_adj += 1
            best_gap = None
            for c1, s1, e1, rst1, _, _ in maps[r1]:
                d1 = -1 if (st1 != rst1) else +1
                for c2, s2, e2, rst2, _, _ in maps[r2]:
                    d2 = -1 if (st2 != rst2) else +1
                    if c1 != c2 or d1 != d2:
                        continue
                    if d1 == +1:
                        if s2 < s1:
                            continue
                        g = s2 - e1
                    else:
                        if e2 > e1:
                            continue
                        g = s1 - e2
                    if best_gap is None or g < best_gap:
                        best_gap = g
            if best_gap is not None:
                if best_gap <= 0:
                    ov_ok += 1
                if best_gap <= tol:
                    tol_ok += 1
    return tot_adj, ov_ok, tol_ok


def merge_len(intervals_by_chr) -> int:
    total = 0
    for ivs in intervals_by_chr.values():
        if not ivs:
            continue
        ivs = sorted(ivs)
        cs, ce = ivs[0]
        for s, e in ivs[1:]:
            if s <= ce:
                if e > ce:
                    ce = e
            else:
                total += ce - cs
                cs, ce = s, e
        total += ce - cs
    return total


def n50_aun(lengths: List[int]):
    if not lengths:
        return 0, 0, 0, 0, 0
    lens = sorted(lengths, reverse=True)
    tot = sum(lens)
    acc = n50 = 0
    for l in lens:
        acc += l
        if acc >= tot / 2:
            n50 = l
            break
    aun = sum(l * l for l in lens) / tot if tot else 0
    return len(lens), tot, lens[0], n50, aun


def main(argv: Optional[List[str]] = None) -> None:
    p = argparse.ArgumentParser(description="Method 1 GFA read-layout assembly evaluator.")
    p.add_argument("gfa", help="miniasm GFA file (with a lines)")
    p.add_argument("paf", help="Truth PAF (minimap2 -x map-ont, both strands)")
    p.add_argument("--ref", default=None, help="Reference FASTA (optional; enables True Ref Cov %)")
    p.add_argument("--tol", type=int, default=1000, help="Max allowed adjacent reference gap in bp [1000]")
    p.add_argument("--alpha", type=float, default=1.25, help="Unmapped-bridge scale factor on GFA offset delta [1.25]")
    p.add_argument("--summary-only", action="store_true", help="Print only the summary line (omit per-unitig table)")
    args = p.parse_args(argv)

    utg_lens, unitigs = parse_gfa(args.gfa)
    if not unitigs:
        sys.exit("No a lines found in the GFA; nothing to score.")

    wanted = {r for path in unitigs.values() for (_off, r, _st, _l) in path}
    maps = parse_paf(args.paf, wanted)
    bp_scale = estimate_bp_scale(unitigs, maps)
    ref_len = parse_ref_len(args.ref) if args.ref else 0

    all_n = all_k = all_mapped = nc_unmap = nc_misplaced = 0
    n_utg = n_good80 = n_good95 = 0
    cov_by_chr: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    coherent_spans: List[int] = []

    if not args.summary_only:
        print("unitig\tchr\tn\tk\tR\tunmapped\tmisplaced\tcoh_span")

    for utg, path in sorted(unitigs.items()):
        n = len(path)
        if n <= 2:
            continue
        k, chr_best, spans, n_m, u_nc, m_nc = best_chain_method1(
            path, maps, tol=args.tol, alpha=args.alpha, bp_scale=bp_scale
        )
        R = k / n if n else 0.0
        span_len = sum(e - s for (_c, s, e) in spans)
        if not args.summary_only:
            print(f"{utg}\t{chr_best}\t{n}\t{k}\t{R:.3f}\t{u_nc}\t{m_nc}\t{span_len}")
        all_n += n
        all_k += k
        all_mapped += n_m
        nc_unmap += u_nc
        nc_misplaced += m_nc
        n_utg += 1
        if R >= 0.80:
            n_good80 += 1
        if R >= 0.95:
            n_good95 += 1
        for c, s, e in spans:
            cov_by_chr[c].append((s, e))
            coherent_spans.append(e - s)

    coh_all = (all_k / all_n) if all_n else 0.0
    coh_map = (all_k / all_mapped) if all_mapped else 0.0
    tot_adj, ov_ok, _tol_ok = adj_pair_stats(unitigs, maps, tol=args.tol)
    adj_ov_pct = (100.0 * ov_ok / tot_adj) if tot_adj else 0.0
    n_ctg, tot_gfa, max_gfa, n50_gfa, aun_gfa = n50_aun(list(utg_lens.values()))
    _, _, max_coh, n50_coh, _ = n50_aun(coherent_spans)
    cov_bp = merge_len(cov_by_chr)
    cov_str = f"cov={100.0 * cov_bp / ref_len:5.1f}% " if ref_len else ""

    if not args.summary_only:
        print(f"TOTAL\t-\t{all_n}\t{all_k}\t{coh_all:.3f}\t{nc_unmap}\t{nc_misplaced}\t{cov_bp}")
    print(
        f"SUMMARY | ctg={n_ctg:3d} tot={tot_gfa/1e6:5.2f}M max={max_gfa/1e3:6.1f}k N50={n50_gfa/1e3:5.1f}k auN={aun_gfa/1e3:5.1f}k | "
        f"coh={coh_all:.3f} (map={coh_map:.3f}, nc:u={nc_unmap:3d}/m={nc_misplaced:3d}, >=.8:{n_good80:2d}/{n_utg:2d}, >=.95:{n_good95:2d}/{n_utg:2d}) | "
        f"adj<=0:{adj_ov_pct:5.1f}% | {cov_str}tMax={max_coh/1e3:6.1f}k tN50={n50_coh/1e3:5.1f}k"
    )


if __name__ == "__main__":
    main(sys.argv[1:])
