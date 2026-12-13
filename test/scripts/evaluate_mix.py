#!/usr/bin/env python3
"""Evaluate mixed-species RawHash2 PAF outputs against a mix_pod5.py manifest.

Supports:
  - Per-species sensitivity, precision, off-target FPR, and confusion matrix
  - Exact two-pass aggregation (--pass2-paf applied strictly to reads unmapped in --paf)
  - Optional locus-level verification against a minimap2 truth PAF (--truth-paf)
  - Optional post-filters (--min-mapq, --min-anchors, --min-anchors-per-kb)
  - Mapped-read and pore-time (sample-weighted) abundance accuracy (L1, TV, max-rel error)
  - Adaptive pore-time reduction / retention model at 0 / 0.5 / 1.0 s ejection latency
"""

import argparse
import gzip
import statistics
import sys
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Tuple


def load_manifest(path: str):
    opener = gzip.open if path.endswith(".gz") else open
    order: List[str] = []
    meta: Dict[str, Tuple[str, int, int]] = {}  # read_id -> (species, num_samples, sample_rate)
    with opener(path, "rt") as fh:
        hdr = None
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            hdr = ln.rstrip("\n").split("\t")
            break
        if hdr is None:
            sys.exit(f"ERROR: Empty manifest {path}")
        sp_i = hdr.index("species")
        rid_i = hdr.index("read_id")
        ns_i = hdr.index("num_samples") if "num_samples" in hdr else -1
        sr_i = hdr.index("sample_rate") if "sample_rate" in hdr else -1
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            p = ln.rstrip("\n").split("\t")
            rid = p[rid_i]
            sp = p[sp_i]
            ns = int(p[ns_i]) if ns_i >= 0 and p[ns_i].isdigit() else 0
            sr = int(p[sr_i]) if sr_i >= 0 and p[sr_i].isdigit() else 5000
            order.append(rid)
            meta[rid] = (sp, ns, sr)
    return order, meta


def load_truth(path: str) -> Dict[str, List[Tuple[str, int, int]]]:
    truth: Dict[str, List[Tuple[str, int, int]]] = defaultdict(list)
    with open(path, "rt") as fh:
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            if len(c) < 12 or c[5] == "*":
                continue
            truth[c[0]].append((c[5], int(c[7]), int(c[8])))
    return truth


def parse_paf(
    path: str,
    min_mapq: int = 0,
    min_anchors: int = 0,
    min_anchors_per_kb: float = 0.0,
) -> Dict[str, dict]:
    """Parse RawHash2 PAF into read_id -> record dict, applying optional post-filters."""
    recs: Dict[str, dict] = {}
    with open(path, "rt") as fh:
        for ln in fh:
            if not ln.strip():
                continue
            c = ln.rstrip("\n").split("\t")
            if len(c) < 12:
                continue
            rid = c[0]
            qlen = int(c[1])
            tname = c[5]
            tstart = int(c[7]) if tname != "*" else 0
            tend = int(c[8]) if tname != "*" else 0
            mq = int(c[11]) if tname != "*" else 0
            tags = {}
            for tok in c[12:]:
                parts = tok.split(":", 2)
                if len(parts) == 3:
                    tags[parts[0]] = parts[2]
            ci = int(tags.get("ci", "0"))
            cm = int(tags.get("cm", "0"))
            sl = int(tags.get("sl", "0"))
            mt = float(tags.get("mt", "0.0"))
            mapped = (tname != "*")
            if mapped:
                if mq < min_mapq or cm < min_anchors:
                    mapped = False
                elif min_anchors_per_kb > 0.0:
                    kb = max(qlen, 1) / 1000.0
                    if (cm / kb) < min_anchors_per_kb:
                        mapped = False
            pred_sp = (tname.split("|", 1)[0] if "|" in tname else tname) if mapped else "*"
            recs[rid] = {
                "mapped": mapped,
                "pred_sp": pred_sp,
                "tname": tname if mapped else "*",
                "tstart": tstart,
                "tend": tend,
                "mq": mq if mapped else 0,
                "ci": ci,
                "cm": cm,
                "sl": sl,
                "mt": mt,
                "qlen": qlen,
            }
    return recs


def main() -> None:
    ap = argparse.ArgumentParser(description="Evaluate mixed-species RawHash2 PAF outputs against a manifest.")
    ap.add_argument("--manifest", required=True, help="mix_pod5.py manifest (.tsv or .tsv.gz)")
    ap.add_argument("--paf", required=True, help="Primary (or Pass 1) RawHash2 PAF")
    ap.add_argument("--pass2-paf", default=None, help="Optional Pass 2 PAF (scored only on reads unmapped in Pass 1)")
    ap.add_argument("--truth-paf", default=None, help="Optional minimap2 truth PAF for locus-level sensitivity")
    ap.add_argument("--min-mapq", type=int, default=0, help="Post-filter minimum MAPQ [0]")
    ap.add_argument("--min-anchors", type=int, default=0, help="Post-filter minimum cm:i anchors [0]")
    ap.add_argument("--min-anchors-per-kb", type=float, default=0.0, help="Post-filter minimum cm / (qlen/1000) [0.0]")
    ap.add_argument("--chunk-size", type=int, default=4000, help="Adaptive chunk size in samples for pore-time model [4000]")
    ap.add_argument("--eject-species", default=None, help="Optional species name to eject on map (computes pore-time reduction)")
    ap.add_argument("--exclude-ids", default=None, help="Optional file of read IDs to exclude (plain IDs or flagged_label_contradictions.tsv)")
    ap.add_argument("--active-floor", type=float, default=0.01, help="Abundance floor for max-relative-error summary [0.01]")
    args = ap.parse_args()

    order, meta = load_manifest(args.manifest)
    excl_ids = set()
    if args.exclude_ids:
        with open(args.exclude_ids, "rt") as efh:
            col_i = 0
            first = True
            for ln in efh:
                if not ln.strip() or ln.startswith("#"):
                    continue
                parts = ln.rstrip("\n").split("\t")
                if first and "read_id" in parts:
                    col_i = parts.index("read_id")
                    first = False
                    continue
                first = False
                if len(parts) > col_i:
                    excl_ids.add(parts[col_i].split()[0])
        if excl_ids:
            order = [r for r in order if r not in excl_ids]
    p1 = parse_paf(args.paf, args.min_mapq, args.min_anchors, args.min_anchors_per_kb)
    p2 = parse_paf(args.pass2_paf, args.min_mapq, args.min_anchors, args.min_anchors_per_kb) if args.pass2_paf else None
    truth = load_truth(args.truth_paf) if args.truth_paf else None

    species_list = sorted({sp for sp, _ns, _sr in meta.values()})
    conf: Dict[str, Counter] = defaultdict(Counter)
    true_n: Counter = Counter()
    true_samp: Dict[str, float] = defaultdict(float)
    pred_n: Counter = Counter()
    pred_samp: Dict[str, float] = defaultdict(float)
    locus_ok: Counter = Counter()
    mts: List[float] = []
    cis: List[int] = []
    missing = 0

    # Pore-time accounting if --eject-species is requested
    eject_tot_s = defaultdict(float)
    eject_kept_s = {0.0: defaultdict(float), 0.5: defaultdict(float), 1.0: defaultdict(float)}

    for rid in order:
        true_sp, m_ns, sr = meta[rid]
        r = p1.get(rid)
        if r is None:
            missing += 1
            continue
        used = r
        if (not r["mapped"]) and p2 is not None and rid in p2 and p2[rid]["mapped"]:
            used = p2[rid]

        ns = r["sl"] if r["sl"] > 0 else m_ns
        sr_f = float(sr if sr > 0 else 5000)
        true_n[true_sp] += 1
        true_samp[true_sp] += float(ns)
        mts.append(r["mt"])
        cis.append(r["ci"])

        psp = used["pred_sp"]
        conf[true_sp][psp] += 1
        if used["mapped"]:
            pred_n[psp] += 1
            pred_samp[psp] += float(ns)
            if truth is not None and rid in truth:
                ts, te = used["tstart"], used["tend"]
                tn = used["tname"]
                if any(
                    (ch == tn or (ch.split("|", 1)[-1] == tn.split("|", 1)[-1] and psp == true_sp))
                    and max(ts, rs) < min(te, re)
                    for ch, rs, re in truth[rid]
                ):
                    locus_ok[true_sp] += 1

        if args.eject_species:
            read_sec = ns / sr_f
            eject_tot_s[true_sp] += read_sec
            for lat in (0.0, 0.5, 1.0):
                if used["mapped"] and used["pred_sp"] == args.eject_species:
                    dec_sec = (max(1, used["ci"]) * args.chunk_size) / sr_f + lat
                    eject_kept_s[lat][true_sp] += min(read_sec, dec_sec)
                else:
                    eject_kept_s[lat][true_sp] += read_sec

    n_tot = sum(true_n.values())
    n_mapped = sum(pred_n.values())
    print(f"=== Mix Evaluation ({n_tot} reads scored, missing={missing}, mapped={n_mapped} [{100*n_mapped/n_tot:.2f}%]) ===")
    if mts:
        print(f"Throughput: med_mt={statistics.median(mts):.2f} ms/read | mean_mt={statistics.mean(mts):.2f} ms/read | mean_ci={statistics.mean(cis):.2f} chunks/read")

    print("\nPer-species classification:")
    hdr = f"{'Species':20s} {'TrueN':>7s} {'Sens(sp)':>9s} {'Prec(sp)':>9s} {'Unmap%':>8s} {'CrossFP':>8s}"
    if truth is not None:
        hdr += f" {'LocusSens':>10s}"
    print(hdr)
    for sp in species_list:
        tn = true_n[sp]
        tp = conf[sp][sp]
        unm = conf[sp]["*"]
        pred_tot = pred_n[sp]
        fp_into = pred_tot - tp
        sens = tp / tn if tn else 0.0
        prec = tp / pred_tot if pred_tot else 0.0
        line = f"{sp:20s} {tn:7d} {100*sens:8.2f}% {100*prec:8.2f}% {100*unm/tn:7.2f}% {fp_into:8d}"
        if truth is not None:
            line += f" {100*locus_ok[sp]/tn:9.2f}%"
        print(line)

    # Relative abundance summary (reads & samples)
    for unit_lbl, t_dict, p_dict in [
        ("Mapped-Read Abundance", true_n, pred_n),
        ("Pore-Time (Sample) Abundance", true_samp, pred_samp),
    ]:
        t_sum = sum(t_dict.values())
        p_sum = sum(p_dict.values())
        if t_sum <= 0 or p_sum <= 0:
            continue
        print(f"\n{unit_lbl}:")
        print(f"{'Species':20s} {'True%':>8s} {'Est%':>8s} {'AbsErr':>8s} {'RelErr':>9s}")
        l1 = 0.0
        max_rel = 0.0
        for sp in species_list:
            tp_f = t_dict[sp] / t_sum
            ep_f = p_dict[sp] / p_sum
            ae = ep_f - tp_f
            l1 += abs(ae)
            re = (ae / tp_f) if tp_f > 0 else 0.0
            if tp_f >= args.active_floor:
                max_rel = max(max_rel, abs(re))
            print(f"{sp:20s} {100*tp_f:7.2f}% {100*ep_f:7.2f}% {100*ae:+7.2f}% {100*re:+8.1f}%")
        print(f"Summary: L1={l1:.4f} | TV={0.5*l1:.4f} | max_rel_err(>={100*args.active_floor:.1f}%)={100*max_rel:.1f}%")

    if args.eject_species:
        print(f"\nAdaptive Pore-Time Model (ejecting mapped '{args.eject_species}'):")
        for sp in species_list:
            tot_s = eject_tot_s[sp]
            if tot_s <= 0:
                continue
            vals = " | ".join(f"lat={lat:.1f}s: {100*eject_kept_s[lat][sp]/tot_s:5.1f}%" for lat in (0.0, 0.5, 1.0))
            print(f"  {sp:20s}: {vals}")


if __name__ == "__main__":
    main()
