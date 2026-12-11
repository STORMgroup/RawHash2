#!/usr/bin/env python3
"""
Unified audit-grade evaluator for RawHash2 PAF outputs.
Scores both adaptive and full-signal runs against the SAME SUP ground-truth PAF.
By default, excludes Dorado split-read parents (detected from BAM `pi:Z:` tags,
auto-discovered next to the truth PAF and cached as `split_parents.txt`), since
split parents have no 1-to-1 ID in `true_mappings.paf`. Pass `--include-splits`
to disable this filter.
"""
import argparse, os, re, shutil, subprocess, sys
from collections import defaultdict
import numpy as np

def find_samtools():
    p = shutil.which("samtools")
    if p: return p
    cands = []
    if os.environ.get("CONDA_PREFIX"):
        cands.append(os.path.join(os.environ["CONDA_PREFIX"], "bin", "samtools"))
    cands.extend([
        os.path.expanduser("~/miniconda3/envs/rawhash2-env/bin/samtools"),
        os.path.expanduser("~/.conda/envs/rawhash2-env/bin/samtools"),
    ])
    for cand in cands:
        if os.path.isfile(cand) and os.access(cand, os.X_OK):
            return cand
    return None

def load_split_parents(truth_path, bam_path=None, split_ids_path=None):
    """Return (set_of_split_parent_ids, source_desc)."""
    if split_ids_path and os.path.exists(split_ids_path):
        ids = set(l.strip() for l in open(split_ids_path) if l.strip())
        return ids, f"file:{split_ids_path}"

    tdir = os.path.dirname(os.path.abspath(truth_path))
    pdir = os.path.dirname(tdir)
    if bam_path is None:
        for d in (tdir, pdir):
            cache = os.path.join(d, "split_parents.txt")
            if os.path.exists(cache):
                ids = set(l.strip() for l in open(cache) if l.strip())
                return ids, f"cache:{cache}"
        for d in (tdir, pdir):
            cand = os.path.join(d, "reads_ref_aligned.bam")
            if os.path.exists(cand):
                bam_path = cand
                break

    if not bam_path or not os.path.exists(bam_path):
        return set(), "none"

    cache = os.path.join(os.path.dirname(os.path.abspath(bam_path)), "split_parents.txt")
    if os.path.exists(cache) and os.path.getmtime(cache) >= os.path.getmtime(bam_path):
        ids = set(l.strip() for l in open(cache) if l.strip())
        return ids, f"cache:{cache}"

    sam = find_samtools()
    if not sam:
        print("WARNING: samtools not found; cannot inspect BAM pi:Z: tags for split reads.", file=sys.stderr)
        return set(), "no_samtools"

    parents = set()
    p = subprocess.Popen(
        [sam, "view", "-@", "4", "-F", "0x900", "-x", "mv", bam_path],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True
    )
    for line in p.stdout:
        idx = line.find("\tpi:Z:")
        if idx != -1:
            end = line.find("\t", idx + 6)
            pi = line[idx+6:end] if end != -1 else line[idx+6:].rstrip("\n")
            if pi: parents.add(pi)
    p.wait()
    if p.returncode == 0:
        try:
            tmp = f"{cache}.tmp.{os.getpid()}"
            with open(tmp, "w") as out:
                for pid in sorted(parents):
                    out.write(pid + "\n")
            os.replace(tmp, cache)
        except OSError:
            pass
    return parents, f"bam:{bam_path}"

def load_truth(paf_path):
    truth = {}
    with open(paf_path) as f:
        for line in f:
            if not line.strip(): continue
            t = line.rstrip("\n").split("\t")
            qname = t[0]
            if len(t) < 12 or t[4] == "*":
                if qname not in truth:
                    truth[qname] = None
                continue
            rec = (t[5], int(t[7]), int(t[8]), t[4], int(t[11]), int(t[1]))
            if truth.get(qname) is None:
                truth[qname] = [rec]
            else:
                truth[qname].append(rec)
    return truth


def load_id_set(path):
    ids = set()
    if not path:
        return ids
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            ids.add(s.split()[0])
    return ids

def load_failed_peak_ids(peaks_path, min_zero_frac=0.10, min_giant_seg=10000):
    """Identify reads whose Remora peak refinement collapsed (repeated peak positions
    above min_zero_frac AND at least one giant gap >= min_giant_seg samples)."""
    bad = set()
    if not peaks_path or not os.path.exists(peaks_path):
        return bad
    with open(peaks_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            rid = parts[0]
            try:
                pks = [int(x) for x in parts[1:]]
            except ValueError:
                continue
            n_int = len(pks) - 1
            if n_int <= 0:
                continue
            n_zero = 0
            max_seg = 0
            prev = pks[0]
            for cur in pks[1:]:
                d = cur - prev
                if d <= 0:
                    n_zero += 1
                elif d > max_seg:
                    max_seg = d
                prev = cur
            if (n_zero / float(n_int)) > min_zero_frac and max_seg >= min_giant_seg:
                bad.add(rid)
    return bad

def overlaps(a_chr, a_s, a_e, b_chr, b_s, b_e):
    return a_chr == b_chr and (a_s < b_e and b_s < a_e)

def parse_tags(fields):
    mt = 0.0; ci = 1
    for fld in fields:
        if fld.startswith("mt:f:"): mt = float(fld[5:])
        elif fld.startswith("ci:i:"): ci = int(fld[5:])
    return mt, ci

def evaluate(paf_path, truth_path, map_err_path=None, chunk_ms=800.0,
             include_splits=False, bam_path=None, split_ids_path=None,
             exclude_ids_path=None, only_ids_path=None,
             peaks_path=None, filter_failed_peaks=False):
    truth = load_truth(truth_path)
    split_parents = set()
    if not include_splits:
        split_parents, _ = load_split_parents(truth_path, bam_path, split_ids_path)
    exclude_ids = load_id_set(exclude_ids_path) if exclude_ids_path else set()
    only_ids = load_id_set(only_ids_path) if only_ids_path else None
    failed_peak_ids = load_failed_peak_ids(peaks_path) if (filter_failed_peaks and peaks_path) else set()

    tot = dict(tp=0, fp=0, fn=0, tn=0)
    u60 = dict(tp=0, fp=0, fn=0)
    amb = dict(tp=0, fp=0, fn=0)
    tun_mapped = 0
    tun_unmapped = 0
    tun_mq30 = 0
    tun_mq60 = 0
    tun_bins = defaultdict(int)
    wrong_strand = 0
    split_ignored = 0
    excl_ignored = 0
    failed_pk_ignored = 0
    by_chunk = defaultdict(lambda: [0, 0])
    by_chunk_u60 = defaultdict(lambda: [0, 0])
    span_ratios = []
    all_mt_ms = []
    map_mt_ms = []
    map_bp = []
    tp_ref_bpps = []
    all_bp_proc = 0
    tot_chunks = 0
    n_reads = 0

    with open(paf_path) as f:
        for line in f:
            if not line.strip(): continue
            t = line.rstrip("\n").split("\t")
            qname = t[0]
            if only_ids is not None and qname not in only_ids:
                excl_ignored += 1
                continue
            if exclude_ids and qname in exclude_ids:
                excl_ignored += 1
                continue

            mapped = (len(t) >= 12 and t[4] != "*")
            mt, ci = parse_tags(t[12:] if len(t) > 12 else [])
            all_mt_ms.append(mt)
            tot_chunks += max(1, ci)
            n_reads += 1
            if len(t) >= 2 and t[1].isdigit():
                all_bp_proc += int(t[1])
            if mapped and mt > 0.0:
                q_en = int(t[3]) if t[3].isdigit() else 0
                map_mt_ms.append(mt)
                map_bp.append(q_en)

            if split_parents and qname in split_parents:
                split_ignored += 1
                continue
            if failed_peak_ids and qname in failed_peak_ids:
                failed_pk_ignored += 1
                continue

            tr = truth.get(qname, None)
            if tr is None:
                if mapped:
                    tot["fp"] += 1
                    tun_mapped += 1
                    by_chunk[min(ci, 6)][1] += 1
                    q_mq = int(t[11]) if len(t) >= 12 and t[11].isdigit() else 0
                    if q_mq >= 30: tun_mq30 += 1
                    if q_mq >= 60: tun_mq60 += 1
                    r_chr, r_s = t[5], int(t[7])
                    tun_bins[(r_chr, r_s // 10000)] += 1
                else:
                    tot["tn"] += 1
                    tun_unmapped += 1
            else:
                t_mq = max(r[4] for r in tr)
                bucket = u60 if t_mq >= 60 else amb
                if not mapped:
                    tot["fn"] += 1
                    bucket["fn"] += 1
                else:
                    r_chr, r_s, r_e, r_str = t[5], int(t[7]), int(t[8]), t[4]
                    hits = [r for r in tr if overlaps(r_chr, r_s, r_e, r[0], r[1], r[2])]
                    if hits:
                        tot["tp"] += 1
                        bucket["tp"] += 1
                        by_chunk[min(ci, 6)][0] += 1
                        if t_mq >= 60: by_chunk_u60[min(ci, 6)][0] += 1
                        if not any(r[3] == r_str for r in hits): wrong_strand += 1
                        qs = int(t[3]) - int(t[2])
                        rs = r_e - r_s
                        if qs > 50 and rs > 50:
                            span_ratios.append(rs / float(qs))
                        if mt > 0.0 and rs > 0:
                            tp_ref_bpps.append(1000.0 * rs / mt)
                    else:
                        tot["fp"] += 1
                        bucket["fp"] += 1
                        by_chunk[min(ci, 6)][1] += 1
                        if t_mq >= 60: by_chunk_u60[min(ci, 6)][1] += 1

    def prf_legacy(d):
        tp, fp, fn = d["tp"], d["fp"], d["fn"]
        p = tp / (tp + fp) if (tp + fp) > 0 else 0.0
        r = tp / (tp + fn) if (tp + fn) > 0 else 0.0
        f1 = 2*p*r / (p + r) if (p + r) > 0 else 0.0
        return p, r, f1

    def prf_true(tp, fp, n_truth_mapped):
        p = tp / (tp + fp) if (tp + fp) > 0 else 0.0
        r = tp / n_truth_mapped if n_truth_mapped > 0 else 0.0
        f1 = 2*p*r / (p + r) if (p + r) > 0 else 0.0
        return p, r, f1

    n_u60 = u60["tp"] + u60["fp"] + u60["fn"]
    n_amb = amb["tp"] + amb["fp"] + amb["fn"]
    n_tr_mapped = n_u60 + n_amb

    p_tr_all, r_tr_all, f1_tr_all = prf_true(tot["tp"], tot["fp"], n_tr_mapped)
    p_all, r_all, f1_all = prf_legacy(tot)
    p_u60_t, r_u60_t, f1_u60_t = prf_true(u60["tp"], u60["fp"], n_u60)
    _, _, f1_u60_leg = prf_legacy(u60)
    p_amb_t, r_amb_t, f1_amb_t = prf_true(amb["tp"], amb["fp"], n_amb)

    tp_mt = u60["tp"] + amb["tp"]
    fp_mt = u60["fp"] + amb["fp"]
    p_mt, r_mt, f1_mt = prf_true(tp_mt, fp_mt, n_tr_mapped)

    all_mt_arr = np.array(all_mt_ms, dtype=np.float64) if all_mt_ms else np.zeros(1)
    tot_mt_ms = float(np.sum(all_mt_arr))
    ms_per_read = tot_mt_ms / n_reads if n_reads > 0 else 0.0
    med_ms_read = float(np.median(all_mt_arr)) if all_mt_ms else 0.0
    ms_per_chunk = tot_mt_ms / tot_chunks if tot_chunks > 0 else 0.0
    ch_per_core = chunk_ms / ms_per_chunk if ms_per_chunk > 0 else 0.0
    mean_chk = tot_chunks / n_reads if n_reads > 0 else 0.0

    if map_mt_ms:
        m_ms = np.array(map_mt_ms, dtype=np.float64)
        m_bp = np.array(map_bp, dtype=np.float64)
        bpps = 1000.0 * m_bp / m_ms
        mean_bpps = float(np.mean(bpps))
        med_bpps  = float(np.median(bpps))
        mean_map_ms = float(np.mean(m_ms))
    else:
        mean_bpps = med_bpps = mean_map_ms = 0.0
    agg_bpps = 1000.0 * all_bp_proc / tot_mt_ms if tot_mt_ms > 0 else 0.0
    ref_bpps = float(np.mean(tp_ref_bpps)) if tp_ref_bpps else 0.0

    med_ratio = float(np.median(span_ratios)) if span_ratios else 0.0
    p05_ratio = float(np.percentile(span_ratios, 5)) if span_ratios else 0.0
    p95_ratio = float(np.percentile(span_ratios, 95)) if span_ratios else 0.0

    mid_occ = "-"
    cpu_sec = "-"
    wall_sec = "-"
    if map_err_path and os.path.exists(map_err_path):
        txt = open(map_err_path).read()
        m = re.search(r"mid_occ\s*=\s*(\d+)", txt)
        if m: mid_occ = m.group(1)
        m2 = re.search(r"Real time:\s*([\d.]+)\s*sec;\s*CPU:\s*([\d.]+)\s*sec", txt)
        if m2: wall_sec, cpu_sec = m2.group(1), m2.group(2)

    tp_v, fp_v, fn_v, tn_v = tot["tp"], tot["fp"], tot["fn"], tot["tn"]
    scored_n = n_reads - split_ignored - failed_pk_ignored
    extra_hdr = ""
    if excl_ignored > 0:
        extra_hdr += f", heldout_excl={excl_ignored}"
    if failed_pk_ignored > 0:
        extra_hdr += f", failed_peaks_dropped={failed_pk_ignored}"
    tun_total = tun_mapped + tun_unmapped
    print(f"PAF: {os.path.basename(paf_path)}  (N={n_reads}, scored={scored_n}, split_ignored={split_ignored}{extra_hdr}, truth_mapped={n_tr_mapped}, truth_unmapped={tun_total}, foldback_opp_strand={wrong_strand})")
    print(f"  MAPPED_TR : F1={f1_mt:.4f} (P={p_mt:.4f} R_true={r_mt:.4f})  TP={tp_mt} FP_wrongloc={fp_mt} FN_unmap={fn_v}  (N={n_tr_mapped}) [headline: truth-mapped reads]")
    if tun_mapped > 0:
        top_bins = sorted(tun_bins.items(), key=lambda kv: -kv[1])
        top1_bin, top1_n = top_bins[0]
        top10_n = sum(v for _, v in top_bins[:10])
        print(f"  UNMAP_TR  : total={tun_total} mapped={tun_mapped} (MQ>=30:{tun_mq30}, MQ60:{tun_mq60}) | top1_10kb={top1_n} ({100.0*top1_n/tun_mapped:.1f}% at {top1_bin[0]}:{top1_bin[1]*10}kb) | top10_10kb={top10_n} ({100.0*top10_n/tun_mapped:.1f}%)")
    else:
        print(f"  UNMAP_TR  : total={tun_total} mapped=0 (unmapped={tun_unmapped})")
    print(f"  TRUE_ALL  : F1={f1_tr_all:.4f} (P={p_tr_all:.4f} R_true={r_tr_all:.4f})  TP={tp_v} FP={fp_v} FN_unmap={fn_v} FP_wrongloc={fp_mt} TN={tn_v} [all-reads supplement]")
    print(f"  ALL_SUP   : F1={f1_all:.4f} (P={p_all:.4f} R={r_all:.4f})  [legacy rh2 pafstats F1]")
    print(f"  UNIQ_MQ60 : F1={f1_u60_t:.4f} (P={p_u60_t:.4f} R_true={r_u60_t:.4f} legF1={f1_u60_leg:.4f})  (N={n_u60})")
    print(f"  AMB_MQ<60 : F1={f1_amb_t:.4f} (P={p_amb_t:.4f} R_true={r_amb_t:.4f})  (N={n_amb})")
    print(f"  SPEED_CAL : ref/q span median={med_ratio:.3f} (5-95%={p05_ratio:.2f}..{p95_ratio:.2f})")
    print(f"  THROUGHPUT: mean_BP/s={mean_bpps:.1f} med_BP/s={med_bpps:.1f} agg_BP/s={agg_bpps:.1f} ref_BP/s={ref_bpps:.1f} | ms/read={ms_per_read:.2f} (med={med_ms_read:.2f}, mapped={mean_map_ms:.2f})")
    print(f"  COMPUTE   : {ms_per_chunk:.2f} ms/chunk ({ch_per_core:.1f} ch/core @{int(chunk_ms)}ms) | mean_chk={mean_chk:.2f} | sum_mt={tot_mt_ms/1000.0:.1f}s | mid_occ={mid_occ} | proc_CPU={cpu_sec}s real={wall_sec}s")
    chk_parts = []
    for k in sorted(by_chunk.keys()):
        ctp, cfp = by_chunk[k]
        lbl = f"c{k}" if k < 6 else "c6+"
        cp = ctp / (ctp + cfp) if (ctp + cfp) > 0 else 0.0
        chk_parts.append(f"{lbl}:{cp:.3f}({ctp}/{ctp+cfp})")
    print("  BY_CHUNK  : " + "  ".join(chk_parts))
    chk_u_parts = []
    for k in sorted(by_chunk_u60.keys()):
        ctp, cfp = by_chunk_u60[k]
        lbl = f"c{k}" if k < 6 else "c6+"
        cp = ctp / (ctp + cfp) if (ctp + cfp) > 0 else 0.0
        chk_u_parts.append(f"{lbl}:{cp:.3f}({ctp}/{ctp+cfp})")
    print("  BY_CHK_U60: " + "  ".join(chk_u_parts))

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("paf")
    ap.add_argument("-r", "--truth", required=True)
    ap.add_argument("-e", "--err", default=None)
    ap.add_argument("--chunk-ms", type=float, default=800.0)
    ap.add_argument("--include-splits", action="store_true",
                    help="Include Dorado split-read parents (default: ignore split parents detected via BAM pi:Z: tags)")
    ap.add_argument("--bam", default=None,
                    help="Optional BAM path for pi:Z: split-parent detection (auto-discovered by default)")
    ap.add_argument("--split-ids", default=None,
                    help="Optional newline-separated file of split parent read IDs to ignore")
    ap.add_argument("--exclude-ids", default=None,
                    help="Optional file of read IDs to exclude entirely (e.g., 10k dev read IDs for held-out scoring)")
    ap.add_argument("--only-ids", default=None,
                    help="Optional file of read IDs to include exclusively (e.g., score dev subset inside full PAF)")
    ap.add_argument("--peaks-file", default=None,
                    help="Optional Remora peaks TSV (used with --filter-failed-peaks)")
    ap.add_argument("--filter-failed-peaks", action="store_true",
                    help="Exclude reads with collapsed Remora peak refinement (>10%% zero-len intervals and >=10k-sample gap)")
    args = ap.parse_args()
    evaluate(args.paf, args.truth, args.err, args.chunk_ms,
             include_splits=args.include_splits, bam_path=args.bam, split_ids_path=args.split_ids,
             exclude_ids_path=args.exclude_ids, only_ids_path=args.only_ids,
             peaks_path=args.peaks_file, filter_failed_peaks=args.filter_failed_peaks)
