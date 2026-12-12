#!/usr/bin/env python3
"""
Method 1 GFA Read-Layout Assembly Evaluator (GFA a lines + both-strand truth PAF)

Evaluates miniasm unitig layouts directly against ground-truth read-to-reference
alignments (minimap2 -x map-ont, both strands, no -X / --for-only) without slicing
basecalled sequences at estimated raw-signal coordinates.

Collinearity rules per unitig (with >= 3 reads), maximizing over reference
direction d in {+1, -1}:
  1. Same chromosome, strictly monotonic reference order, and consistent strand
     orientation: (utg_strand != ref_strand) == (d == -1).
  2. Per-read coordinate scale calibration (from truth PAF qlen/qspan vs GFA a-line
     tstart..tend; median step error ~1.3-1.7% on raw-signal GFAs, ~0.1% on minimap2):
     converts each read's GFA layout step (off_j - off_k) and trim offsets into true
     bp without any extra files beyond the ground-truth PAF already supplied.
  3. Distance-advance consistency: reference advance delta_ref must agree with the
     calibrated GFA layout advance delta_utg_bp within --dist-slack (default 0.25)
     plus --dist-tol (default 2000 bp) plus per-read reference SV allowance
     |r_span - q_span|. Checks both trim-projected and aligned-end reference advances
     so collapsed leading stalls and trimmed chimeric prefixes do not cause false
     breaks while real layout stalls/jumps (e.g. +20 kb in unitig at same locus) fail.
  4. Adjacent mapped reads (idx_j == idx_k + 1): require physical reference
     overlap or tight clipping tolerance (gap <= --tol, default 1000 bp).
  5. Bridging skipped intermediate reads (idx_j > idx_k + 1):
     - Truth-unmapped intermediates only: allow bridging up to
       min(alpha * delta_utg_bp + tol, sum(L_unmapped_bp) + tol).
     - Any mapped-elsewhere intermediate read: no large gap jump allowed
       (gap <= tol), so real local misjoins/chimeras break contiguity.
  6. Consensus split-read SV traversal & circular origin wraparound:
     - Same-chromosome, same-strand, query-adjacent split alignments spanning a
       reference deletion supported by >= --min-sv-support (default 3) independent
       reads in the truth PAF are merged into composite deletion-spanning placements
       so genuine sample-vs-reference deletions do not fragment collinear unitigs
       (isolated single-read chimeras are never merged).
     - With --circular, query-adjacent alignments wrapping across origin 0 are also
       merged and coordinates are rotated modulo contig length tlen.
  7. Span splitting and stateful Viterbi breakpoint counting:
     - Maximal coherent genomic spans split on any gap > tol or any skipped
       mapped-elsewhere read between consecutive chain nodes; confirmed deletions
       traversed by a span are subtracted from span length and reference coverage.
     - Breakpoints (bp) compute the exact minimum number of locus/strand/distance
       breaks across consecutive mapped reads in a unitig when each read commits to
       a single placement (catching repeat-mediated fold-backs and translocations).

Scope notes (reported explicitly):
  - Truth PAF keeps primary + secondary alignments >= 500 bp (and >= 0.3 * max_bl
    when max_bl >= 1000), plus consensus-supported split-read composites; MAPQ is
    unused so repeats may match any valid copy.
  - Unitigs with < 3 reads are counted in raw GFA ctg/tot/N50/auN but excluded
    from coherence, coverage, and breakpoint metrics.
  - Same-strand overlap tools (Rawsamble and minimap2 --for-only) assemble + and -
    strands separately (~2x genome total unitig length at full coverage).
  - auNG = sum(span_i^2) / ref_len (when --ref or --ref-len is supplied).

Usage:
  python3 evaluate_gfa.py <assembly.gfa> <true_mappings_both.paf> [--ref ref.fa] [--tol 1000] [--circular]
"""

import argparse
import sys
from collections import defaultdict
from typing import Dict, List, Optional, Tuple


# Hit tuple: (chrom, tstart, tend, strand, bl, qlen, qstart, qend, tlen, dels)
# where `dels` is a tuple of (del_s, del_e) confirmed deleted intervals in original ref coords.


def parse_ref_len(ref_fa: str) -> int:
    total = 0
    with open(ref_fa, "rt") as fh:
        for ln in fh:
            if not ln.startswith(">"):
                total += len(ln.strip())
    return total


def parse_gfa(path: str):
    """Return unitig lengths (from S lines) and ordered a lines per unitig.
    Each a-line entry: (off, read_id, ust, clen, tstart, tend).
    """
    utg_lens: Dict[str, int] = {}
    unitigs: Dict[str, List[Tuple[int, str, str, int, int, int]]] = defaultdict(list)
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
                raw_name = p[3]
                tstart = 0
                tend = 0
                if ":" in raw_name:
                    read_id, span_s = raw_name.rsplit(":", 1)
                    if "-" in span_s:
                        try:
                            a_s, a_e = span_s.split("-", 1)
                            tstart, tend = int(a_s), int(a_e)
                        except ValueError:
                            tstart, tend = 0, 0
                else:
                    read_id = raw_name
                strand = p[4]
                clen = int(p[5])
                if tend <= tstart:
                    tend = clen
                unitigs[utg].append((off, read_id, strand, clen, tstart, tend))
    ordered = {u: sorted(v, key=lambda x: x[0]) for u, v in unitigs.items()}
    return utg_lens, ordered


def _query_adjacent(h1, h2, max_qgap: int = 1500) -> bool:
    """True if h1 precedes h2 along the read with small query gap/overlap."""
    qs1, qe1 = h1[6], h1[7]
    qs2, qe2 = h2[6], h2[7]
    if not (qs1 < qs2 and qe1 < qe2):
        return False
    qgap = qs2 - qe1
    max_ov = min(2000, int(0.25 * min(qe1 - qs1, qe2 - qs2)))
    return -max_ov <= qgap <= max_qgap


def parse_paf(
    path: str,
    wanted: set,
    min_bl: int = 500,
    tol: int = 1000,
    circular: bool = False,
    min_sv_support: int = 3,
):
    """Load both-strand truth alignments for wanted reads and synthesize consensus SV/wrap composites.
    Hit tuple: (chrom, tstart, tend, strand, bl, qlen, qstart, qend, tlen, dels).
    """
    raw = defaultdict(list)
    with open(path, "rt") as fh:
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            q = p[0]
            if q not in wanted:
                continue
            qlen = int(p[1])
            qstart = int(p[2])
            qend = int(p[3])
            strand = p[4]
            chrom = p[5]
            tlen = int(p[6])
            tstart = int(p[7])
            tend = int(p[8])
            bl = int(p[10])
            if bl < min_bl:
                continue
            raw[q].append((chrom, tstart, tend, strand, bl, qlen, qstart, qend, tlen, ()))

    # Step 1: Collect candidate collinear deletion splits across all wanted reads
    # and circular origin-wrapping splits (when circular=True).
    del_cands_by_chr = defaultdict(list)
    origin_wraps = defaultdict(list)
    for q, hits in raw.items():
        if len(hits) < 2:
            continue
        by_q = sorted(hits, key=lambda h: (h[6], h[7]))
        nh = len(by_q)
        for i in range(nh):
            h1 = by_q[i]
            c1, rs1, re1, st1, bl1, qlen1, qs1, qe1, tlen1, _ = h1
            for j in range(i + 1, nh):
                h2 = by_q[j]
                if h2[0] != c1 or h2[3] != st1:
                    continue
                if not _query_adjacent(h1, h2):
                    continue
                c2, rs2, re2, st2, bl2, qlen2, qs2, qe2, tlen2, _ = h2
                # Circular origin wraparound
                if circular and tlen1 > 0:
                    if st1 == "+" and (tlen1 - re1) <= 2000 and rs2 <= 2000:
                        comp = (c1, rs1, tlen1 + re2, st1, bl1 + bl2, qlen1, qs1, qe2, tlen1, ())
                        origin_wraps[q].append(comp)
                        continue
                    if st1 == "-" and rs1 <= 2000 and (tlen1 - re2) <= 2000:
                        comp = (c1, rs2, tlen1 + re1, st1, bl1 + bl2, qlen1, qs1, qe2, tlen1, ())
                        origin_wraps[q].append(comp)
                        continue
                # Collinear reference deletion
                if st1 == "+":
                    if re1 >= rs2:
                        continue
                    del_s, del_e = re1, rs2
                    rs_c, re_c = rs1, re2
                else:
                    if re2 >= rs1:
                        continue
                    del_s, del_e = re2, rs1
                    rs_c, re_c = rs2, re1
                del_len = del_e - del_s
                if del_len <= tol:
                    continue
                if tlen1 > 0 and del_len >= 0.5 * tlen1:
                    continue
                del_cands_by_chr[c1].append((del_s, del_e, q, (c1, rs_c, re_c, st1, bl1 + bl2, qlen1, qs1, qe2, tlen1, ((del_s, del_e),))))

    # Step 2: Cluster candidate deletions per chromosome (+/- 1000 bp) and require >= min_sv_support distinct reads
    del_composites = defaultdict(list)
    confirmed_dels_by_chr = defaultdict(list)
    if min_sv_support > 0:
        for chrom, cands in del_cands_by_chr.items():
            cands.sort(key=lambda x: (x[0], x[1]))
            clusters = []  # each: [sum_s, sum_e, count, set(reads), list((q, comp))]
            for ds, de, q, comp in cands:
                placed = False
                for cl in clusters:
                    ms = cl[0] / cl[2]
                    me = cl[1] / cl[2]
                    if abs(ds - ms) <= 1000 and abs(de - me) <= 1000:
                        cl[0] += ds
                        cl[1] += de
                        cl[2] += 1
                        cl[3].add(q)
                        cl[4].append((q, comp))
                        placed = True
                        break
                if not placed:
                    clusters.append([ds, de, 1, {q}, [(q, comp)]])
            for sum_s, sum_e, cnt, rset, items in clusters:
                if len(rset) >= min_sv_support:
                    confirmed_dels_by_chr[chrom].append((int(round(sum_s / cnt)), int(round(sum_e / cnt)), len(rset)))
                    for q, comp in items:
                        del_composites[q].append(comp)

    # Step 3: Filter primary/secondary hits as before and append confirmed SV / circular-wrap composites
    maps = {}
    for q, hits in raw.items():
        max_bl = max(h[4] for h in hits)
        if max_bl >= 1000:
            kept = [h for h in hits if h[4] >= 0.3 * max_bl]
        else:
            kept = list(hits)
        extras = del_composites.get(q, []) + origin_wraps.get(q, [])
        if extras:
            # Deduplicate composites by (chrom, rs, re, strand)
            seen = {(h[0], h[1], h[2], h[3]) for h in kept}
            for comp in extras:
                key = (comp[0], comp[1], comp[2], comp[3])
                if key not in seen:
                    kept.append(comp)
                    seen.add(key)
        maps[q] = kept
    return maps, confirmed_dels_by_chr


def estimate_bp_scale(unitigs, maps) -> float:
    """Median ratio of truth bp to GFA units on cleanly unclipped reads (falls back to all reads)."""
    clean_ratios = []
    all_ratios = []
    for rows in unitigs.values():
        for _off, r, _st, clen, ts, te in rows:
            tlen = (te - ts) if te > ts else clen
            if tlen <= 0 or r not in maps:
                continue
            h = max(maps[r], key=lambda x: x[4])
            qlen, qs, qe = h[5], h[6], h[7]
            if qlen <= 0:
                continue
            all_ratios.append(qlen / float(tlen))
            if qs < 200 and (qlen - qe) < 200 and ts < 200 and te > ts:
                clean_ratios.append((qe - qs) / float(te - ts))
    ratios = clean_ratios if len(clean_ratios) >= 10 else all_ratios
    if not ratios:
        return 1.0
    ratios.sort()
    return ratios[len(ratios) // 2]


def read_bp_scale(qlen: int, qs: int, qe: int, ts: int, te: int, global_scale: float) -> float:
    """Estimate per-read bp/GFA-unit ratio from truth PAF qlen/qspan vs GFA trim interval.
    Bounded within +/-30% of global_scale so corrupted/chimeric reads cannot inflate scale.
    """
    cands = []
    if te > ts and qe > qs:
        cands.append((qe - qs) / float(te - ts))
    if te > 0 and qlen > 0:
        cands.append(qlen / float(te))
    if not cands:
        return global_scale
    best = min(cands, key=lambda c: abs(c - global_scale))
    if global_scale > 0 and abs(best - global_scale) / global_scale <= 0.30:
        return best
    return global_scale


def anchor_ref_pos(d: int, ust: str, rs: int, re: int, qs: int, qe: int, ts_bp: float, te_bp: float) -> float:
    """Project the read's leading GFA unitig anchor (tstart if ust=='+', tend if ust=='-') onto ref."""
    if ust == "+":
        if d == +1:
            return rs + (ts_bp - qs)
        else:
            return re - (ts_bp - qs)
    else:
        if d == +1:
            return rs + (qe - te_bp)
        else:
            return re - (qe - te_bp)


def transition_ok(
    d: int,
    idx_k: int, rs_k: int, re_k: int, off_k: int, pos_k: float, sv_k: int, s_k: float,
    idx_j: int, rs_j: int, re_j: int, off_j: int, pos_j: float, sv_j: int,
    path, mapped_flags: List[bool],
    tol: int, alpha: float, global_scale: float,
    dist_slack: float, dist_tol: int,
) -> bool:
    if d == +1:
        if rs_j < rs_k:
            return False
        gap = rs_j - re_k
        delta_anchor = pos_j - pos_k
        delta_aligned = rs_j - rs_k
    else:
        if re_j > re_k:
            return False
        gap = rs_k - re_j
        delta_anchor = pos_k - pos_j
        delta_aligned = re_k - re_j

    step_scale = s_k if (idx_j == idx_k + 1) else global_scale
    delta_utg = max(0.0, (off_j - off_k) * step_scale)
    if dist_slack >= 0.0:
        limit = dist_slack * delta_utg + dist_tol + sv_k + sv_j
        err_anchor = abs(delta_anchor - delta_utg)
        err_aligned = abs(delta_aligned - delta_utg)
        if min(err_anchor, err_aligned) > limit:
            return False

    if idx_j == idx_k + 1:
        max_gap = tol
    else:
        has_mapped_mid = any(mapped_flags[t] for t in range(idx_k + 1, idx_j))
        if has_mapped_mid:
            max_gap = tol
        else:
            sum_unmap = sum(max(path[t][3], path[t][5] - path[t][4]) * global_scale for t in range(idx_k + 1, idx_j))
            max_gap = min(alpha * delta_utg + tol, sum_unmap + tol)

    return gap <= max_gap


def count_unitig_breakpoints(
    path, maps, mapped_flags: List[bool],
    tol: int, alpha: float, global_scale: float,
    dist_slack: float, dist_tol: int, circular: bool = False,
) -> int:
    """Stateful Viterbi minimum-breakpoint count across consecutive mapped reads in a unitig.

    Each mapped read commits to a single placement (including any consensus SV/wrap composite),
    so repeat-mediated fold-backs or translocations cannot teleport across strands/loci inside
    a multi-mapping read for free.
    """
    mapped_indices = [i for i, m in enumerate(mapped_flags) if m]
    if len(mapped_indices) < 2:
        return 0

    all_states = []
    for idx in mapped_indices:
        off, r, ust, _cl, ts, te = path[idx]
        st_list = []
        for chrom, rs, re, rst, _bl, qlen, qs, qe, clen, _dels in maps[r]:
            d = -1 if (ust != rst) else +1
            sr = read_bp_scale(qlen, qs, qe, ts, te, global_scale)
            pos = anchor_ref_pos(d, ust, rs, re, qs, qe, ts * sr, te * sr)
            sv = abs((re - rs) - (qe - qs))
            st_list.append((chrom, rs, re, d, pos, sv, sr, clen))
        all_states.append((idx, off, st_list))

    prev_cost = [0] * len(all_states[0][2])
    for t in range(1, len(all_states)):
        ik, off_k, st_k = all_states[t - 1]
        ij, off_j, st_j = all_states[t]
        min_prev = min(prev_cost)
        cur_cost = [min_prev + 1] * len(st_j)
        active_k = [st_k[vi] for vi, c in enumerate(prev_cost) if c == min_prev]
        for ui, (cj, rsj, rej, dj, pj, svj, _sj, _clen2) in enumerate(st_j):
            for ck, rsk, rek, dk, pk, svk, sk, clen in active_k:
                if ck != cj or dk != dj:
                    continue
                shifts = (0, clen, -clen) if (circular and clen > 0) else (0,)
                ok = False
                for sh in shifts:
                    if transition_ok(
                        dk, ik, rsk, rek, off_k, pk, svk, sk,
                        ij, rsj + sh, rej + sh, off_j, pj + sh, svj,
                        path, mapped_flags, tol, alpha, global_scale, dist_slack, dist_tol
                    ):
                        ok = True
                        break
                if ok:
                    cur_cost[ui] = min_prev
                    break
        prev_cost = cur_cost
    return min(prev_cost)


def _run_dp_for_cut(path, maps, mapped_flags, d, cut, tol, alpha, global_scale, dist_slack, dist_tol):
    anchors = []
    for idx, (off, r, ust, _cl, ts, te) in enumerate(path):
        if r not in maps:
            continue
        for chrom, rs, re, rst, _bl, qlen, qs, qe, clen, dels in maps[r]:
            flip = (ust != rst)
            if flip != (d == -1):
                continue
            if cut > 0 and clen > 0:
                span = re - rs
                rs_s = (rs - cut) % clen
                re_s = rs_s + span
            else:
                rs_s, re_s = rs, re
            sr = read_bp_scale(qlen, qs, qe, ts, te, global_scale)
            pos = anchor_ref_pos(d, ust, rs_s, re_s, qs, qe, ts * sr, te * sr)
            sv = abs((re - rs) - (qe - qs))
            anchors.append((idx, chrom, rs_s, re_s, off, pos, sv, clen, sr, dels))
    if not anchors:
        return 0, "*", [], 0

    m = len(anchors)
    dp = [1] * m
    prv = [-1] * m
    best_j = 0
    for j in range(m):
        idx_j, chr_j, rs_j, re_j, off_j, pos_j, sv_j, _, _, _ = anchors[j]
        bj = 1
        bp_j = -1
        for k in range(j):
            idx_k, chr_k, rs_k, re_k, off_k, pos_k, sv_k, _, s_k, _ = anchors[k]
            if chr_k != chr_j or idx_k >= idx_j:
                continue
            if not transition_ok(
                d, idx_k, rs_k, re_k, off_k, pos_k, sv_k, s_k, idx_j, rs_j, re_j, off_j, pos_j, sv_j,
                path, mapped_flags, tol, alpha, global_scale, dist_slack, dist_tol
            ):
                continue
            cand = dp[k] + 1
            if cand > bj:
                bj = cand
                bp_j = k
        dp[j] = bj
        prv[j] = bp_j
        if dp[j] > dp[best_j]:
            best_j = j

    nodes = []
    cur = best_j
    while cur != -1:
        nodes.append(anchors[cur])
        cur = prv[cur]
    nodes.reverse()
    return dp[best_j], anchors[best_j][1], nodes, cut


def _subtract_intervals(base_ivs: List[Tuple[int, int]], del_ivs: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Subtract a list of deleted intervals from base intervals."""
    if not del_ivs:
        return base_ivs
    dels = sorted(del_ivs)
    md = [dels[0]]
    for ds, de in dels[1:]:
        if ds <= md[-1][1]:
            if de > md[-1][1]:
                md[-1] = (md[-1][0], de)
        else:
            md.append((ds, de))
    out = []
    for bs, be in base_ivs:
        cur_s = bs
        for ds, de in md:
            if de <= cur_s or ds >= be:
                continue
            if ds > cur_s:
                out.append((cur_s, ds))
            cur_s = max(cur_s, de)
            if cur_s >= be:
                break
        if cur_s < be:
            out.append((cur_s, be))
    return out


def best_chain_method1(
    path, maps,
    tol: int = 1000, alpha: float = 1.25, global_scale: float = 1.0,
    dist_slack: float = 0.25, dist_tol: int = 2000, circular: bool = False,
):
    """
    Find longest collinear, strand- and distance-consistent chain in `path` over d in {+1, -1}.
    Returns (best_k, best_chr, spans_for_len, cov_intervals, n_mapped, nc_unmap, nc_misplaced, n_breaks).
    """
    n = len(path)
    mapped_flags = [r in maps for (_off, r, _st, _cl, _ts, _te) in path]
    n_mapped = sum(1 for x in mapped_flags if x)
    n_unmapped = n - n_mapped
    if n_mapped == 0:
        return 0, "*", [], [], 0, n_unmapped, 0, 0

    cuts = [0]
    if circular:
        mapped_idxs = [i for i, m in enumerate(mapped_flags) if m]
        cand_cuts = set([0])
        for mi in (mapped_idxs[0], mapped_idxs[len(mapped_idxs) // 2], mapped_idxs[-1]):
            h = max(maps[path[mi][1]], key=lambda x: x[4])
            clen = h[8]
            if clen > 0:
                cand_cuts.add((h[1] - 5000) % clen)
                cand_cuts.add((h[2] + 5000) % clen)
                cand_cuts.add(clen // 2)
        cuts = sorted(cand_cuts)

    best_k = 0
    best_chr = "*"
    best_d = +1
    best_cut = 0
    best_chain_nodes = []

    for d in (+1, -1):
        for cut in cuts:
            k_val, c_val, nodes, used_cut = _run_dp_for_cut(
                path, maps, mapped_flags, d, cut, tol, alpha, global_scale, dist_slack, dist_tol
            )
            if k_val > best_k:
                best_k = k_val
                best_chr = c_val
                best_d = d
                best_cut = used_cut
                best_chain_nodes = nodes

    spans_for_len = []
    cov_intervals = []
    if best_chain_nodes:
        clen = best_chain_nodes[0][7]
        prev_idx, _, cur_s, cur_e, _, _, _, _, _, cur_dels0 = best_chain_nodes[0]
        prev_s, prev_e = cur_s, cur_e
        cur_dels = list(cur_dels0)
        raw_spans = []
        for a in best_chain_nodes[1:]:
            idx, _, s, e, _, _, _, _, _, dels = a
            gap = (s - prev_e) if best_d == +1 else (prev_s - e)
            has_mapped_mid = (idx > prev_idx + 1) and any(
                mapped_flags[t] for t in range(prev_idx + 1, idx)
            )
            if gap > tol or has_mapped_mid:
                raw_spans.append((cur_s, cur_e, cur_dels))
                cur_s, cur_e = s, e
                cur_dels = list(dels)
            else:
                if s < cur_s:
                    cur_s = s
                if e > cur_e:
                    cur_e = e
                if dels:
                    cur_dels.extend(dels)
            prev_idx, prev_s, prev_e = idx, s, e
        raw_spans.append((cur_s, cur_e, cur_dels))

        for s, e, dels in raw_spans:
            if best_cut > 0 and clen > 0:
                if e - s >= clen:
                    base_ivs = [(0, clen)]
                else:
                    os_ = (s + best_cut) % clen
                    oe_ = os_ + (e - s)
                    if oe_ <= clen:
                        base_ivs = [(os_, oe_)]
                    else:
                        base_ivs = [(os_, clen), (0, oe_ - clen)]
            else:
                base_ivs = [(s, e)]
            eff_ivs = _subtract_intervals(base_ivs, dels)
            slen = sum(ie - is_ for is_, ie in eff_ivs)
            if circular and clen > 0 and slen > clen:
                slen = clen
            spans_for_len.append((best_chr, 0, slen))
            for is_, ie in eff_ivs:
                cov_intervals.append((best_chr, is_, ie))

    nc_misplaced = n_mapped - best_k
    n_breaks = count_unitig_breakpoints(
        path, maps, mapped_flags, tol, alpha, global_scale, dist_slack, dist_tol, circular=circular
    )
    return best_k, best_chr, spans_for_len, cov_intervals, n_mapped, n_unmapped, nc_misplaced, n_breaks


def adj_pair_stats(unitigs, maps, tol: int = 1000, circular: bool = False):
    tot_adj = ov_ok = tol_ok = 0
    for rows in unitigs.values():
        if len(rows) < 3:
            continue
        for i in range(len(rows) - 1):
            _, r1, st1, _, _, _ = rows[i]
            _, r2, st2, _, _, _ = rows[i + 1]
            if r1 not in maps or r2 not in maps:
                continue
            tot_adj += 1
            best_gap = None
            for c1, s1, e1, rst1, _, _, _, _, clen, _ in maps[r1]:
                d1 = -1 if (st1 != rst1) else +1
                for c2, s2, e2, rst2, _, _, _, _, _, _ in maps[r2]:
                    d2 = -1 if (st2 != rst2) else +1
                    if c1 != c2 or d1 != d2:
                        continue
                    shifts = (0, clen, -clen) if (circular and clen > 0) else (0,)
                    for sh in shifts:
                        ss2, ee2 = s2 + sh, e2 + sh
                        if d1 == +1:
                            if ss2 < s1:
                                continue
                            g = ss2 - e1
                        else:
                            if ee2 > e1:
                                continue
                            g = s1 - ee2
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
    p.add_argument("--ref", default=None, help="Reference FASTA (optional; enables True Ref Cov %% and auNG)")
    p.add_argument("--ref-len", type=int, default=0, help="Reference genome length in bp (optional alternative to --ref)")
    p.add_argument("--tol", type=int, default=1000, help="Max allowed adjacent reference gap in bp [1000]")
    p.add_argument("--alpha", type=float, default=1.25, help="Unmapped-bridge scale factor on GFA offset delta [1.25]")
    p.add_argument("--dist-slack", type=float, default=0.25, help="Relative slack comparing delta_ref vs delta_utg (-1 disables) [0.25]")
    p.add_argument("--dist-tol", type=int, default=2000, help="Additive tolerance in bp for delta_ref vs delta_utg [2000]")
    p.add_argument("--min-sv-support", type=int, default=3, help="Min distinct split reads supporting a sample deletion to allow traversal (0 disables) [3]")
    p.add_argument("--circular", action="store_true", help="Allow circular origin wraparound (for circular bacterial chromosomes)")
    p.add_argument("--summary-only", action="store_true", help="Print only the summary line (omit per-unitig table)")
    args = p.parse_args(argv)

    utg_lens, unitigs = parse_gfa(args.gfa)
    if not unitigs:
        sys.exit("No a lines found in the GFA; nothing to score.")

    wanted = {r for path in unitigs.values() for (_off, r, _st, _cl, _ts, _te) in path}
    maps, _confirmed_dels = parse_paf(
        args.paf, wanted, tol=args.tol, circular=args.circular, min_sv_support=args.min_sv_support
    )
    global_scale = estimate_bp_scale(unitigs, maps)
    ref_len = parse_ref_len(args.ref) if args.ref else args.ref_len

    all_n = all_k = all_mapped = nc_unmap = nc_misplaced = all_breaks = 0
    n_utg = n_good80 = n_good95 = n_utg_m3 = 0
    cov_by_chr: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    coherent_spans: List[int] = []

    if not args.summary_only:
        print("unitig\tchr\tn\tk\tR\tunmapped\tmisplaced\tbreaks\tn_spans\tcoh_span")

    for utg, path in sorted(unitigs.items()):
        n = len(path)
        if n <= 2:
            continue
        k, chr_best, spans_len, cov_ivs, n_m, u_nc, m_nc, n_bp = best_chain_method1(
            path, maps,
            tol=args.tol, alpha=args.alpha, global_scale=global_scale,
            dist_slack=args.dist_slack, dist_tol=args.dist_tol, circular=args.circular,
        )
        R = k / n if n else 0.0
        span_len = sum(e - s for (_c, s, e) in spans_len)
        if not args.summary_only:
            print(f"{utg}\t{chr_best}\t{n}\t{k}\t{R:.3f}\t{u_nc}\t{m_nc}\t{n_bp}\t{len(spans_len)}\t{span_len}")
        all_n += n
        all_k += k
        all_mapped += n_m
        nc_unmap += u_nc
        nc_misplaced += m_nc
        all_breaks += n_bp
        n_utg += 1
        if R >= 0.80:
            n_good80 += 1
        if R >= 0.95:
            n_good95 += 1
        if m_nc >= 3:
            n_utg_m3 += 1
        for c, s, e in cov_ivs:
            cov_by_chr[c].append((s, e))
        for _c, s, e in spans_len:
            coherent_spans.append(e - s)

    coh_all = (all_k / all_n) if all_n else 0.0
    coh_map = (all_k / all_mapped) if all_mapped else 0.0
    tot_adj, ov_ok, _tol_ok = adj_pair_stats(unitigs, maps, tol=args.tol, circular=args.circular)
    adj_ov_pct = (100.0 * ov_ok / tot_adj) if tot_adj else 0.0
    n_ctg, tot_gfa, max_gfa, n50_gfa, aun_gfa = n50_aun(list(utg_lens.values()))
    _, _, max_coh, n50_coh, _ = n50_aun(coherent_spans)
    cov_bp = merge_len(cov_by_chr)
    if ref_len:
        aung_coh = sum(l * l for l in coherent_spans) / float(ref_len)
        cov_str = f"cov={100.0 * cov_bp / ref_len:5.1f}% auNG={aung_coh/1e3:6.1f}k "
    else:
        cov_str = ""

    if not args.summary_only:
        print(f"TOTAL\t-\t{all_n}\t{all_k}\t{coh_all:.3f}\t{nc_unmap}\t{nc_misplaced}\t{all_breaks}\t{len(coherent_spans)}\t{cov_bp}")
    print(
        f"SUMMARY | ctg={n_ctg:3d} tot={tot_gfa/1e6:5.2f}M max={max_gfa/1e3:6.1f}k N50={n50_gfa/1e3:5.1f}k auN={aun_gfa/1e3:5.1f}k | "
        f"coh={coh_all:.3f} (map={coh_map:.3f}, nc:u={nc_unmap:3d}/m={nc_misplaced:3d}, bp={all_breaks:3d}, u>=3m={n_utg_m3:2d}, >=.8:{n_good80:2d}/{n_utg:2d}, >=.95:{n_good95:2d}/{n_utg:2d}) | "
        f"adj<=0:{adj_ov_pct:5.1f}% | {cov_str}tMax={max_coh/1e3:6.1f}k tN50={n50_coh/1e3:5.1f}k"
    )


if __name__ == "__main__":
    main(sys.argv[1:])
