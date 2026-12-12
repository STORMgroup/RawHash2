#!/usr/bin/env python3
"""
mix_pod5.py — Deterministic 2-step POD5 sampling, global interleaving, extraction, and verification.

Creates realistic mixed-species nanopore datasets (e.g., contamination analysis or
mock metagenomic communities) where reads from all source datasets are uniformly
sampled and randomly interleaved across every output POD5 shard — matching real-time
sequencing arrival order (essential for --sequence-until and adaptive sampling benchmarks).

Reproducibility guarantee:
  Reproducibility is exact at the manifest level (identical read IDs, shard assignment,
  within-shard arrival order, and underlying raw signal arrays). Container bytes of
  output .pod5 files may differ across pod5 library versions or extraction runs.

Two-step workflow:
  Step 1 (`plan`):
    Scans POD5 read metadata (without loading raw signal arrays), deterministically
    selects and globally interleaves reads using portable SHA-256 keys parameterized
    by `--mix-name` and `--seed` (so distinct mixes are independent, not nested):
        select_key = SHA-256("{mix_name}:{seed}:select:{species}:{read_id}")
        order_key  = SHA-256("{mix_name}:{seed}:order:{species}:{read_id}")
    Writes a deterministic (mtime=0) gzipped TSV manifest with metadata headers and columns:
        shard   order   read_id   species   num_samples   sample_rate

  Step 2 (`extract`):
    Reads any pre-generated or freshly planned manifest and streams selected reads
    from source POD5 directories into balanced, globally interleaved POD5 shards
    (`pod5_files/mix_0000.pod5`, ...) using a 2-pass bounded-RAM pipeline.
    Optionally builds species-prefixed combined `ref.fa`, matching `reads_sup.fasta`,
    `true_mappings.paf`, and `ground_truth_abundance.tsv` (reporting manifest read
    fractions, signal-sample pore-time fractions, and basecalled read/base fractions).

  Step 3 (`verify`):
    Cross-checks manifest species labels against a combined-reference minimap2 PAF
    (`minimap2 -x map-ont ref.fa reads_sup.fasta`) and flags label-contradicting reads
    (e.g., cross-species contamination in a source prep) as well as unaligned reads.
"""

import argparse
import gzip
import hashlib
import shutil
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple


def open_text_read(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "rt", encoding="utf-8")


def open_binary_write(path: str):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    if path.endswith(".gz"):
        raw = open(path, "wb")
        # Deterministic gzip (mtime=0) so sha256 of .tsv.gz is reproducible across runs
        gz = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0)
        return gz, raw
    raw = open(path, "wb")
    return raw, None


def list_pod5_files(path_str: str) -> List[Path]:
    p = Path(path_str)
    if p.is_file():
        if p.suffix == ".pod5":
            return [p]
        raise ValueError(f"Expected .pod5 file or directory: {path_str}")
    if not p.is_dir():
        raise FileNotFoundError(f"POD5 path not found: {path_str}")
    files = sorted(f for f in p.rglob("*.pod5") if f.is_file())
    if not files:
        raise FileNotFoundError(f"No .pod5 files found under: {path_str}")
    return files


def sha256_key(text: str) -> bytes:
    return hashlib.sha256(text.encode("utf-8")).digest()


def load_exclude_ids(paths: Optional[List[str]], exclude_pod5_dirs: Optional[List[str]]) -> set:
    ids = set()
    for path in paths or []:
        with open_text_read(path) as fh:
            for ln in fh:
                s = ln.strip()
                if s and not s.startswith("#") and s != "read_id":
                    ids.add(s.split("\t")[0])
    if exclude_pod5_dirs:
        import pod5 as p5
        for pdir in exclude_pod5_dirs:
            for pf in list_pod5_files(pdir):
                with p5.Reader(pf) as reader:
                    for rid in reader.read_ids:
                        ids.add(str(rid))
    return ids


def parse_kv_arg(val: str, n_parts: int, flag_name: str) -> Tuple[str, ...]:
    parts = val.split(":", n_parts - 1)
    if len(parts) != n_parts or any(not x for x in parts):
        raise ValueError(f"Invalid {flag_name} '{val}'; expected {n_parts} colon-separated fields.")
    return tuple(parts)


def default_mix_name(out_path: str) -> str:
    name = Path(out_path).name
    for suf in (".tsv.gz", ".tsv", ".gz"):
        if name.endswith(suf):
            name = name[: -len(suf)]
    return name or "mix"


def cmd_plan(args: argparse.Namespace) -> None:
    import pod5 as p5

    mix_name = args.mix_name or default_mix_name(args.out)
    exclude_ids = load_exclude_ids(args.exclude_ids, args.exclude_pod5)
    # pooled entries: (order_key, read_id, species, num_samples, sample_rate)
    pooled: List[Tuple[bytes, str, str, int, int]] = []
    seen_global = set()
    species_counts: Dict[str, Tuple[int, int]] = {}
    sample_rates_by_sp: Dict[str, set] = defaultdict(set)

    for spec in args.spec:
        parts = spec.rsplit(":", 1)
        if len(parts) != 2:
            raise ValueError(f"Invalid --spec '{spec}'; expected SPECIES:POD5_DIR:COUNT")
        left, count_str = parts
        sp_parts = left.split(":", 1)
        if len(sp_parts) != 2:
            raise ValueError(f"Invalid --spec '{spec}'; expected SPECIES:POD5_DIR:COUNT")
        species, pod5_dir = sp_parts
        pod5_files = list_pod5_files(pod5_dir)

        # Read IDs + metadata (num_samples, sample_rate) lazily without decoding raw signals
        meta_by_id: Dict[str, Tuple[int, int]] = {}
        for pf in pod5_files:
            with p5.Reader(pf) as reader:
                for rec in reader.reads():
                    rstr = str(rec.read_id)
                    if rstr in exclude_ids:
                        continue
                    if rstr not in meta_by_id:
                        sr = int(rec.run_info.sample_rate)
                        meta_by_id[rstr] = (int(rec.num_samples), sr)
                        sample_rates_by_sp[species].add(sr)

        sorted_ids = sorted(meta_by_id.keys())
        n_avail = len(sorted_ids)
        if count_str.lower() == "all":
            n_want = n_avail
        else:
            n_want = int(count_str)
            if n_want <= 0:
                raise ValueError(f"COUNT must be > 0 or 'all' for {species}, got {count_str}")
            if n_want > n_avail:
                raise ValueError(
                    f"Requested {n_want} reads for '{species}', but only {n_avail} available in {pod5_dir}"
                )

        ranked = sorted(
            sorted_ids,
            key=lambda rid: sha256_key(f"{mix_name}:{args.seed}:select:{species}:{rid}"),
        )
        chosen = ranked[:n_want]
        species_counts[species] = (n_want, n_avail)

        for rid in chosen:
            if rid in seen_global:
                raise ValueError(f"Duplicate read_id across sources: {rid}")
            seen_global.add(rid)
            okey = sha256_key(f"{mix_name}:{args.seed}:order:{species}:{rid}")
            nsamp, srate = meta_by_id[rid]
            pooled.append((okey, rid, species, nsamp, srate))

    pooled.sort(key=lambda x: (x[0], x[1]))

    rpf = args.reads_per_file
    if rpf <= 0:
        raise ValueError(f"--reads-per-file must be > 0, got {rpf}")

    lines_sha = hashlib.sha256()
    fh, raw_fh = open_binary_write(args.out)
    try:
        meta_lines = [
            "# format=mix_pod5_v2\n",
            f"# mix_name={mix_name}\n",
            f"# seed={args.seed}\n",
            f"# reads_per_file={rpf}\n",
            "# select_key={mix_name}:{seed}:select:{species}:{read_id}\n",
            "# order_key={mix_name}:{seed}:order:{species}:{read_id}\n",
            f"# excluded_ids={len(exclude_ids)}\n",
            "shard\torder\tread_id\tspecies\tnum_samples\tsample_rate\n",
        ]
        for ml in meta_lines:
            b = ml.encode("utf-8")
            fh.write(b)
            lines_sha.update(b)
        for idx, (_okey, rid, species, nsamp, srate) in enumerate(pooled):
            shard = idx // rpf
            order = idx % rpf
            row = f"{shard}\t{order}\t{rid}\t{species}\t{nsamp}\t{srate}\n".encode("utf-8")
            fh.write(row)
            lines_sha.update(row)
    finally:
        fh.close()
        if raw_fh is not None:
            raw_fh.close()

    n_total = len(pooled)
    n_shards = (n_total + rpf - 1) // rpf if n_total else 0
    tot_pore_sec = sum(ns / sr for (_ok, _r, _sp, ns, sr) in pooled if sr > 0)
    print(f"[plan] Wrote {args.out}: mix={mix_name}, total_reads={n_total}, shards={n_shards} ({rpf}/shard), seed={args.seed}, excluded={len(exclude_ids)}")
    for sp, (nw, na) in species_counts.items():
        sp_sec = sum(ns / sr for (_ok, _r, s, ns, sr) in pooled if s == sp and sr > 0)
        pfrac = (100.0 * sp_sec / tot_pore_sec) if tot_pore_sec > 0 else 0.0
        rates_str = ",".join(str(x) for x in sorted(sample_rates_by_sp[sp]))
        print(f"  {sp:22s}: {nw:7d} / {na:7d} reads ({100.0 * nw / n_total:5.2f}% reads, {pfrac:5.2f}% pore_time, sr={rates_str}Hz)")
    print(f"  manifest_content_sha256: {lines_sha.hexdigest()}")


def load_manifest(path: str) -> Tuple[List[Tuple[int, int, str, str, int, int]], str, Dict[str, str]]:
    rows: List[Tuple[int, int, str, str, int, int]] = []
    meta: Dict[str, str] = {}
    h = hashlib.sha256()
    header_seen = False
    with open_text_read(path) as fh:
        for ln in fh:
            h.update(ln.encode("utf-8"))
            if ln.startswith("#"):
                kv = ln[1:].strip()
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    meta[k.strip()] = v.strip()
                continue
            if not header_seen:
                header_seen = True
                if not ln.startswith("shard\torder\tread_id\tspecies"):
                    raise ValueError(f"Unexpected manifest header in {path}: {ln!r}")
                continue
            if not ln.strip():
                continue
            parts = ln.rstrip("\n").split("\t")
            if len(parts) == 4:
                rows.append((int(parts[0]), int(parts[1]), parts[2], parts[3], 0, 0))
            elif len(parts) >= 6:
                rows.append((int(parts[0]), int(parts[1]), parts[2], parts[3], int(parts[4]), int(parts[5])))
            else:
                raise ValueError(f"Malformed manifest row: {ln!r}")
    return rows, h.hexdigest(), meta


def extract_pod5s(
    rows: List[Tuple[int, int, str, str, int, int]],
    sources: Dict[str, str],
    out_pod5_dir: Path,
    max_open_writers: int = 64,
    tmp_base: Optional[str] = None,
    overwrite: bool = False,
) -> None:
    import pod5 as p5

    out_pod5_dir.mkdir(parents=True, exist_ok=True)
    existing = sorted(out_pod5_dir.glob("mix_*.pod5"))
    if existing:
        if not overwrite:
            raise FileExistsError(
                f"{out_pod5_dir} already contains {len(existing)} mix_*.pod5 file(s). "
                "Pass --overwrite to replace them."
            )
        for old in existing:
            old.unlink()

    by_shard: Dict[int, List[Tuple[int, str, str]]] = defaultdict(list)
    species_wanted: Dict[str, Dict[str, int]] = defaultdict(dict)
    for shard, order, rid, sp, _ns, _sr in rows:
        by_shard[shard].append((order, rid, sp))
        species_wanted[sp][rid] = shard

    for sp in species_wanted:
        if sp not in sources:
            raise ValueError(f"Manifest requires species '{sp}', but no --source {sp}:PATH was provided.")

    all_shards = sorted(by_shard.keys())
    for sh in all_shards:
        by_shard[sh].sort(key=lambda x: x[0])

    src_files_by_sp = {sp: list_pod5_files(sources[sp]) for sp in species_wanted}

    if tmp_base is not None:
        Path(tmp_base).mkdir(parents=True, exist_ok=True)
    tmp_dir = Path(tempfile.mkdtemp(prefix="mix_pod5_", dir=tmp_base))
    try:
        total_written = 0
        for b_start in range(0, len(all_shards), max_open_writers):
            batch_shards = all_shards[b_start : b_start + max_open_writers]
            batch_set = set(batch_shards)

            # Pass 1: 1 sequential pass per source POD5 for reads in batch_shards
            tmp_paths = {sh: tmp_dir / f"tmp_shard_{sh:04d}.pod5" for sh in batch_shards}
            writers = {sh: p5.Writer(tmp_paths[sh]) for sh in batch_shards}
            try:
                for sp, rid_to_sh in species_wanted.items():
                    batch_wanted = {rid: sh for rid, sh in rid_to_sh.items() if sh in batch_set}
                    if not batch_wanted:
                        continue
                    remaining = set(batch_wanted.keys())
                    for pf in src_files_by_sp[sp]:
                        if not remaining:
                            break
                        with p5.Reader(pf) as reader:
                            file_ids = {str(x) for x in reader.read_ids}
                            hit_ids = remaining.intersection(file_ids)
                            if not hit_ids:
                                continue
                            for rec in reader.reads(selection=list(hit_ids)):
                                rid = str(rec.read_id)
                                sh = batch_wanted[rid]
                                writers[sh].add_read(rec.to_read())
                                remaining.discard(rid)
                    if remaining:
                        sample_missing = sorted(remaining)[:5]
                        raise RuntimeError(
                            f"Missing {len(remaining)} read_id(s) for species '{sp}' in {sources[sp]} "
                            f"(examples: {sample_missing})"
                        )
            finally:
                for w in writers.values():
                    w.close()

            # Pass 2: Load one shard at a time into RAM, reorder to exact manifest order, write final POD5
            for sh in batch_shards:
                expected_order = [rid for (_ord, rid, _sp) in by_shard[sh]]
                read_objs = {}
                with p5.Reader(tmp_paths[sh]) as reader:
                    for rec in reader.reads():
                        read_objs[str(rec.read_id)] = rec.to_read()
                if len(read_objs) != len(expected_order):
                    raise RuntimeError(
                        f"Shard {sh}: expected {len(expected_order)} reads, loaded {len(read_objs)}"
                    )
                final_path = out_pod5_dir / f"mix_{sh:04d}.pod5"
                with p5.Writer(final_path) as writer:
                    for rid in expected_order:
                        writer.add_read(read_objs[rid])
                total_written += len(expected_order)
                tmp_paths[sh].unlink()
                del read_objs

        print(f"[extract] Wrote {len(all_shards)} interleaved POD5 shard(s), {total_written} reads -> {out_pod5_dir}")
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def write_combined_ref(refs: List[Tuple[str, str]], out_ref: Path, prefix_contigs: bool) -> None:
    out_ref.parent.mkdir(parents=True, exist_ok=True)
    n_contigs = 0
    with open(out_ref, "wt", encoding="utf-8") as fout:
        for sp, rpath in refs:
            with open(rpath, "rt", encoding="utf-8") as fin:
                for ln in fin:
                    if ln.startswith(">"):
                        n_contigs += 1
                        hdr = ln[1:].rstrip("\n")
                        if prefix_contigs:
                            parts = hdr.split(None, 1)
                            cid = parts[0]
                            rest = (" " + parts[1]) if len(parts) > 1 else ""
                            fout.write(f">{sp}|{cid}{rest}\n")
                        else:
                            fout.write(ln)
                    else:
                        fout.write(ln)
    print(f"[extract] Wrote reference FASTA ({n_contigs} contigs, prefix={prefix_contigs}) -> {out_ref}")


def write_abundance_table(
    rows: List[Tuple[int, int, str, str, int, int]],
    out_dir: Path,
    reads_by_sp: Optional[Counter] = None,
    bases_by_sp: Optional[Counter] = None,
) -> None:
    manifest_reads_by_sp: Counter = Counter()
    samples_by_sp: Counter = Counter()
    pore_sec_by_sp: Dict[str, float] = defaultdict(float)
    for _sh, _ord, _rid, sp, ns, sr in rows:
        manifest_reads_by_sp[sp] += 1
        samples_by_sp[sp] += ns
        if sr > 0:
            pore_sec_by_sp[sp] += ns / float(sr)

    tot_manifest = sum(manifest_reads_by_sp.values())
    tot_pore_sec = sum(pore_sec_by_sp.values())
    tot_bc_reads = sum(reads_by_sp.values()) if reads_by_sp else 0
    tot_bases = sum(bases_by_sp.values()) if bases_by_sp else 0

    out_ab = out_dir / "ground_truth_abundance.tsv"
    with open(out_ab, "wt", encoding="utf-8") as fout:
        fout.write(
            "species\tmanifest_reads\tmanifest_read_frac\tsignal_samples\tpore_time_sec\tpore_time_frac"
            "\tbasecalled_reads\tbasecalled_read_frac\tbases\tbase_frac\n"
        )
        for sp in sorted(manifest_reads_by_sp.keys()):
            mr = manifest_reads_by_sp[sp]
            mrf = (mr / tot_manifest) if tot_manifest else 0.0
            ns = samples_by_sp[sp]
            psec = pore_sec_by_sp[sp]
            pf = (psec / tot_pore_sec) if tot_pore_sec > 0 else 0.0
            br = reads_by_sp[sp] if reads_by_sp else 0
            brf = (br / tot_bc_reads) if tot_bc_reads else 0.0
            bp = bases_by_sp[sp] if bases_by_sp else 0
            bf = (bp / tot_bases) if tot_bases else 0.0
            fout.write(
                f"{sp}\t{mr}\t{mrf:.6f}\t{ns}\t{psec:.3f}\t{pf:.6f}\t{br}\t{brf:.6f}\t{bp}\t{bf:.6f}\n"
            )
    print(f"[extract] Wrote ground-truth abundance (manifest_reads={tot_manifest:,}, pore_sec={tot_pore_sec:,.1f}, bases={tot_bases:,}) -> {out_ab}")


def write_combined_fasta_and_abundance(
    rows: List[Tuple[int, int, str, str, int, int]],
    fastas: Dict[str, str],
    out_dir: Path,
) -> None:
    wanted_by_sp: Dict[str, set] = defaultdict(set)
    for _sh, _ord, rid, sp, _ns, _sr in rows:
        wanted_by_sp[sp].add(rid)

    seqs: Dict[str, Tuple[str, str]] = {}
    bases_by_sp: Counter = Counter()
    reads_by_sp: Counter = Counter()

    for sp, fpath in fastas.items():
        wanted = wanted_by_sp.get(sp, set())
        if not wanted:
            continue
        cur_id = None
        cur_hdr = None
        cur_chunks: List[str] = []
        with open_text_read(fpath) as fh:
            for ln in fh:
                if ln.startswith(">"):
                    if cur_id is not None:
                        seq = "".join(cur_chunks)
                        seqs[cur_id] = (cur_hdr, seq)
                        bases_by_sp[sp] += len(seq)
                        reads_by_sp[sp] += 1
                    hdr = ln[1:].rstrip("\n")
                    rid = hdr.split()[0]
                    if rid in wanted:
                        cur_id = rid
                        cur_hdr = hdr
                        cur_chunks = []
                    else:
                        cur_id = None
                elif cur_id is not None:
                    cur_chunks.append(ln.strip())
            if cur_id is not None:
                seq = "".join(cur_chunks)
                seqs[cur_id] = (cur_hdr, seq)
                bases_by_sp[sp] += len(seq)
                reads_by_sp[sp] += 1

    out_fa = out_dir / "reads_sup.fasta"
    n_fa = 0
    with open(out_fa, "wt", encoding="utf-8") as fout:
        for _sh, _ord, rid, _sp, _ns, _sr in rows:
            item = seqs.get(rid)
            if item is not None:
                fout.write(f">{item[0]}\n{item[1]}\n")
                n_fa += 1

    print(f"[extract] Wrote {n_fa} / {len(rows)} basecalled reads -> {out_fa}")
    write_abundance_table(rows, out_dir, reads_by_sp=reads_by_sp, bases_by_sp=bases_by_sp)


def write_combined_paf(
    rows: List[Tuple[int, int, str, str, int, int]],
    pafs: Dict[str, str],
    out_paf: Path,
    prefix_contigs: bool,
) -> None:
    wanted_by_sp: Dict[str, set] = defaultdict(set)
    for _sh, _ord, rid, sp, _ns, _sr in rows:
        wanted_by_sp[sp].add(rid)

    by_rid: Dict[str, List[str]] = defaultdict(list)
    for sp, ppath in pafs.items():
        wanted = wanted_by_sp.get(sp, set())
        if not wanted:
            continue
        with open_text_read(ppath) as fh:
            for ln in fh:
                if not ln.strip() or ln.startswith("#"):
                    continue
                cols = ln.rstrip("\n").split("\t")
                if len(cols) < 12:
                    continue
                rid = cols[0]
                if rid not in wanted:
                    continue
                if prefix_contigs and cols[5] != "*":
                    cols[5] = f"{sp}|{cols[5]}"
                by_rid[rid].append("\t".join(cols) + "\n")

    n_lines = 0
    with open(out_paf, "wt", encoding="utf-8") as fout:
        for _sh, _ord, rid, _sp, _ns, _sr in rows:
            for ln in by_rid.get(rid, ()):
                fout.write(ln)
                n_lines += 1
    print(f"[extract] Wrote {n_lines} truth PAF records (prefix={prefix_contigs}) -> {out_paf}")


def cmd_extract(args: argparse.Namespace) -> None:
    rows, sha, meta = load_manifest(args.manifest)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    mname = meta.get("mix_name", "?")
    print(f"[extract] Loaded manifest {args.manifest}: {len(rows)} reads (mix={mname}, sha256={sha})")

    sources = {}
    for item in args.source:
        sp, path = parse_kv_arg(item, 2, "--source")
        sources[sp] = path

    if not args.skip_pod5:
        extract_pod5s(
            rows,
            sources,
            out_dir / "pod5_files",
            max_open_writers=args.max_open_writers,
            tmp_base=args.tmp_dir,
            overwrite=args.overwrite,
        )

    prefix_contigs = not args.no_prefix_contigs
    if args.ref:
        refs = [parse_kv_arg(item, 2, "--ref") for item in args.ref]
        write_combined_ref(refs, out_dir / "ref.fa", prefix_contigs=prefix_contigs)

    if args.fasta:
        fastas = dict(parse_kv_arg(item, 2, "--fasta") for item in args.fasta)
        write_combined_fasta_and_abundance(rows, fastas, out_dir)
    else:
        write_abundance_table(rows, out_dir)

    if args.paf:
        pafs = dict(parse_kv_arg(item, 2, "--paf") for item in args.paf)
        write_combined_paf(rows, pafs, out_dir / "true_mappings.paf", prefix_contigs=prefix_contigs)


def cmd_verify(args: argparse.Namespace) -> None:
    """Cross-check manifest species labels against a combined-reference PAF (SPECIES|contig targets)."""
    rows, sha, meta = load_manifest(args.manifest)
    label_by_rid = {rid: sp for (_sh, _ord, rid, sp, _ns, _sr) in rows}

    # Pick highest-MAPQ / longest-block primary alignment per read from combined PAF
    best_by_rid: Dict[str, Tuple[int, int, str, str]] = {}  # rid -> (mapq, bl, target_sp, contig)
    with open_text_read(args.combined_paf) as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            cols = ln.rstrip("\n").split("\t")
            if len(cols) < 12:
                continue
            rid = cols[0]
            if rid not in label_by_rid:
                continue
            is_sec = any(t == "tp:A:S" for t in cols[12:])
            if is_sec:
                continue
            tgt = cols[5]
            if tgt == "*":
                continue
            bl = int(cols[10])
            mq = int(cols[11])
            tsp = tgt.split("|", 1)[0] if "|" in tgt else tgt
            prev = best_by_rid.get(rid)
            if prev is None or (mq, bl) > (prev[0], prev[1]):
                best_by_rid[rid] = (mq, bl, tsp, tgt)

    stats: Dict[str, Counter] = defaultdict(Counter)
    flagged: List[Tuple[str, str, str, int, int, str]] = []

    for _sh, _ord, rid, sp, _ns, _sr in rows:
        stats[sp]["total"] += 1
        hit = best_by_rid.get(rid)
        if hit is None:
            stats[sp]["unaligned"] += 1
        else:
            mq, bl, tsp, tgt = hit
            if tsp == sp:
                stats[sp]["match"] += 1
            else:
                stats[sp]["contradict"] += 1
                if mq >= args.min_mapq and bl >= args.min_bl:
                    stats[sp]["contradict_hq"] += 1
                    flagged.append((rid, sp, tsp, mq, bl, tgt))

    out_dir = Path(args.out_dir) if args.out_dir else Path(args.combined_paf).parent
    out_dir.mkdir(parents=True, exist_ok=True)
    audit_path = out_dir / "label_audit.tsv"
    flag_path = out_dir / "flagged_label_contradictions.tsv"

    with open(audit_path, "wt", encoding="utf-8") as fout:
        fout.write("species\ttotal\tmatch\tmatch_pct\tunaligned\tunaligned_pct\tcontradict_all\tcontradict_hq\n")
        for sp in sorted(stats.keys()):
            st = stats[sp]
            tot = st["total"]
            m_cnt = st["match"]
            u_cnt = st["unaligned"]
            c_all = st["contradict"]
            c_hq = st["contradict_hq"]
            fout.write(
                f"{sp}\t{tot}\t{m_cnt}\t{100.0*m_cnt/tot:.2f}\t"
                f"{u_cnt}\t{100.0*u_cnt/tot:.2f}\t{c_all}\t{c_hq}\n"
            )
    with open(flag_path, "wt", encoding="utf-8") as fout:
        fout.write("read_id\tmanifest_species\taligned_species\tmapq\tbl\tcontig\n")
        for item in flagged:
            fout.write("\t".join(str(x) for x in item) + "\n")

    mname = meta.get("mix_name", "?")
    print(f"[verify] Manifest {args.manifest} (mix={mname}, sha256={sha[:12]}...):")
    for sp in sorted(stats.keys()):
        st = stats[sp]
        tot = st["total"]
        m_cnt = st["match"]
        u_cnt = st["unaligned"]
        c_all = st["contradict"]
        c_hq = st["contradict_hq"]
        print(
            f"  {sp:22s}: total={tot:6d} match={m_cnt:6d} ({100.0*m_cnt/tot:5.2f}%) "
            f"unaligned={u_cnt:5d} ({100.0*u_cnt/tot:5.2f}%) "
            f"contradict={c_all:4d} (hq={c_hq:4d})"
        )
    print(f"[verify] Wrote {audit_path} and {flag_path} ({len(flagged)} HQ contradictions)")


def main(argv: Optional[List[str]] = None) -> None:
    p = argparse.ArgumentParser(description="Deterministic 2-step POD5 sampler, interleaver, and label verifier.")
    sub = p.add_subparsers(dest="cmd", required=True)

    p_plan = sub.add_parser("plan", help="Step 1: deterministically sample and interleave read IDs into a manifest.")
    p_plan.add_argument("--spec", action="append", required=True, help="SPECIES:POD5_DIR:COUNT (COUNT is int or 'all')")
    p_plan.add_argument("--out", required=True, help="Output manifest path (.tsv or .tsv.gz)")
    p_plan.add_argument("--mix-name", default=None, help="Unique mix identifier mixed into SHA-256 keys (prevents nesting across mixes)")
    p_plan.add_argument("--seed", type=int, default=42, help="Deterministic seed [42]")
    p_plan.add_argument("--reads-per-file", type=int, default=4000, help="Target reads per output POD5 shard [4000]")
    p_plan.add_argument("--exclude-ids", action="append", default=[], help="File(s) of read IDs to exclude (repeatable)")
    p_plan.add_argument("--exclude-pod5", action="append", default=[], help="POD5 file/dir(s) whose read IDs should be excluded (repeatable)")
    p_plan.set_defaults(func=cmd_plan)

    p_ext = sub.add_parser("extract", help="Step 2: extract interleaved POD5 shards (and optional ref/truth) from a manifest.")
    p_ext.add_argument("--manifest", required=True, help="Input manifest (.tsv or .tsv.gz)")
    p_ext.add_argument("--source", action="append", required=True, help="SPECIES:POD5_DIR mapping")
    p_ext.add_argument("--out-dir", required=True, help="Output directory (creates pod5_files/ inside)")
    p_ext.add_argument("--ref", action="append", default=[], help="Optional SPECIES:REF_FASTA to build combined ref.fa")
    p_ext.add_argument("--fasta", action="append", default=[], help="Optional SPECIES:READS_FASTA to build reads_sup.fasta + ground_truth_abundance.tsv")
    p_ext.add_argument("--paf", action="append", default=[], help="Optional SPECIES:TRUTH_PAF to build true_mappings.paf")
    p_ext.add_argument("--no-prefix-contigs", action="store_true", help="Do not prefix contig names with 'SPECIES|' in ref.fa / true_mappings.paf")
    p_ext.add_argument("--max-open-writers", type=int, default=64, help="Max concurrent temp shard writers [64]")
    p_ext.add_argument("--tmp-dir", default=None, help="Optional temp directory for Pass 1 shard staging")
    p_ext.add_argument("--skip-pod5", action="store_true", help="Skip POD5 extraction (only generate ref/fasta/paf)")
    p_ext.add_argument("--overwrite", action="store_true", help="Allow overwriting existing mix_*.pod5 files in output directory")
    p_ext.set_defaults(func=cmd_extract)

    p_ver = sub.add_parser("verify", help="Step 3: cross-check manifest species labels against combined-ref PAF.")
    p_ver.add_argument("--manifest", required=True, help="Input manifest (.tsv or .tsv.gz)")
    p_ver.add_argument("--combined-paf", required=True, help="minimap2 PAF aligned to SPECIES|-prefixed combined ref.fa")
    p_ver.add_argument("--out-dir", default=None, help="Output directory for label_audit.tsv and flagged reads")
    p_ver.add_argument("--min-mapq", type=int, default=20, help="Min MAPQ to flag a high-confidence label contradiction [20]")
    p_ver.add_argument("--min-bl", type=int, default=300, help="Min alignment block length to flag a contradiction [300]")
    p_ver.set_defaults(func=cmd_verify)

    args = p.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
