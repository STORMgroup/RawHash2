#!/usr/bin/env python3
"""
Prepare GENCODE (human/mouse) or Ensembl (yeast/fungi) transcriptomes for
RawHash2 Direct RNA (-x rna / -x rna-fast) compacted gene-level indexing.

Pipeline:
  1. Parse raw GENCODE transcripts FASTA (.fa or .fa.gz) + GTF (.gtf or .gtf.gz),
     OR Ensembl cDNA + ncRNA FASTAs (.fa/.fa.gz).
  2. Emit standardized `>tx_id|gene_id[|gene_name]` FASTA (`*.txgene.fa`),
     `tx2gene.tsv`, and (for GENCODE) `tx_priority.tsv`
     (MANE_Select=3, Ensembl_canonical=2, appris_principal_1=1).
  3. Optionally invoke `compact_tx_by_gene` (flank=80, k=25, min-frag=60,
     --eq-classes, --decoy-frac 0.0) to produce the exact compacted FASTA
     used by `rawhash2 -x rna -d <out.ind> -p 9mer_levels_v1.txt <compact.fa>`.
"""
import argparse
import gzip
import os
import re
import subprocess
import sys

DEFAULT_GENCODE_BIOTYPES = {
    "protein_coding",
    "lncRNA",
    "rRNA",
    "rRNA_pseudogene",
    "Mt_rRNA",
    "Mt_tRNA",
}

def open_maybe_gz(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")

def iter_fasta(path):
    hdr = None
    chunks = []
    with open_maybe_gz(path) as f:
        for line in f:
            if line.startswith(">"):
                if hdr is not None:
                    yield hdr, "".join(chunks)
                hdr = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.strip())
    if hdr is not None:
        yield hdr, "".join(chunks)

def write_wrapped(out, seq, width=60):
    if width <= 0:
        out.write(seq + "\n")
    else:
        for i in range(0, len(seq), width):
            out.write(seq[i:i + width] + "\n")

def build_gencode(args):
    biotypes = set(args.biotypes.split(",")) if args.biotypes else DEFAULT_GENCODE_BIOTYPES
    os.makedirs(args.out_dir, exist_ok=True)
    txgene_fa = os.path.join(args.out_dir, f"{args.prefix}.pcmt.txgene.fa")
    tx2g_tsv = os.path.join(args.out_dir, "tx2gene.tsv")
    prio_tsv = os.path.join(args.out_dir, "tx_priority.tsv")

    n_in = n_kept = 0
    with open(txgene_fa, "w") as fa_out, open(tx2g_tsv, "w") as t2g_out:
        t2g_out.write("tx_id\tgene_id\tgene_name\tbiotype\n")
        for hdr, seq in iter_fasta(args.transcripts):
            n_in += 1
            parts = hdr.split("|")
            if len(parts) < 8:
                continue
            tid, gid, gname, biotype = parts[0], parts[1], parts[5], parts[7]
            if biotype not in biotypes:
                continue
            n_kept += 1
            fa_out.write(f">{tid}|{gid}|{gname}\n")
            write_wrapped(fa_out, seq.upper(), args.wrap)
            t2g_out.write(f"{tid}\t{gid}\t{gname}\t{biotype}\n")
    print(f"[gencode] {args.prefix}: kept {n_kept}/{n_in} transcripts -> {txgene_fa}", file=sys.stderr)

    if args.gtf:
        prio = {}
        rx_tid = re.compile(r'transcript_id "([^"]+)"')
        rx_tag = re.compile(r'tag "([^"]+)"')
        with open_maybe_gz(args.gtf) as f:
            for line in f:
                if not line or line[0] == "#":
                    continue
                cols = line.split("\t", 9)
                if len(cols) < 9 or cols[2] != "transcript":
                    continue
                m = rx_tid.search(cols[8])
                if not m:
                    continue
                tid = m.group(1)
                tags = set(rx_tag.findall(cols[8]))
                p = 0
                if "MANE_Select" in tags:
                    p = 3
                elif "Ensembl_canonical" in tags:
                    p = 2
                elif "appris_principal_1" in tags:
                    p = 1
                if p > prio.get(tid, 0):
                    prio[tid] = p
        with open(prio_tsv, "w") as out:
            for tid in sorted(prio):
                out.write(f"{tid}\t{prio[tid]}\n")
        print(f"[gencode] wrote {len(prio)} prioritized transcripts -> {prio_tsv}", file=sys.stderr)
    else:
        prio_tsv = None

    return txgene_fa, prio_tsv

def build_ensembl(args):
    os.makedirs(args.out_dir, exist_ok=True)
    txgene_fa = os.path.join(args.out_dir, f"{args.prefix}.txgene.fa")
    tx2g_tsv = os.path.join(args.out_dir, "tx2gene.tsv")
    rx_gene = re.compile(r"\bgene:([^\s]+)")
    n_kept = 0
    with open(txgene_fa, "w") as fa_out, open(tx2g_tsv, "w") as t2g_out:
        t2g_out.write("tx_id\tgene_id\n")
        for fa_path in args.fastas:
            for hdr, seq in iter_fasta(fa_path):
                tid = hdr.split()[0]
                m = rx_gene.search(hdr)
                gid = m.group(1) if m else tid
                n_kept += 1
                fa_out.write(f">{tid}|{gid}\n")
                write_wrapped(fa_out, seq.upper(), args.wrap)
                t2g_out.write(f"{tid}\t{gid}\n")
    print(f"[ensembl] {args.prefix}: wrote {n_kept} transcripts -> {txgene_fa}", file=sys.stderr)
    return txgene_fa, None

def run_compactor(compactor, txgene_fa, prio_tsv, out_fa, flank, k, min_frag, decoy_frac):
    cmd = [
        compactor, txgene_fa, out_fa, str(flank),
        "--k", str(k), "--min-frag", str(min_frag),
        "--eq-classes", "--decoy-frac", str(decoy_frac),
    ]
    if prio_tsv:
        cmd.extend(["--prio", prio_tsv])
    print("[compact] running:", " ".join(cmd), file=sys.stderr)
    subprocess.run(cmd, check=True)

def main():
    ap = argparse.ArgumentParser(description="Prepare and compact transcriptomes for RawHash2 Direct RNA.")
    sub = ap.add_subparsers(dest="mode", required=True)

    p_gc = sub.add_parser("gencode", help="Prepare from GENCODE transcripts.fa.gz and annotation.gtf.gz")
    p_gc.add_argument("--transcripts", required=True, help="GENCODE transcripts FASTA (.fa or .fa.gz)")
    p_gc.add_argument("--gtf", default=None, help="GENCODE annotation GTF (.gtf or .gtf.gz) for MANE/canonical priority")
    p_gc.add_argument("--prefix", required=True, help="Output prefix (e.g. gencode.v47 or gencode.vM36)")
    p_gc.add_argument("--out-dir", required=True, help="Output directory")
    p_gc.add_argument("--biotypes", default=None, help="Comma-separated transcript biotypes to keep")
    p_gc.add_argument("--wrap", type=int, default=60, help="FASTA line wrap width (0 = single line) [60]")
    p_gc.add_argument("--compactor", default=None, help="Path to compiled compact_tx_by_gene binary")
    p_gc.add_argument("--compact-out", default=None, help="Compacted output FASTA path")
    p_gc.add_argument("--flank", type=int, default=80)
    p_gc.add_argument("--k", type=int, default=25)
    p_gc.add_argument("--min-frag", type=int, default=60)
    p_gc.add_argument("--decoy-frac", type=float, default=0.0)

    p_en = sub.add_parser("ensembl", help="Prepare from Ensembl cDNA/ncRNA FASTAs (e.g. yeast R64)")
    p_en.add_argument("--fastas", nargs="+", required=True, help="Input FASTA(.gz) files (e.g. cdna.fa.gz ncrna.fa.gz)")
    p_en.add_argument("--prefix", required=True, help="Output prefix (e.g. scer)")
    p_en.add_argument("--out-dir", required=True, help="Output directory")
    p_en.add_argument("--wrap", type=int, default=60)
    p_en.add_argument("--compactor", default=None, help="Path to compiled compact_tx_by_gene binary")
    p_en.add_argument("--compact-out", default=None, help="Compacted output FASTA path")
    p_en.add_argument("--flank", type=int, default=80)
    p_en.add_argument("--k", type=int, default=25)
    p_en.add_argument("--min-frag", type=int, default=60)
    p_en.add_argument("--decoy-frac", type=float, default=0.0)

    args = ap.parse_args()
    if args.mode == "gencode":
        txgene_fa, prio_tsv = build_gencode(args)
    else:
        txgene_fa, prio_tsv = build_ensembl(args)

    if args.compactor:
        out_fa = args.compact_out or os.path.join(args.out_dir, f"{args.prefix}.compact_f{args.flank}_eq.fa")
        run_compactor(args.compactor, txgene_fa, prio_tsv, out_fa, args.flank, args.k, args.min_frag, args.decoy_frac)

if __name__ == "__main__":
    main()
