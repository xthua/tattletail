#!/usr/bin/env python3

import argparse
import sys
import subprocess
from pathlib import Path
import pandas as pd
from Bio import SeqIO


def parse_args():
    parser = argparse.ArgumentParser(
        description="TattleTail_lite",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "-i", "--id", 
        type=str,
        required=True,
        help="Sample/genome identifier"
    )
    parser.add_argument(
        "-q", "--query", 
        type=Path, 
        required=True,
        help="Input contigs to screen for tailocins"
    )
    parser.add_argument(
        "-d", "--database_fasta", 
        type=Path, 
        required=True,
        help="Database FASTA file"
    )
    parser.add_argument(
        "-b", "--blast_db", 
        type=Path, 
        required=True,
        help="Path to BLAST database"
    )
    parser.add_argument(
        "-o", "--outdir", 
        type=Path, 
        required=True,
        help="Output directory"
    )
    parser.add_argument(
        "-t", "--threads", 
        type=int, 
        default=8,
        help="No. threads to use"
    )

    markers = parser.add_argument_group("markers")
    markers.add_argument(
        "--flanks", 
        nargs="+", 
        default=["trpE", "trpG"],
        help="Flanking marker functions bounding the locus"
    )
    markers.add_argument(
        "--regulators", 
        nargs="+", 
        default=["prtN", "prtR"],
        help="Regulator functions required in the locus"
    )
    markers.add_argument(
        "--toxins", 
        nargs="+", 
        default=["holin", "endolysin"],
        help="Lysis functions required in the locus"
    )
    markers.add_argument(
        "--blockers", 
        nargs="+", 
        default=["capsid", "terminase", "integrase"],
        help="Functions that disqualify a cluster"
    )

    blast = parser.add_argument_group("Blast Thresholds")
    blast.add_argument(
        "--evalue", 
        type=float, 
        default=1e-10, 
        help="Maximum e-value"
    )
    blast.add_argument(
        "--pident", 
        type=float, 
        default=35.0, 
        help="Minimum percent identity"
    )
    blast.add_argument(
        "--length", 
        type=int, 
        default=50, 
        help="Minimum alignment length"
    )
    blast.add_argument(
        "--bitscore", 
        type=float, 
        default=50.0, 
        help="Minimum bit score"
    )

    cluster = parser.add_argument_group("Cluster Thresholds")
    cluster.add_argument(
        "--window_bp", 
        type=int, 
        default=15000,
        help="Maximum gap (bp) between hits in a cluster")
    cluster.add_argument(
        "--min-cluster-span", 
        type=int,
        default=13400,
        help="Minimum cluster span (bp)"
    )
    return parser.parse_args()
    

def run_prodigal(query: Path, outdir: Path) -> tuple[Path, Path]:
    genes = outdir / "my.genes"
    proteins = outdir / "my.proteins.faa"
    cmd = [
        "prodigal", 
        "-i", query, 
        "-o", genes, 
        "-a", proteins
    ]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
       print(f"prodigal failed: {e}\n{e.returncode}\n{e.stderr}")
       raise
    return genes, proteins


def run_blast(proteins: Path, blast_db: Path, outdir: Path, evalue: float, threads: int) -> Path:
    blast_out = outdir / "blast_out.tsv"
    cmd = [
        "blastp",
        "-query", str(proteins),
        "-db", str(blast_db),
        "-out", str(blast_out),
        "-evalue", str(evalue),
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore",
        "-num_threads", str(threads)
    ]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
       print(f"BLASTP failed: {e}\n{e.returncode}\n{e.stderr}")
       raise
    return blast_out


def parse_functional_mapping(database_fasta: Path) -> tuple[dict[str], dict[str]]:
    id_to_function = {}
    id_to_label = {}
    with open(database_fasta) as f:
        for line in f:
            if line.startswith('>'):
                header = line.strip()[1:].strip()
                space_parts = header.split(maxsplit=1)
                prot_id = space_parts[0]
                
                if len(space_parts) > 1 and '~~~' in space_parts[1]:
                    tilde_parts = space_parts[1].split('~~~')
                    label = tilde_parts[0].strip() if tilde_parts else prot_id
                else:
                    label = prot_id
                
                function = label.split('_')[0].lower()
                id_to_function[prot_id] = function
                id_to_label[prot_id] = label

    return id_to_function, id_to_label


def parse_all_hits(
    blast_file: Path, 
    id_to_function: dict[str], 
    id_to_label: dict[str], 
    evalue_thr: float, 
    pident_thr: float, 
    length_thr: int, 
    bitscore_thr: float
) -> tuple[pd.DataFrame, set[str]]:

    if not blast_file.exists():
        print("ERROR: Blast file does not exist, exiting...")
        sys.exit(1)

    headers = [
        "qseqid", 
        "sseqid", 
        "pident", 
        "length", 
        "mismatch", 
        "gapopen", 
        "qstart", 
        "qend", 
        "sstart", 
        "send", 
        "evalue", 
        "bitscore"
    ]
    df = pd.read_csv(blast_file, sep="\t", header=None, names=headers)

    df = df[df["evalue"] < evalue_thr]
    df = df[df["pident"] > pident_thr]
    df = df[df["length"] > length_thr]
    df = df[df["bitscore"] > bitscore_thr]

    df = df.assign(
        function=df["sseqid"].map(id_to_function).fillna("unknown"),
        label=df["sseqid"].map(id_to_label).fillna(df["sseqid"]),
    )

    df = df[df["function"] != "unknown"].reset_index(drop=True)
    df = df[["qseqid", "sseqid", "function", "label", "pident", "length", "bitscore", "evalue"]]

    return df, set(df["function"])


def parse_prodigal_coords(faa_file: Path) -> pd.DataFrame:
    rows = []
    for rec in SeqIO.parse(faa_file, "fasta"):
        try:
            parts = rec.description.split("#")
            left = parts[0].strip()
            start = int(parts[1].strip())
            end = int(parts[2].strip())
            contig = left.split("_")[0].lstrip(">")
            rows.append({
                "qseqid": rec.id,
                "contig": contig,
                "start": min(start, end),
                "end": max(start, end),
            })
        except Exception:
            continue
    return pd.DataFrame(rows)


def cluster_by_window(hits_df: pd.DataFrame, window_bp: int, min_cluster_span: int) -> pd.DataFrame:
    df = hits_df.sort_values(["contig", "start"]).reset_index(drop=True)

    prev_end = (
        df.groupby("contig")["end"].cummax()
        .groupby(df["contig"]).shift()
    )
    new_cluster = prev_end.isna() | (df["start"] - prev_end > window_bp)
    df["cluster"] = new_cluster.cumsum() - 1

    span = (
        df.groupby("cluster")["end"].transform("max")
        - df.groupby("cluster")["start"].transform("min")
    )
    df = df[span >= min_cluster_span]
    return df


def evaluate_clusters(
    df: pd.DataFrame, 
    flanks: tuple[str], 
    blockers: tuple[str], 
    regulators: tuple[str], 
    toxins: tuple[str], 
    min_cluster_span: int
) -> pd.DataFrame:

    set_flank = set(x.lower() for x in flanks)
    set_block = set(x.lower() for x in blockers)
    set_reg = set(x.lower() for x in regulators)
    set_tox = set(x.lower() for x in toxins)

    rows = []
    for cluster_id, g in df.groupby("cluster"):
        g = g.sort_values(["start", "end"])

        core = g
        step1_ok = set_flank.issubset(set(g["function"]))
        if step1_ok:
            first, last = g.iloc[0], g.iloc[-1]
            drop = set()
            if first["function"] in set_flank:
                drop.add(first["qseqid"])
            if last["function"] in set_flank:
                drop.add(last["qseqid"])
            core = g[~g["qseqid"].isin(drop)]
        
        funcs = set(core["function"])

        step2_ok = funcs.isdisjoint(set_block)
        step3_ok = set_reg.issubset(funcs)
        step4_ok = set_tox.issubset(funcs)

        core_span = core["end"].max() - core["start"].min() + 1
        step5_ok = core_span >= min_cluster_span

        rows.append({
            "contig": g["contig"].iat[0],
            "start": g["start"].min(),
            "end": g["end"].max(),
            "step1_ok": step1_ok, 
            "step1_reason": "n/a" if step1_ok else "Missing flanking pair (trpE & trpG)",
            "step2_ok": step2_ok, 
            "step2_reason": "n/a" if step2_ok else "Blocker(s) present (capsid/terminase/integrase)",
            "step3_ok": step3_ok, 
            "step3_reason": "n/a" if step3_ok else "Missing regulators (prtN & prtR)",
            "step4_ok": step4_ok, 
            "step4_reason": "n/a" if step4_ok else "Missing lysis genes (holin & endolysin)",
            "step5_ok": step5_ok, 
            "step5_reason": "n/a" if step5_ok else f"WARNING: Minimum trimmed core span is {core_span} bp",
            "is_candidate": step1_ok and step2_ok and step3_ok and step4_ok,
        })
    return pd.DataFrame(rows)


def main():
    args = parse_args()

    genes, proteins = run_prodigal(args.query, args.outdir)
    blast_tsv = run_blast(proteins, args.blast_db, args.outdir, args.evalue, args.threads)

    id_to_function, id_to_label = parse_functional_mapping(args.database_fasta)
    
    hits_df, found_functions = parse_all_hits(
        blast_tsv, 
        id_to_function, 
        id_to_label, 
        args.evalue, 
        args.pident, 
        args.length, 
        args.bitscore
    )
    
    coords_df = parse_prodigal_coords(proteins)

    df = hits_df.merge(coords_df, on="qseqid", how="left")
    df = cluster_by_window(df, args.window_bp, args.min_cluster_span)

    clusters_eval = evaluate_clusters(
        df, 
        args.flanks, 
        args.blockers, 
        args.regulators, 
        args.toxins, 
        args.min_cluster_span
    )

    df.to_csv(args.outdir / f"{args.id}_clusters.tsv", sep="\t", index=None)
    clusters_eval.to_csv(args.outdir / f"{args.id}_cluster_evalutation.tsv", sep="\t", index=None)


if __name__ == "__main__":
    main()
