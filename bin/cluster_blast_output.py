#!/usr/bin/env python3

import sys
from pathlib import Path
import pandas as pd
from Bio import SeqIO

ID = sys.argv[1]
DATABASE_FASTA = Path(sys.argv[2])
BLAST_OUT = Path(sys.argv[3])
PRODIGAL_FAA = Path(sys.argv[4])
OUTDIR = Path(sys.argv[5])

FLANKS = ("trpE", "trpG")
REGULATORS = ("prtN", "prtR")
TOXINS = ("holin", "endolysin")
BLOCKERS = ("capsid", "terminase", "integrase")

EVALUE_THR = 1e-10
PIDENT_THR = 35.0
LENGTH_THR = 50
BITSCORE_THR = 50.0

WINDOW_BP = 15000
MIN_CLUSTER_SPAN = 15000


def parse_functional_mapping(database_fasta):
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


def parse_all_hits(blast_file, id_to_function, id_to_label, evalue_thr=EVALUE_THR, pident_thr=PIDENT_THR, length_thr=LENGTH_THR, bitscore_thr=BITSCORE_THR):
    if not blast_file.exists():
        print("ERROR: Blast file does not exist, exiting...")
        sys.exit(1)

    df = pd.read_csv(blast_file, sep="\t")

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


def parse_prodigal_coords(faa_file):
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


def cluster_by_window(hits_df, window_bp=WINDOW_BP, min_cluster_span=MIN_CLUSTER_SPAN):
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


def evaluate_clusters(df, flanks=FLANKS, blockers=BLOCKERS, regulators=REGULATORS, toxins=TOXINS, min_cluster_span=MIN_CLUSTER_SPAN):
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
            "step1_ok": step1_ok, "step1_reason": "n/a" if step1_ok else "Missing flanking pair (trpE & trpG)",
            "step2_ok": step2_ok, "step2_reason": "n/a" if step2_ok else "Blocker(s) present (capsid/terminase/integrase)",
            "step3_ok": step3_ok, "step3_reason": "n/a" if step3_ok else "Missing regulators (prtN & prtR)",
            "step4_ok": step4_ok, "step4_reason": "n/a" if step4_ok else "Missing lysis genes (holin & endolysin)",
            "step5_ok": step5_ok, "step5_reason": "n/a" if step5_ok else f"WARNING: Trimmed core span below minimum ({core_span} < {min_cluster_span} bp)",
            "is_candidate": step1_ok and step2_ok and step3_ok and step4_ok,
        })
    return pd.DataFrame(rows)


def main():
    id_to_function, id_to_label = parse_functional_mapping(DATABASE_FASTA)
    hits_df, found_functions = parse_all_hits(BLAST_OUT, id_to_function, id_to_label)
    prodigal_coords = parse_prodigal_coords(PRODIGAL_FAA)

    coords_df = parse_prodigal_coords(PRODIGAL_FAA)
    df = hits_df.merge(coords_df, on="qseqid", how="left")
    df = cluster_by_window(df)
    clusters_eval = evaluate_clusters(df)

    df.to_csv(OUTDIR / f"{ID}_clusters.tsv", sep="\t", index=None)
    clusters_eval.to_csv(OUTDIR / f"{ID}_cluster_evalutation.tsv", sep="\t", index=None)


if __name__ == "__main__":
    main()
