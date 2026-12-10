#!/usr/bin/env python3

import sys
from pathlib import Path
import pandas as pd

DATABASE_FASTA = Path(sys.argv[1])
BLAST_OUT = Path(sys.argv[2])
PRODIGAL_FAA = Path(sys.argv[3])
OUTDIR = Path(sys.argv[4])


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


def parse_all_hits(blast_file, id_to_function, id_to_label, evalue_thr=1e-10, pident_thr=35.0, length_thr=50, bitscore_thr=50.0):
    hits = []
    found_functions = set()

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
    return df


def parse_prodigal_coords(faa_file):
    qcoords = {}
    for rec in SeqIO.parse(faa_file, "fasta"):
        hdr = rec.description
        try:
            parts = hdr.split('#')
            if len(parts) >= 3:
                left = parts[0].strip()
                start = int(parts[1].strip())
                end = int(parts[2].strip())
                base = left.split()[0].lstrip('>')
                contig = base
                if "_" in base:
                    prefix, tail = base.rsplit("_", 1)
                    if tail.isdigit():
                        contig = prefix
                qcoords[rec.id] = (contig, min(start, end), max(start, end))
        except Exception:
            continue
    return qcoords


def join_hits_with_coords(hits, qcoords):
    ghits = []
    for h in hits:
        q = h["q"]
        if q in qcoords:
            contig, s, e = qcoords[q]
            gh = dict(h)
            gh["contig"] = contig
            gh["start"] = s
            gh["end"] = e
            ghits.append(gh)
    return ghits


def evaluate_clusters_strict(
    clusters,
    flank=("trpE","trpG"),
    blockers=("capsid","terminase","integrase"),
    regulators=("prtN","prtR"),
    toxins=("holin","endolysin")
):
    results = []
    set_flank = set(x.lower() for x in flank)
    set_block = set(x.lower() for x in blockers)
    set_reg   = set(x.lower() for x in regulators)
    set_tox   = set(x.lower() for x in toxins)
    for clu in clusters:
        funcs = set(m["func"].lower() for m in clu["members"])
        step1_ok = set_flank.issubset(funcs)
        step2_ok = (len(funcs & set_block) == 0)
        step3_ok = set_reg.issubset(funcs)
        step4_ok = set_tox.issubset(funcs)
        results.append({
            "contig": clu["contig"],
            "start":  clu["start"],
            "end":    clu["end"],
            "core_defined": False,
            "members": clu["members"],
            "funcs":   funcs,
            "step1_ok": step1_ok, "step1_reason": None if step1_ok else "Missing flanking pair (trpE & trpG)",
            "step2_ok": step2_ok, "step2_reason": None if step2_ok else "Blocker(s) present (capsid/terminase/integrase)",
            "step3_ok": step3_ok, "step3_reason": None if step3_ok else "Missing regulators (prtN & prtR)",
            "step4_ok": step4_ok, "step4_reason": None if step4_ok else "Missing lysis genes (holin & endolysin)",
            "is_candidate": (step1_ok and step2_ok and step3_ok and step4_ok)
        })
    return results


def trim_cluster_by_flanks(cluster_eval, flank_markers=("trpE","trpG")):
    flank_set = set(x.lower() for x in flank_markers)
    for c in cluster_eval:
        if not c["step1_ok"]:
            continue
        flank_hits = [m for m in c["members"] if m["func"].lower() in flank_set]
        if len(flank_hits) < 2:
            continue
        trpE_hit = next((m for m in flank_hits if m["func"].lower() == "trpe"), None)
        trpG_hit = next((m for m in flank_hits if m["func"].lower() == "trpg"), None)
        if not trpE_hit or not trpG_hit:
            continue
        flanks_sorted = sorted([trpE_hit, trpG_hit], key=lambda x: x["start"])
        left_flank = flanks_sorted[0]
        right_flank = flanks_sorted[1]
        new_start = left_flank["end"] + 1
        new_end = right_flank["start"] - 1
        if new_start > new_end:
            continue
        c["start"] = new_start
        c["end"] = new_end
        c["core_defined"] = True
        new_members = []
        for m in c["members"]:
            if m["func"].lower() in flank_set:
                continue
            if m["start"] >= new_start and m["end"] <= new_end:
                new_members.append(m)
        c["members"] = new_members
        c["funcs"] = set(m["func"].lower() for m in new_members)
    return cluster_eval


def evaluate_trimmed_clusters(
    clusters_eval,
    blockers=("capsid","terminase","integrase"),
    regulators=("prtN","prtR"),
    toxins=("holin","endolysin"),
    min_cluster_span=13400
):
    set_block = set(x.lower() for x in blockers)
    set_reg = set(x.lower() for x in regulators)
    set_tox = set(x.lower() for x in toxins)
    minimum = max(0, int(min_cluster_span or 0))

    for c in clusters_eval:
        if not c.get("core_defined", False):
            c["core_span"] = None
            c["step5_ok"] = False
            c["step5_reason"] = "Unable to define an inter-flank core region"
            c["is_candidate"] = False
            continue

        funcs = set(m["func"].lower() for m in c["members"])
        c["funcs"] = funcs

        step2_ok = len(funcs & set_block) == 0
        step3_ok = set_reg.issubset(funcs)
        step4_ok = set_tox.issubset(funcs)
        core_span = c["end"] - c["start"] + 1
        step5_ok = minimum <= 0 or core_span >= minimum

        c["step2_ok"] = step2_ok
        c["step2_reason"] = None if step2_ok else "Blocker(s) present in trimmed core (capsid/terminase/integrase)"
        c["step3_ok"] = step3_ok
        c["step3_reason"] = None if step3_ok else "Missing regulators from trimmed core (prtN & prtR)"
        c["step4_ok"] = step4_ok
        c["step4_reason"] = None if step4_ok else "Missing lysis genes from trimmed core (holin & endolysin)"
        c["core_span"] = core_span
        c["step5_ok"] = step5_ok
        c["step5_reason"] = None if step5_ok else f"Trimmed core span below minimum ({core_span} < {minimum} bp)"
        c["is_candidate"] = (
            c["step1_ok"] and step2_ok and step3_ok and step4_ok and step5_ok
        )

    return clusters_eval


def main():
    id_to_function, id_to_label = parse_functional_mapping(DATABASE_FASTA)
    blast_hits = parse_all_hits(BLAST_OUT, id_to_function, id_to_label)
    prodigal_coords = parse_prodigal_coords(PRODIGAL_FAA)

    clusters_eval = []
    ghits = []
    if window_bp and window_bp > 0:
        qcoords = parse_prodigal_coords(PRODIGAL_FAA)

        ghits = join_hits_with_coords(hits, qcoords)

        if ghits:
            clusters = cluster_by_window(ghits, window_bp=window_bp)
            if min_cluster_span and min_cluster_span > 0:
                clusters = [
                    c for c in clusters
                    if (c["end"] - c["start"] + 1) >= min_cluster_span
                ]
            clusters_eval = evaluate_clusters_strict(
                clusters, flank=tuple(flank_markers), blockers=tuple(phage_blockers),
                regulators=tuple(regulatory_markers), toxins=tuple(toxin_markers)
            )
            clusters_eval = trim_cluster_by_flanks(clusters_eval, flank_markers)
            clusters_eval = evaluate_trimmed_clusters(
                clusters_eval,
                blockers=tuple(phage_blockers),
                regulators=tuple(regulatory_markers),
                toxins=tuple(toxin_markers),
                min_cluster_span=min_cluster_span
            )


if __name__ == "__main__":
    main()
