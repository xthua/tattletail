#!/usr/bin/env bash

set -euo pipefail

FASTA_IN=/pub63/tom22/jo-data/assembly/results/01-ASSEMBLIES/AZ10A_contigs.fa
BLAST_DB=/pub63/tom22/pipelines/tattletail/database_tailocin/database_tailocin
OUTDIR=out
THREADS=16

mkdir -p $OUTDIR

prodigal \
    -i $FASTA_IN \
    -o $OUTDIR/my.genes \
    -a $OUTDIR/my.proteins.faa

blastp \
    -query $OUTDIR/my.proteins.faa \
    -db $BLAST_DB \
    -out $OUTDIR/blast_out.tmp \
    -evalue 1e-10 \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore" \
    -num_threads $THREADS

# # format blast report
fields="qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"
echo $fields | tr ' ' '\t' > $OUTDIR/blast_out.tsv
cat $OUTDIR/blast_out.tmp >> $OUTDIR/blast_out.tsv
rm $OUTDIR/blast_out.tmp

bin/cluster_blast_output.py database_tailocin.fasta $OUTDIR/blast_out.tsv $OUTDIR/my.proteins.faa $OUTDIR
