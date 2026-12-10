#!/usr/bin/env bash

set -euo pipefail

FASTA_IN=""
ID=""
BLAST_DB=""
OUTDIR=""
THREADS=""

show_help() {
    cat <<EOF
Usage: $(basename "$0") [OPTIONS]
Options:
  -f, --fasta_in                            Path to input fasta file
  -i, --id                                  Sample ID
  -b, --blast_db                            Path to input blast database
  -r, --threads                             No. threads to use
  -h, --help                                Show this message
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -f|--fasta_in)
            FASTA_IN="$2"
            shift 2
            ;;
        -i|--id)
            ID="$2"
            shift 2
            ;;
        -b|--blast_db)
            BLAST_DB="$2"
            shift 2
            ;;
        -o|--outdir)
            OUTDIR="$2"
            shift 2
            ;;
        -t|--threads)
            THREADS="$2"
            shift 2
            ;;
        -h|--help)
            show_help
            exit 0
            ;;
        --)
            shift
            break
            ;;
        -*)
            echo "Error: Unknown argument -> $1"
            exit 1
            ;;
        *)
            echo "Error: This script does not accept positional arguments"
            exit 1
            ;;
    esac
done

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

/bin/cluster_blast_output.py $ID database_tailocin.fasta $OUTDIR/blast_out.tsv $OUTDIR/my.proteins.faa $OUTDIR
rm $OUTDIR/blast_out.tsv
