# TattleTail_lite: Pyocin Prediction Tool (v1.0)

TattleTail is a command-line pipeline for identifying **canonical candidate pyocin-encoding regions** in *Pseudomonas aeruginosa* genome assemblies. It combines gene prediction, BLASTP searches, genomic coordinates, and rule-based filtering.

TattleTail_lite produces the same results as TattleTail whilst running in substantially less time. It was modifed for use in the PhageMiner pipeline and is not guaranteed to work outside this environment.

Version 1.0 evaluates:

- the flanking genes `trpE` and `trpG`;
- the regulatory genes `prtN` and `prtR`;
- the lysis genes `holin` and `endolysin`; 
- qualifying `capsid`-, `terminase`-, or `integrase`-like blocker hits.


## Scope and interpretation

TattleTail v1.0 is designed to identify canonical candidates occurring between `trpE` and `trpG`. Therefore:

- the required markers must be detected on the same contig;
- non-canonical loci outside this genomic context may not be detected;
- a locus split across contigs may produce a false-negative result;
- a prediction does not demonstrate that a locus is functional; 
- “no candidate found” means that no region passed the selected rules and parameters, not necessarily that the genome lacks all pyocin-related genes.

## Workflow

For each genome, TattleTail:

1. predicts proteins with Prodigal;
2. searches them against the TattleTail protein database using BLASTP;
3. filters hits by identity, alignment length, E-value and bit score;
4. joins qualifying hits to genomic coordinates;
5. groups consecutive hits on the same contig when their separation does not exceed `--window`;
6. evaluates each preliminary hit cluster for a valid `trpE` and `trpG` flanking pair and defines the inter-flank core when such a pair is available;
7. evaluates the preliminary hit cluster for `prtN`, `prtR`, `holin`, and `endolysin`;
8. applies the selected phage-blocker rule to the preliminary hit cluster;
9. applies `--min-cluster-span` to the trimmed inter-flank core when that core can be defined.

Under the default cluster-level rule, one qualifying `capsid`-, `terminase`-, or `integrase`-like BLASTP hit within a preliminary hit cluster is sufficient for that cluster to fail the phage-blocker criterion, regardless of whether an inter-flank core can be defined.

## Requirements

- Python 3.10.20
- Biopython 1.87
- Prodigal 2.6.3
- NCBI BLAST+ 2.17.0 

Other compatible versions may also work but have not been tested systematically.

## Installation

### Clone the repository

```bash
git clone https://github.com/tmorr-12/tattletail_lite.git
cd tattletail_lite
```

### Create a reproducible Conda environment

The repository provides an `environment.yml` file containing the tested dependency versions. Create the complete software environment with one command:

```bash
conda env create -f environment.yml
conda activate tattletail_env
```

On Linux, the following command can be used to confirm that the executables are being obtained from the activated Conda environment:

```bash
which python prodigal blastp makeblastdb
```

## Database preparation

### TattleTail protein database

The repository must contain the supplied `database_tailocin.fasta`. Build and verify the BLAST database:

```bash
makeblastdb \
    -in database_tailocin.fasta \
    -dbtype prot \
    -out database_tailocin

blastdbcmd -db database_tailocin -info
```

## Usage

```bash
TattleTail_lite.py --id <sample_id> --query <sample_fasta> --database_fasta database_tailocin.fasta --blast_db database_tailocin/database_tailocin --outdir <path/to/outdir>
```
See all commands:
```bash
TattleTail.py --help
```

## Citation

If you use TattleTail_lite in your research, please cite:

Rayhaan G. Pais, Weilian Chen, Sebastian Leptihn, Xiaoting Hua, Belinda Loh  
TattleTail: A Rule-Based Tool for Identifying Canonical Pyocin-Encoding Gene Clusters in *Pseudomonas aeruginosa*.  
Computational and Structural Biotechnology Journal. 2026;35(1):0230.  
https://doi.org/10.34133/csbj.0230  

