#!/usr/bin/env bash
# Download the public inputs into data/raw/ (about 6 MB).
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/raw
cd data/raw
# BRCA1 saturation genome editing scores (Findlay et al., Nature 2018), from MaveDB
curl -sSf -o brca1_sge_scores.csv "https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00000097-0-2/scores"
# BRCA1 coding sequence and protein (RefSeq)
curl -sSf -o NM_007294.3_cds.fa "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_007294.3&rettype=fasta_cds_na&retmode=text"
curl -sSf -o NP_009225.1.fa "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=NP_009225.1&rettype=fasta&retmode=text"
# NMR structure of the BRCA1-BARD1 RING heterodimer with zinc (PDB 1JM7)
curl -sSf -o 1JM7.cif "https://files.rcsb.org/download/1JM7.cif"
# AlphaFold model of full-length BRCA1
curl -sSfL -A "Mozilla/5.0" -o AF-P38398.cif "https://alphafold.ebi.ac.uk/files/AF-P38398-F1-model_v6.cif"
echo "done"; ls -la
