#!/usr/bin/env bash
set -euo pipefail

# MOUSE-TPEX-NATIVE-SPLIT-FEASIBILITY-03
# Authoritative, read-only source staging for the two frozen accessions.
# No human inputs, target signature, threshold edits, or downstream analysis.

ROOT="${FEAS03_ROOT:-/home/data/t130627/coronary_Tcell/mouse_tpex_native/route02_feasibility03}"
mkdir -p "$ROOT/inputs/public_metadata" "$ROOT/inputs/GSE253555" "$ROOT/inputs/GSE246316" \
  "$ROOT/work/hto_demux" "$ROOT/work/broad_lineage_qc" "$ROOT/results/tables" \
  "$ROOT/results/figures" "$ROOT/logs" "$ROOT/reports"

download_once() {
  local url="$1"
  local out="$2"
  if [ -e "$out" ]; then
    echo "EXISTS $out"
    return 0
  fi
  echo "DOWNLOAD $url -> $out"
  curl --fail --location --retry 3 --retry-delay 2 --silent --show-error "$url" -o "$out"
}

download_once "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253555/soft/GSE253555_family.soft.gz" \
  "$ROOT/inputs/public_metadata/GSE253555_family.soft.gz"
download_once "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253555/suppl/filelist.txt" \
  "$ROOT/inputs/public_metadata/GSE253555_filelist.txt"
for f in \
  GSM8023157_M_barcodes.tsv.gz \
  GSM8023157_M_features.tsv.gz \
  GSM8023157_M_matrix.mtx.gz \
  GSM8023159_F_barcodes.tsv.gz \
  GSM8023159_F_features.tsv.gz \
  GSM8023159_F_matrix.mtx.gz; do
  gsm="${f%%_*}"
  download_once "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8023nnn/$gsm/suppl/$f" \
    "$ROOT/inputs/GSE253555/$f"
done

download_once "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246316/soft/GSE246316_family.soft.gz" \
  "$ROOT/inputs/public_metadata/GSE246316_family.soft.gz"
download_once "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246316/suppl/" \
  "$ROOT/inputs/public_metadata/GSE246316_suppl_index.html"

for f in \
  GSE246316_MousePlaque_LL_female_barcodes.tsv.gz \
  GSE246316_MousePlaque_LL_female_features.tsv.gz \
  GSE246316_MousePlaque_LL_female_matrix.mtx.gz \
  GSE246316_MousePlaque_LL_male_barcodes.tsv.gz \
  GSE246316_MousePlaque_LL_male_features.tsv.gz \
  GSE246316_MousePlaque_LL_male_matrix.mtx.gz; do
  download_once "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246316/suppl/$f" \
    "$ROOT/inputs/GSE246316/$f"
done

for gsm in GSM8023157 GSM8023158 GSM8023159 GSM8023160 GSM8395214 GSM8395215 GSM8395216 GSM8395217; do
  download_once "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=$gsm" \
    "$ROOT/inputs/public_metadata/${gsm}_runinfo.csv"
done

for srr in \
  SRR27605969 SRR27605970 SRR27605971 SRR27605972 \
  SRR27605953 SRR27605954 SRR27605955 SRR27605956 \
  SRR29818601 SRR29818602 SRR29818603 SRR29818604 \
  SRR29818617 SRR29818618 SRR29818619 SRR29818620; do
  report="$ROOT/inputs/public_metadata/${srr}_ena_filereport.tsv"
  download_once "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$srr&result=read_run&format=tsv" "$report"
done

# Record ENA FASTQ provenance for every run attached to each authorized GSM;
# the FASTQ itself remains unstaged when the processed matrix already contains
# the five HTO rows needed for assignment reconstruction.
for gsm in GSM8023157 GSM8023158 GSM8023159 GSM8023160 GSM8395214 GSM8395215 GSM8395216 GSM8395217; do
  runinfo="$ROOT/inputs/public_metadata/${gsm}_runinfo.csv"
  while IFS= read -r srr; do
    [ -n "$srr" ] || continue
    report="$ROOT/inputs/public_metadata/${srr}_ena_filereport.tsv"
    download_once "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$srr&result=read_run&format=tsv" "$report"
  done < <(tail -n +2 "$runinfo" | cut -d, -f1)
done

echo "STAGING_COMPLETE $(date -u +%Y-%m-%dT%H:%M:%SZ)"
