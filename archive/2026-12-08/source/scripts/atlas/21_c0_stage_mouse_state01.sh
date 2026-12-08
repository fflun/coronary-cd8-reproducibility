#!/usr/bin/env bash
set -euo pipefail

# C0-MOUSE-STATE-01 frozen accession staging.  This helper is intentionally
# separate from the historical C0-MOUSE-HOMOLOGY-01 staging helper.
# Existing files are resumed/skipped by aria2c; no source input is removed.

ROOT="${1:-/home/data/t130627/coronary_Tcell/atlas}"
RAW="${ROOT}/data/raw/C0_mouse"
mkdir -p "${RAW}" "${RAW}/GSE210719" "${RAW}/GSE209525" "${RAW}/GSE97310" "${RAW}/GSE154817"

download_one() {
  local url="$1"
  local path="$2"
  local dir base
  dir="$(dirname "${path}")"
  base="$(basename "${path}")"
  echo "DOWNLOAD_OR_RESUME ${url} -> ${path}"
  aria2c --continue=true --allow-overwrite=false --auto-file-renaming=false \
    --max-connection-per-server=8 --split=8 --min-split-size=1M \
    --file-allocation=none --connect-timeout=30 --timeout=60 \
    --max-tries=8 --retry-wait=5 --dir="${dir}" --out="${base}" "${url}"
  [[ -s "${path}" ]]
}

GEO="https://ftp.ncbi.nlm.nih.gov/geo"

for f in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz metadata.tsv.gz; do
  download_one "${GEO}/series/GSE210nnn/GSE210719/suppl/GSE210719_${f}" "${RAW}/GSE210719/GSE210719_${f}"
done

for i in 1 2 3 4 5 6; do
  case "${i}" in
    1) label="Male_reg";;
    2) label="Female_reg";;
    3) label="Male_HFD";;
    4) label="Female_HFD";;
    5) label="Male_HFD_VG";;
    6) label="Female_HFD_VG";;
  esac
  for kind in barcodes features matrix; do
    case "${kind}" in
      barcodes) suffix="_barcodes.tsv.gz";;
      features) suffix="_features.tsv.gz";;
      matrix) suffix="_matrix.mtx.gz";;
    esac
    file="GSE209525_Pool_${i}_${label}${suffix}"
    download_one "${GEO}/series/GSE209nnn/GSE209525/suppl/${file}" "${RAW}/GSE209525/${file}"
  done
done

download_one "${GEO}/series/GSE97nnn/GSE97310/suppl/GSE97310_10X_Matrices_CircRes2018.tar.gz" "${RAW}/GSE97310/GSE97310_10X_Matrices_CircRes2018.tar.gz"
download_one "${GEO}/series/GSE97nnn/GSE97310/suppl/GSE97310_README.txt" "${RAW}/GSE97310/GSE97310_README.txt"
download_one "${GEO}/series/GSE97nnn/GSE97310/suppl/GSE97310_RAW.tar" "${RAW}/GSE97310/GSE97310_RAW.tar"
if [[ ! -f "${RAW}/GSE97310/.extracted_v1" ]]; then
  tar -xzf "${RAW}/GSE97310/GSE97310_10X_Matrices_CircRes2018.tar.gz" -C "${RAW}/GSE97310"
  touch "${RAW}/GSE97310/.extracted_v1"
fi
if [[ ! -f "${RAW}/GSE97310/.raw_extracted_v1" ]]; then
  tar -xf "${RAW}/GSE97310/GSE97310_RAW.tar" -C "${RAW}/GSE97310"
  touch "${RAW}/GSE97310/.raw_extracted_v1"
fi
if [[ -f "${RAW}/GSE97310/GSM4042616_A11_filtered_gene_bc_matrices.tar.gz" && -f "${RAW}/GSE97310/GSM4042617_A12_filtered_gene_bc_matrices.tar.gz" && ! -f "${RAW}/GSE97310/.filtered_extracted_v1" ]]; then
  mkdir -p "${RAW}/GSE97310/GSM4042616_A11" "${RAW}/GSE97310/GSM4042617_A12"
  tar -xzf "${RAW}/GSE97310/GSM4042616_A11_filtered_gene_bc_matrices.tar.gz" -C "${RAW}/GSE97310/GSM4042616_A11"
  tar -xzf "${RAW}/GSE97310/GSM4042617_A12_filtered_gene_bc_matrices.tar.gz" -C "${RAW}/GSE97310/GSM4042617_A12"
  touch "${RAW}/GSE97310/.filtered_extracted_v1"
fi

download_one "${GEO}/series/GSE154nnn/GSE154817/suppl/GSE154817_RAW.tar" "${RAW}/GSE154817/GSE154817_RAW.tar"
if [[ ! -f "${RAW}/GSE154817/.extracted_v1" ]]; then
  tar -xf "${RAW}/GSE154817/GSE154817_RAW.tar" -C "${RAW}/GSE154817"
  touch "${RAW}/GSE154817/.extracted_v1"
fi

find "${RAW}" -type f ! -name '.extracted_v1' ! -name 'C0_mouse_raw_file_hashes.tsv' -printf '%p\t%s\t' -exec sha256sum {} \; | sed 's/  /\t/' | sort > "${RAW}/C0_mouse_raw_file_hashes.tsv"
echo "STAGING_COMPLETE $(date -Is)"
