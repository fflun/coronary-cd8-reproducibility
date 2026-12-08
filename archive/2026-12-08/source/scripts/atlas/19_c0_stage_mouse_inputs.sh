#!/usr/bin/env bash
set -euo pipefail

# C0-MOUSE-HOMOLOGY-01 frozen accession staging.
# Existing non-empty files are never overwritten.  This script is run only
# after the human orthogonal signature has been frozen by the R preflight.

ROOT="${1:-/home/data/t130627/coronary_Tcell/atlas}"
RAW="${ROOT}/data/raw/C0_mouse"
mkdir -p "${RAW}" "${RAW}/GSE210719" "${RAW}/GSE209525" "${RAW}/GSE97310" "${RAW}/GSE154817"

download_one() {
  local url="$1"
  local path="$2"
  if [[ -s "$path" ]]; then
    echo "SKIP_EXISTING $path $(stat -c %s "$path")"
    return 0
  fi
  echo "DOWNLOAD $url -> $path"
  curl -L --fail --retry 5 --retry-delay 3 --connect-timeout 30 -o "$path" "$url"
  [[ -s "$path" ]]
}

GEO="https://ftp.ncbi.nlm.nih.gov/geo"

for f in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz metadata.tsv.gz; do
  download_one "${GEO}/series/GSE210nnn/GSE210719/suppl/GSE210719_${f}" "${RAW}/GSE210719/GSE210719_${f}"
done

for i in 1 2 3 4 5 6; do
  for kind in barcodes features matrix; do
    case "$kind" in
      barcodes) file="GSE209525_Pool_${i}_$(case "$i" in 1) echo Male_reg;; 2) echo Female_reg;; 3) echo Male_HFD;; 4) echo Female_HFD;; 5) echo Male_HFD_VG;; 6) echo Female_HFD_VG;; esac)_barcodes.tsv.gz" ;;
      features) file="GSE209525_Pool_${i}_$(case "$i" in 1) echo Male_reg;; 2) echo Female_reg;; 3) echo Male_HFD;; 4) echo Female_HFD;; 5) echo Male_HFD_VG;; 6) echo Female_HFD_VG;; esac)_features.tsv.gz" ;;
      matrix) file="GSE209525_Pool_${i}_$(case "$i" in 1) echo Male_reg;; 2) echo Female_reg;; 3) echo Male_HFD;; 4) echo Female_HFD;; 5) echo Male_HFD_VG;; 6) echo Female_HFD_VG;; esac)_matrix.mtx.gz" ;;
    esac
    download_one "${GEO}/series/GSE209nnn/GSE209525/suppl/${file}" "${RAW}/GSE209525/${file}"
  done
done

download_one "${GEO}/series/GSE97nnn/GSE97310/suppl/GSE97310_10X_Matrices_CircRes2018.tar.gz" "${RAW}/GSE97310/GSE97310_10X_Matrices_CircRes2018.tar.gz"
download_one "${GEO}/series/GSE97nnn/GSE97310/suppl/GSE97310_README.txt" "${RAW}/GSE97310/GSE97310_README.txt"
if [[ ! -f "${RAW}/GSE97310/.extracted_v1" ]]; then
  tar -xzf "${RAW}/GSE97310/GSE97310_10X_Matrices_CircRes2018.tar.gz" -C "${RAW}/GSE97310"
  touch "${RAW}/GSE97310/.extracted_v1"
fi

download_one "${GEO}/series/GSE154nnn/GSE154817/suppl/GSE154817_RAW.tar" "${RAW}/GSE154817/GSE154817_RAW.tar"
if [[ ! -f "${RAW}/GSE154817/.extracted_v1" ]]; then
  tar -xf "${RAW}/GSE154817/GSE154817_RAW.tar" -C "${RAW}/GSE154817"
  touch "${RAW}/GSE154817/.extracted_v1"
fi

find "${RAW}" -type f ! -name '.extracted_v1' -printf '%p\t%s\t' -exec sha256sum {} \; | sed 's/  /\t/' | sort > "${RAW}/C0_mouse_raw_file_hashes.tsv"
echo "STAGING_COMPLETE $(date -Is)"
