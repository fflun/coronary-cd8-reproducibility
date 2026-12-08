#!/bin/bash
set -euo pipefail
cd /home/data/t130627/coronary_Tcell/atlas
mkdir -p logs

echo "03b reviewed broad labels $(date)"
Rscript --vanilla scripts/03b_finalize_major_labels.R > logs/03b_finalize_major_labels.log 2>&1

echo "04 reviewed sample composition $(date)"
Rscript --vanilla scripts/04_sample_major_proportions.R > logs/04_sample_major_proportions.log 2>&1

echo "02 unified T layer with clean GSE184073 $(date)"
Rscript --vanilla scripts/02_tcell_recluster_annotate.R > logs/02_tcell_recluster_annotate.log 2>&1

echo "05 map GSE218166 broad labels and T subtypes $(date)"
Rscript --vanilla scripts/05_map_gse218166.R > logs/05_map_gse218166.log 2>&1

echo "REVIEWED_PIPELINE_ALL_DONE $(date)"
