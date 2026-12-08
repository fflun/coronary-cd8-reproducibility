#!/bin/bash
set -e
cd /home/data/t130627/coronary_Tcell/atlas
LOG=logs
mkdir -p "$LOG"
echo "waiting for atlas_major_annotated.rds"
while [ ! -f objects/atlas_major_annotated.rds ]; do
  sleep 60
done
# wait until 01 is no longer writing
sleep 30
echo "03 diagnostics $(date)"
Rscript --vanilla scripts/03_major_diagnostics.R > "$LOG/03_major_diagnostics.log" 2>&1
echo "04 proportions $(date)"
Rscript --vanilla scripts/04_sample_major_proportions.R > "$LOG/04_sample_major_proportions.log" 2>&1
echo "02 T layer + 184073 $(date)"
Rscript --vanilla scripts/02_tcell_recluster_annotate.R > "$LOG/02_tcell_recluster_annotate.log" 2>&1
echo "05 map 218166 $(date)"
Rscript --vanilla scripts/05_map_gse218166.R > "$LOG/05_map_gse218166.log" 2>&1
echo "AFTER_MAJOR_ALL_DONE $(date)"
echo "Labels remain provisional_auto; not final atlas."
