from pathlib import Path
import pandas as pd,json,shutil,hashlib
from g314596_control import ROOT,RUN,sha,put
REC=RUN/'recovery01';out=REC/'background_review';out.mkdir(exist_ok=False)
sources=[
'results/tables/atlas_CD8_only_reviewed_partition_v1.csv',
'results/tables/atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv',
'results/tables/atlas_CD8_only_reviewed_partition_v1_manifest.csv',
'results/tables/atlas_T_reviewed_v1_cluster_decisions.csv',
'results/tables/atlas_CD8_only_provisional_v1_cluster_x_marker.csv',
'results/tables/provenance_review01_issue02_layer_inventory.csv',
'results/tables/provenance_review01_issue02_counts_source_closure.csv',
'scripts/atlas/01_integrate_annotate_major.R',
'scripts/atlas/02_tcell_recluster_annotate.R',
'scripts/atlas/02c_finalize_tcell_labels.R',
'scripts/audit/provenance_review01_issue02_normalization.R',
'scripts/GSE314596/06_final_annotation.R']
manifest=[]
for rel in sources:
 p=ROOT/rel;shutil.copy2(p,out/p.name);manifest.append(dict(source=str(p),copy=p.name,sha256=sha(p)))
part=pd.read_csv(out/'atlas_CD8_only_reviewed_partition_v1.csv');part=part[part.dataset=='GSE314596']
meta=pd.read_csv(RUN/'inputs/entry_metadata.csv',low_memory=False);meta=meta[meta.dataset=='GSE314596']
assert set(part.barcode)==set(meta.barcode) and part.barcode.is_unique
meta=meta.merge(part[['barcode','cd8_partition_reviewed_v1','cd8_broad_annotation_reviewed_v1']],on='barcode',validate='one_to_one')
assert (meta.cd8_only_cluster==meta.cd8_partition_reviewed_v1).all()
mask=meta.cd8_broad_annotation_reviewed_v1=='naive_Tcm_like';old=meta.reviewed_v1_subtype=='Naive_Tcm_mixed'
assert mask.sum()==1435 and old.sum()==739 and (mask&old).sum()==722
coverage=meta.assign(frozen_naive_Tcm_like=mask,legacy_Naive_Tcm_mixed=old).groupby('sampleID').agg(n_entry=('barcode','size'),n_frozen_naive_Tcm_like=('frozen_naive_Tcm_like','sum'),n_legacy_Naive_Tcm_mixed=('legacy_Naive_Tcm_mixed','sum')).reset_index()
coverage.to_csv(out/'background_patient_coverage.csv',index=False)
pd.crosstab(meta.reviewed_v1_subtype,meta.cd8_partition_reviewed_v1).to_csv(out/'legacy_vs_frozen_partition.csv')
meta[['barcode','sampleID','cell.type','reviewed_v1_subtype','cd8_partition_reviewed_v1','cd8_broad_annotation_reviewed_v1']].assign(proposed_background_only_not_approved=mask).to_csv(out/'background_cell_annotation.csv',index=False)
mark=pd.read_csv(out/'atlas_CD8_only_provisional_v1_cluster_x_marker.csv');mark=mark[(mark.cluster==6)&mark.marker.isin(['CD3D','CD3E','CD8A','CD8B','TCF7','LEF1','CCR7','SELL','IL7R','LTB','MAL','GZMB','FGFBP2'])]
mark['scope']='Entire frozen atlas cluster6 n1501, including 1435 GSE314596 cells; not reestimated cohort-only';mark.to_csv(out/'existing_cluster6_marker_evidence.csv',index=False)
oldcells=pd.read_csv(ROOT/'results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_cell_rule_sidecar_v1.csv')
bg=oldcells[oldcells.in_primary_background.astype(str).str.lower()=='true']
spec=json.loads((RUN/'inputs/rule_spec.json').read_text())
assert (oldcells.in_primary_background==(oldcells.annotation_fine==spec['primary_state'])).all()
evidence=dict(old_background=spec['primary_state'],old_definition='exact equality to author annotation_fine; NOT an IL7R expression cutoff and NOT A/B itself',old_entry=len(oldcells),old_background_n=len(bg),old_background_AB=int(bg.layer.isin(['A','B']).sum()),old_background_other=int(bg.layer.isin(['C','U']).sum()),new_entry=len(meta),new_author_celltype_counts=meta['cell.type'].value_counts().to_dict(),new_reviewed_background='naive_Tcm_like; frozen cd8_partition_reviewed_v1=6',new_background_n=int(mask.sum()),new_background_samples=int(meta.loc[mask,'sampleID'].nunique()),legacy_Naive_Tcm_mixed_n=int(old.sum()),legacy_overlap_n=int((mask&old).sum()),existing_cross_cohort_exact_equivalence_map_found=False,minimal_adaptation='Use existing frozen GSE314596 atlas cluster6 naive_Tcm_like as cohort-specific background; transfer original rules across all13330 first, then compare A+B vs C+U inside cluster6; U sensitivity remains inside cluster6. Requires explicit comparison-background adaptation decision; no DE now.',AB_thresholds_changed=False,new_scientific_gate_added=False,model_started=False)
put(out/'background_review_receipt.json',evidence);put(out/'source_manifest.json',manifest);print(json.dumps(evidence,ensure_ascii=False,indent=2))
