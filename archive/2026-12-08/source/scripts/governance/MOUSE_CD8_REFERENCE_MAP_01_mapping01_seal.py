"""Deterministic final indexes and group support descriptions; no RDS/network."""
from pathlib import Path
import json,hashlib
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01';O=D/'delivery'
def row(p):return {'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
def save(p,x):
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,indent=2,ensure_ascii=False)
def main():
 p=pd.read_csv(O/'tables/per_cell_reference_map.csv',keep_default_na=False)
 groups={'original_cluster':p.original_cluster.astype(str),'cohort':p.original_cohort,'unit':p.original_cohort.astype(str)+'::'+p.original_registered_unit.astype(str),'gamma_delta_review':p.layer_lineage_review,'old13joint':p.refmap01_in_original13joint.astype(str)}
 rows=[]
 for kind,g in groups.items():
  for name in sorted(g.unique()):
   z=p[g==name];a=pd.to_numeric(z.refmap01_author_confidence,errors='coerce');support=pd.to_numeric(z.refmap01_raw_support);margin=pd.to_numeric(z.refmap01_margin)
   rows.append({'grouping':kind,'group':name,'total_n':len(z),'assigned_n':a.notna().sum(),'NA_n':a.isna().sum(),'exact_tie_n':z.refmap01_tie.astype(str).str.lower().eq('true').sum(),'median_author_confidence':a.median(),'median_raw_support':support.median(),'median_margin':margin.median(),'min_margin':margin.min(),'median_direct_distance':pd.to_numeric(z.refmap01_direct_distance_median).median(),'OOD_status':'NOT_CALIBRATED'})
 pd.DataFrame(rows).to_csv(O/'tables/support_by_frozen_groups.csv',index=False,na_rep='NA')
 figs=sorted((O/'figures').glob('*.png'));save(O/'visual_QA.json',{'inspected_files':[row(p) for p in figs],'count':7,'method':'actual image viewing; all labels/NA, unit labels, denominator notes and visible marks checked','status':'PASS_WITH_MINOR_STYLE_LIMITATION','limitation':'darkest heatmap cells use black value text with reduced contrast; values also in exact CSV. No color-vision simulation. No content clipping observed.'})
 required=['tables/input_manifest.csv','tables/environment_receipt.csv','tables/toy_gate_checks.csv','tables/reference_contract.csv','tables/species_orthology_branch_audit.csv','tables/query_input_gate.csv','tables/query_reference_feature_overlap.csv','tables/projection_receipt.csv','tables/per_cell_reference_map.csv','tables/reference_label_counts_by_original_cluster.csv','tables/reference_label_counts_by_cohort.csv','tables/reference_label_counts_by_unit.csv','tables/reference_label_counts_by_gamma_delta_review.csv','tables/qc_checks.csv','reports/MOUSE-CD8-REFERENCE-MAP-01_executor_evidence_v1.md','mapping/direct_reference_neighbors_long.csv','mapping/query_neighbors_long.csv','mapping/external_label_support_long.csv','mapping/combined_label_support_long.csv','mapping/propagation_contributions_long.csv','mapping/reference_index_labels.csv','mapping/support_semantics.json']
 assert all((O/x).is_file() for x in required)
 save(O/'required_artifact_checks.json',{'files':[row(O/x) for x in required],'status':'PASS','checkpoints':'remote exact paths and hashes in tables/checkpoint_manifest.csv','logs':'mapping01/remote/logs/run.log + stderr + process/export receipts'})
 files=[row(p) for p in sorted(D.rglob('*')) if p.is_file()]
 scripts=[row(p) for p in sorted((ROOT/'scripts/governance').glob('MOUSE_CD8_REFERENCE_MAP_01_mapping01_*')) if p.is_file()]
 manifest=O/'tables/output_manifest.csv';pd.DataFrame(files+scripts).to_csv(manifest,index=False)
 with (O/'tables/output_manifest.sha256').open('x',encoding='utf-8') as f:f.write(hashlib.sha256(manifest.read_bytes()).hexdigest()+'  output_manifest.csv\n')
 save(D/'output_manifest.json',{'task':'MOUSE-CD8-REFERENCE-MAP-01 M1-M4','status':'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW','files':files+[row(manifest),row(O/'tables/output_manifest.sha256')],'scripts':scripts,'self_excluded':True,'remote_checkpoints':json.loads((D/'remote_compute_manifest.json').read_text(encoding='utf-8')),'science_calls':{'source_query_read':1,'projection':1,'classification':1},'technical_issues':['compute supervisor sys import missing AFTER successful calculation and complete collection; no scientific rerun','local UTF8 decoding corrected in closeout-only helper'],'scientific_rules_changed':False})
 print(json.dumps({'manifest':row(D/'output_manifest.json'),'files':len(files)+2,'scripts':len(scripts)}),flush=True)
if __name__=='__main__':main()
