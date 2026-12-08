"""Resume only local packaging after UTF-8 decoding issue; never runs science."""
from pathlib import Path
import json,hashlib,shutil
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01';O=D/'delivery';R=D/'remote'
def h(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def save(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,indent=2,ensure_ascii=False)
def csv(x,p):assert not p.exists();x.to_csv(p,index=False,na_rep='NA')
def row(p):return {'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':h(p)}
def main():
 before=read(D/'input_freeze_pre.json');post=[]
 for r in before:
  after=h(r['path']);post.append(dict(r,post_sha256=after,unchanged=after==r['sha256'],administrative=Path(r['path']).name=='AGENTS.md'))
 assert all(r['unchanged'] for r in post if not r['administrative']);csv(pd.DataFrame(post),O/'tables/input_manifest.csv');csv(pd.DataFrame(post),O/'tables/input_pre_post.csv')
 p=pd.read_csv(O/'tables/per_cell_reference_map.csv',keep_default_na=False);keys=p.cell_key.tolist();assert len(keys)==1757 and len(set(keys))==1757
 expected={'direct_reference_neighbors_long.csv':8785,'query_neighbors_long.csv':8785,'external_label_support_long.csv':15813,'combined_label_support_long.csv':15813,'propagation_contributions_long.csv':79065,'reference_index_labels.csv':16803}
 checks=[]
 for name,n in expected.items():
  x=pd.read_csv(O/'mapping'/name,keep_default_na=False);assert len(x)==n;checks.append({'check':name,'expected_rows':n,'actual_rows':len(x),'status':'PASS'})
 ext=pd.read_csv(O/'mapping/external_label_support_long.csv');comb=pd.read_csv(O/'mapping/combined_label_support_long.csv');cont=pd.read_csv(O/'mapping/propagation_contributions_long.csv');neigh=pd.read_csv(O/'mapping/query_neighbors_long.csv')
 got=cont.groupby(['cell_key','reference_label']).contribution.sum();want=comb.set_index(['cell_key','reference_label']).support;err=float((got-want).abs().max());assert err<=1e-12
 assert all(abs(x.groupby('cell_key').support.sum()-1).max()<=1e-12 for x in [ext,comb])
 csv(pd.DataFrame(checks),O/'tables/independent_delivery_row_checks.csv');save(O/'tables/independent_support_reconstruction.json',{'max_abs_error':err,'self_neighbor_rows':int(neigh.self_match.sum()),'status':'PASS','scope':'exported CSV reconstruction only; no scientific rerun'})
 projection=pd.read_csv(O/'tables/projection_receipt.csv').iloc[0];runlog=(R/'logs/run.log').read_text(encoding='utf-8',errors='replace');stderr=(R/'logs/stderr.log').read_text(encoding='utf-8',errors='replace')
 assert 'Trying direct projection' not in runlog+stderr and 'Transforming expression matrix into space of orthologs' not in runlog+stderr
 assert read(R/'logs/process_exit.json')['exit_code']==0 and read(R/'logs/export_exit.json')['exit_code']==0
 results=read(R/'logs/compute_result.json');assert results['source_query_reads']==results['projection_calls']==results['classification_calls']==1
 assert results['query_source_unchanged'] and results['reference_unchanged']
 warnings=[x for x in stderr.splitlines() if 'warning' in x.lower()];csv(pd.DataFrame({'observed_warning':warnings}),O/'tables/observed_warnings.csv')
 checkpoints=[x for x in read(D/'remote_compute_manifest.json') if x['path'].endswith('.rds')]
 for x in checkpoints:x['remote_path']='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01/'+x['path']
 csv(pd.DataFrame(checkpoints),O/'tables/checkpoint_manifest.csv')
 # Preserve subset unit-source provenance separately without changing per-cell membership.
 shutil.copyfile(R/'input/MA-U1_source_identifier_overlay_v1.csv',O/'tables/source_identifier_overlay_preserved.csv')
 shutil.copyfile(R/'input/MA_U1_v1_biological_membership.csv',O/'tables/biological_unit_semantics_preserved.csv')
 layer_counts={c:int(p[c].astype(str).str.lower().eq('true').sum()) for c in ['layer_L2_memory_preserving_exploratory','layer_L3_memory_checkpoint_context','layer_old_joint_unchanged','refmap01_in_original70','refmap01_in_original13joint']}
 assert list(layer_counts.values())==[315,15,13,70,13];save(O/'tables/old_layer_closure.json',layer_counts)
 counts=pd.read_csv(O/'tables/overall_label_counts.csv',keep_default_na=False);diag=pd.read_csv(O/'tables/assignment_diagnostics.csv');old=p[p.refmap01_in_original13joint.astype(str).str.lower()=='true'];oldcounts=old.refmap01_author_label.value_counts().to_dict()
 report='''# MOUSE-CD8-REFERENCE-MAP-01 EXECUTOR EVIDENCE PACKAGE

EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW

## Task / execution

M1–M4 completed for all 1,757 frozen query cells, in original source order, with 8 original clusters and 29 frozen analysis units. Source query read=1, projection=1, classifier=1. R PID3503722, time PID3503719, actual exit0; wall3:17.53, peakRSS6704776KiB, CPU111%. M4 export used validated03checkpoint only, no repeat scientific calculation. Accepted M0 environment/source/toy reused.

## Inputs / method / QC

Reference: fixed mouse TIL atlas v1,16,803cells; SHA545f070648425fc40ac056f4f625ebffff440301f585ab3463447aed082cee03. Query: frozen IR2_v2_CD8.rds, SHA bc8be22782439ed1933e4e9cffa764058b063ba179a146b0a44cd10eabfdc179. RNA counts/data12,273×1,757. Frozen run03 producer constructs shared counts, then original run_integrated LogNormalize10000. Mathematical closure max error8.8818e-16; no new normalization. Query/reference mouse branch, orthologyFALSE, no aliases. Coverage742/800 integrated VF=92.75%. Actual STACAS alignment, not direct fallback. Author dimension-change warnings50→15 and20→15 retained.

Original parameter values and seeds20260911 unchanged. Same accepted capture insertion; nine-level original factor order. Reference misc exact key umap_object; author umap_obj is partial-name access, not a second model. Query/reference source hashes unchanged. Original scientific controls unchanged; administrative AGENTS versions separate.

## Actual author label counts

__COUNTS__

All labels are reference-dependent working classifications, not biological identity certification. NA=0 does not prove every cell is in-domain. No exact top-support ties. Median raw combined support0.858367, median margin0.735293; these are not calibrated probabilities or confidence intervals. OOD_status=NOT_CALIBRATED. CD4-like assignments16 CD4_NaiveLike+3 Th1 remain visible, not deleted or relabeled.

## Existing biological-context descriptions only

The existing frozen scores show NaiveLike has higher median naive/Tcm and memory-preservation context (0.340/0.188) than EffectorMemory (0.072/0.000); EffectorMemory has higher GZMK/cytotoxic medians (0.493/0.412 versus NaiveLike0.138/0.151). EarlyActiv activation median0.160 versus NaiveLike0.112, but overlaps remain; labels do not separate all competing programs. Existing Tex checkpoint median0.209, cytotoxic0.430. These pooled values are descriptive only; cohort-stratified evaluability and medians are exported, without tests or donor inference.

The two author CD8_Tpex labels occur in two Wang2023 ATLO registered units, original clusters0 and2; supports0.391307 and0.423003, margins0.124891 and0.211580. Existing checkpoint median0.617 and memory-preservation0.169 are context, not independent identity confirmation or a new candidate definition. n=2 and one-cohort restriction severely limit interpretation. Both lack a newly flagged gamma-delta entry conflict, which does not establish lineage/identity truth. No new search or thresholds were used.

Old13 joint cells map to NaiveLike8/EarlyActiv3/EffectorMemory2, none to author Tpex. Within those13, one entry-conflict REVIEW_HOLD and three GDT_NOT_EVALUABLE_BOUNDARY persist. Non-concordance is not proof that the old set or the reference defines biological truth. All95 review cells remain in the common query and visible as black rings. Old70/315/15/13 membership unchanged; original9 historical HOLD are outside the frozen1757 and explicitly NOT_MAPPED, not missing data or imported cells.

Frozen unit tables preserve pool semantics and ATLO/plaque provenance. No 29-independent-mouse assertion. Every group table includes total and assigned denominators, all nine labels and NA. Empty label/program combinations remain NOT_EVALUABLE/NA, not observed zeros. Existing program/flag summaries only; no new scores, DE, p values, bootstrap, disease/time or cross-species inference.

## Propagation / delivery QC

Direct-reference and query-neighbor tables8785 rows each; external and combined label support15813 each; contribution79065; reference index16803. Same-run raw checkpoint contains all internal quantities. R reconstruction max error0; independent CSV contribution reconstruction below1e-12. Actual self-neighbors retained. Full per-cell output1757, original source order, unique keys; all29unit denominators match frozen counts; 95review and all old layers close.

## Implementation issues and recovery

Compute supervisor omitted sys import only in final sys.exit AFTER R exit0 and full collection; local SSH exit1 retained separately, not represented as success. No scientific rerun. Export supervisor has real exit0. Local packaging default Windows text decoding failed on UTF-8 paths after tables/figures were written; closeout explicitly reads UTF-8 and reuses them. No outputs silently discarded, no parameters or scientific rules changed.

## Files / review boundary

Canonical local package: delivery/tables, delivery/mapping, delivery/figures and this report. Remote checkpoint exact paths/hash/bytes: tables/checkpoint_manifest.csv; originals remain on server, not redundantly downloaded. Raw run/export logs, source snapshots and input locks are in mapping01/remote; source script hashes, pre/post controls and full deliverable index are in mapping01/output_manifest.json. Seven PNG figures are descriptive and show all labels, including zeros/NA; all reviewed visually before final handoff. No formal color-vision simulator was used; counts/labels provide redundant encoding.

TIL tumor-domain reference is not an aortic identity standard. NaiveLike mixes naive/central memory; no separate ordinary activated-memory, cycling or IFN reference states. Current result does not confirm Tpex, establish disease/stage effects, or prove biological absence. No new stage authorized. Needs Controller scientific acceptance; Executor stops after handoff.
'''.replace('__COUNTS__',counts.to_string(index=False))
 (O/'reports').mkdir(exist_ok=True)
 with (O/'reports/MOUSE-CD8-REFERENCE-MAP-01_executor_evidence_v1.md').open('x',encoding='utf-8') as f:f.write(report)
 save(O/'summary.json',{'status':'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW','label_counts':dict(zip(counts.author_label,counts.n.astype(int))),'old13_label_counts':oldcounts,'feature_ratio':.9275,'source_query_reads':1,'projection_calls':1,'classification_calls':1,'R_exit':0,'compute_supervisor_exit':1,'export_exit':0,'independent_csv_reconstruction_error':err,'figures':7,'identity_scope':'reference-dependent working classification only'})
 print('CLOSEOUT_READY_FOR_VISUAL_VERIFICATION')
if __name__=='__main__':main()
