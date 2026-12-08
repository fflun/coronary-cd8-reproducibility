"""Acceptance checks on collected outputs and preservation, independent of rendering."""
from pathlib import Path
import json,hashlib,re
import numpy as np
import pandas as pd
from urllib.parse import unquote,urlsplit
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01';D=RUN/'remote'
P=ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote';R=ROOT/'reports/上游PC与SCT_RPCA对照_20261023_v1';T=ROOT/'results/tables/LUO_UPSTREAM_SENSITIVITY_v1'
checks=[]
def check(name,ok):
 checks.append(dict(check=name,pass_=bool(ok)))
 if not ok:raise AssertionError(name)
for n,status in [('preflight.json','PREFLIGHT_PASS'),('upstream_complete.json','UPSTREAM_COMPLETE'),('SCT_model_audit.json','SCT_OUTPUT_CHECK_PASS'),('diagnostic_complete.json','DIAGNOSTIC_COMPLETE')]:check(n,json.loads((D/n).read_text())['status']==status)
for n in ['compute','sct_audit','analysis','feature_audit']:check(n+'_exit',json.loads((D/f'{n}_exit.json').read_text())['exit_code']==0)
for x in json.loads((RUN/'collection_receipt.json').read_text())['manifest']:
 check('export_hash:'+x['name'],hashlib.sha256((D/x['name']).read_bytes()).hexdigest()==x['sha256'])
for x in json.loads((D/'parent_manifest.json').read_text()):check('parent_unchanged:'+x['name'],hashlib.sha256((P/x['name']).read_bytes()).hexdigest()==x['sha256'])
ctx=pd.read_csv(D/'cell_context.csv',keep_default_na=False);parent=pd.read_csv(P/'cell_comparison.csv',keep_default_na=False)
check('fixed_metadata_all_fields',ctx.equals(parent));check('fixed_cells_sources_batches',len(ctx)==16323 and ctx.barcode.is_unique and ctx.dataset.nunique()==5 and ctx.sample_batch.nunique()==49)
g=pd.read_csv(D/'global_metrics.csv').set_index('branch');ids=g.index.tolist();check('nine_predeclared_branches',len(ids)==9)
for k in ids:
 x=pd.read_csv(D/'spaces'/f'{k}.csv');z=pd.read_csv(D/'embeddings'/f'{k}.csv');lab=pd.read_csv(D/'labels'/f'{k}.csv')
 check(k+':identity',x.barcode.equals(ctx.barcode) and z.barcode.equals(ctx.barcode) and lab.barcode.equals(ctx.barcode))
 check(k+':finite_and_dimension',np.isfinite(x.iloc[:,1:].to_numpy()).all() and np.isfinite(z.iloc[:,1:].to_numpy()).all() and x.shape[1]-1==g.loc[k,'dimensions'])
 check(k+':cluster_count',lab.cluster.nunique()==g.loc[k,'new_clusters'])
 actual=pd.crosstab(ctx.new_cluster,lab.cluster).stack();actual=actual[actual>0].sort_index()
 cw=pd.read_csv(D/'cluster_crosswalk.csv');expected=cw[cw.branch==k].set_index(['original_cluster','branch_cluster']).cells.sort_index()
 check(k+':raw_crosswalk_reconstruction',actual.index.tolist()==expected.index.tolist() and np.array_equal(actual.to_numpy(),expected.to_numpy()))
base=pd.read_csv(D/'spaces/H_sample30_original.csv').iloc[:,1:].to_numpy();old=pd.read_csv(P/'new_harmony_coordinates.csv').iloc[:,1:].to_numpy()
check('baseline_Harmony_coordinates_preserved',np.allclose(base,old,atol=1e-10,rtol=1e-10))
expr=pd.read_csv(D/'cell_marker_expression.csv').set_index('barcode');oe=pd.read_csv(P/'cell_marker_expression.csv').set_index('barcode')
shared=expr.columns.intersection(oe.columns)
check('original_RNA_marker_expression_preserved',len(shared)>=30 and np.allclose(expr.loc[oe.index,shared],oe[shared],rtol=1e-6,atol=1e-6))
wg=pd.read_csv(D/'within_group_metrics.csv');check('all_groups_all_branches',len(wg)==9*(49+5))
for k in ids:
 d=wg[(wg.branch==k)&(wg.group_field=='sample_batch')]
 check(k+':sample_partition',d.cells.sum()==16323 and len(d)==49)
check('tiny_samples_not_silhouette_zero',wg.loc[wg.cells<50,'silhouette_original_labels'].isna().all())
effects=pd.read_csv(D/'marker_sample_effects.csv');allfx=pd.read_csv(D/'all_gene_cluster_sample_effects.csv.gz')
criterion=(allfx.matched_batches>=3)&(allfx.median_log2CPM_difference>=.5)&(allfx.positive_fraction>=.75)&(allfx.pct_target>=.1)
check('all_gene_marker_rule_matches_record',np.array_equal(criterion,allfx.positive_consistent))
for k in ids:
 sub=effects[(effects.branch==k)&effects.gene.isin(['TCF7','NKG7','IL7R'])]
 ref=allfx[allfx.branch==k].set_index(['cluster','gene'])
 for (cl,gene),t in sub.groupby(['cluster','gene']):
  row=ref.loc[(cl,gene)]
  check(f'{k}:{cl}:{gene}:batch_effect_summary',len(t)==row.matched_batches and np.isclose(t.delta.median(),row.median_log2CPM_difference) and np.isclose((t.delta>0).mean(),row.positive_fraction))
for x in json.loads((R/'figure_manifest.json').read_text(encoding='utf-8')):check('figure_hash:'+x['name']+Path(x['path']).suffix,hashlib.sha256(Path(x['path']).read_bytes()).hexdigest()==x['sha256'])
page=R/'00_对照结果入口.html'
if page.exists():
 for url in re.findall(r'(?:href|src)="([^"]+)"',page.read_text(encoding='utf-8')):
  if urlsplit(url).scheme or url.startswith('#'):continue
  if (page.parent/unquote(url.split('#')[0])).resolve()==(RUN/'validation_receipt.json').resolve():continue
  check('html_link:'+url,(page.parent/unquote(url.split('#')[0])).exists())
receipt=dict(status='VALIDATION_PASS',checks=len(checks),fixed_cells=16323,old_results_unchanged=True,checks_detail=checks,scope='Identity, hashes, numerical outputs, marker summaries and artifact links. No claim of biological certification.')
(RUN/'validation_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in receipt.items() if k!='checks_detail'},ensure_ascii=False))
