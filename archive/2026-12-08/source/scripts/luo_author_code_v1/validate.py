from pathlib import Path
import json,hashlib
import pandas as pd,numpy as np
from PIL import Image
import pymupdf as fitz
ROOT=Path(__file__).resolve().parents[2];TAG='LUO_AUTHOR_CODE_RUN_v1';RUN=ROOT/'results'/TAG/'run01';D=RUN/'remote'
F=ROOT/'results/figures'/TAG;T=ROOT/'results/tables'/TAG
checks=[]
def check(ok,name):
 assert bool(ok),name
 checks.append(name)
cfg=json.loads((D/'config.json').read_text());pre=json.loads((D/'preflight.json').read_text());up=json.loads((D/'upstream_complete.json').read_text());done=json.loads((D/'diagnostic_complete.json').read_text())
check(json.loads((D/'preflight_exit.json').read_text())['exit_code']==0,'preflight_exit0')
check(json.loads((D/'science_exit.json').read_text())['exit_code']==0,'science_exit0')
check(pre['status']=='PREFLIGHT_PASS' and not pre['real_research_input_read'],'synthetic_preflight')
for n,h in pre['code_hashes'].items():check(hashlib.sha256((D/n).read_bytes()).hexdigest()==h,'preflight_hash_'+n)
ctx=pd.read_csv(D/'cell_context.csv',keep_default_na=False);old=pd.read_csv(D/'baseline_labels.csv');lab=pd.read_csv(D/'author_labels.csv',dtype={'author_r12':str,'author_r75':str})
check(len(ctx)==16323 and ctx.barcode.is_unique,'cell_identity_size')
for name in ['baseline_labels','author_labels','baseline_harmony30','author_harmony50','author_pca50']:
 x=pd.read_csv(D/(name+'.csv'));check(x.barcode.equals(ctx.barcode),'cell_order_'+name)
check(len(pd.read_csv(D/'HVG3000.csv'))==3000,'actual_HVG3000')
check(up['genes']==13777 and up['no_cell_filter'],'all_genes_and_cells_retained')
check(up['PCA']==50 and up['Harmony']==50 and up['graph_dims']==25,'actual_dimensions')
check(up['clusters_r12']==lab.author_r12.nunique() and up['clusters_r75']==lab.author_r75.nunique(),'cluster_counts')
check(not done['coordinate_filter_used'] and not done['manual_merge_used'],'no_geometric_filter_no_manual_merge')
for x in json.loads((D/'embedding_receipts.json').read_text()):
 a=x['actual_params'];check(a['n_epochs']=='200' and a['metric']=='cosine','umap_common_'+x['id'])
 spec=next(s for s in cfg['umap_runs'] if s['id']==x['id'])
 check(int(a['n_neighbors'])==spec['n_neighbors'] and float(a['min_dist'])==spec['min_dist'],'umap_spec_'+x['id'])
 check(x['numba_threads']==1,'umap_single_thread_'+x['id'])
for p in (D/'embeddings').glob('*.csv'):
 x=pd.read_csv(p);check(x.barcode.equals(ctx.barcode),'umap_order_'+p.stem);check(np.isfinite(x[['UMAP1','UMAP2']]).all().all(),'umap_finite_'+p.stem)
cross=pd.read_csv(D/'cluster_crosswalk.csv');support=pd.read_csv(D/'cluster_support.csv');summary=pd.read_csv(D/'marker_summary.csv');effects=pd.read_csv(D/'marker_batch_effects.csv')
for branch,field in [('author_r12','author_r12'),('author_r75','author_r75')]:
 x=cross[cross.branch==branch];check(x.intersection.sum()==16323,'crosswalk_sum_'+branch)
 tab=pd.crosstab(old.cluster,lab[field])
 for row in x.itertuples():check(tab.loc[row.original_cluster,str(row.author_cluster)]==row.intersection,'cross_'+branch+'_'+row.original_cluster+'_'+str(row.author_cluster))
 check(np.allclose(x.recall,x.intersection/x.original_size),'recall_'+branch);check(np.allclose(x.purity,x.intersection/x.author_size),'purity_'+branch)
for branch,labels in [('baseline',old.cluster),('author_r12',lab.author_r12),('author_r75',lab.author_r75)]:
 x=support[support.branch==branch];check(x.cells.sum()==16323,'support_sum_'+branch)
 for row in x.itertuples():
  mask=labels.astype(str)==str(row.cluster);check(mask.sum()==row.cells,'support_count_'+branch+'_'+str(row.cluster))
  ba=ctx.loc[mask,'sample_batch'].value_counts();check(len(ba)==row.batches and (ba>=10).sum()==row.batches_ge10,'support_batches_'+branch+'_'+str(row.cluster))
# Independently reproduce all exported panel summary medians/fractions from batch effects.
agg=effects.groupby(['branch','cluster','gene']).delta.agg(median='median',n='size',positive=lambda x:(x>0).mean()).reset_index()
join=summary.merge(agg,on=['branch','cluster','gene'],validate='one_to_one')
check(len(join)==len(summary),'all_marker_rows_have_batch_evidence')
check(np.allclose(join.median_delta,join['median'],atol=1e-10),'marker_medians')
check(np.array_equal(join.matched_batches,join.n),'marker_batch_counts')
check(np.allclose(join.positive_fraction,join.positive,atol=1e-10),'marker_positive_fraction')
expected=(join.n>=3)&(join['median']>=.5)&(join.positive>=.75)&(join.pct_detected>=.1)
check(np.array_equal(expected,join.descriptive_positive),'marker_description_filter')
expr=pd.read_csv(ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote/cell_marker_expression.csv').rename(columns={'HLA.DRA':'HLA-DRA','HLA.DRB1':'HLA-DRB1'})
check(expr.barcode.equals(ctx.barcode),'parent_expression_identity')
for branch,labels in [('baseline',old.cluster),('author_r12',lab.author_r12),('author_r75',lab.author_r75)]:
 for cluster,x in summary[summary.branch==branch].groupby('cluster'):
  m=labels.astype(str)==str(cluster)
  for row in x.itertuples():check(abs((expr.loc[m,row.gene]>0).mean()-row.pct_detected)<1e-10,'marker_detect_'+branch+'_'+str(cluster)+'_'+row.gene)
manifest=json.loads((RUN/'collection_receipt.json').read_text())['manifest']
for item in manifest:check(hashlib.sha256((D/item['name']).read_bytes()).hexdigest()==item['sha256'],'collected_hash_'+item['name'])
for p in F.glob('*.png'):
 im=Image.open(p);check(im.width>1000 and im.height>700,'image_size_'+p.stem);check(np.asarray(im.convert('RGB')).std()>10,'image_nonblank_'+p.stem)
for p in F.glob('*.pdf'):
 with fitz.open(p) as doc:check(len(doc)==1 and doc[0].rect.width>300,'PDF_readable_'+p.stem)
(RUN/'validation_receipt.json').write_text(json.dumps(dict(status='NUMERIC_AND_FILE_QA_PASS',checks=len(checks),markers_compared=len(join),remote_hashes=len(manifest),PNGs=len(list(F.glob('*.png'))),PDFs=len(list(F.glob('*.pdf'))),visual_review='separate',items=checks),ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(status='QA_PASS',checks=len(checks),marker_rows=len(join)),ensure_ascii=False))
