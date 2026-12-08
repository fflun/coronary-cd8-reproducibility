from pathlib import Path
import json,hashlib,re
import numpy as np,pandas as pd
from PIL import Image
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_SAMPLE_UPSTREAM_v1/run01';D=RUN/'remote'
P=ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote';T=ROOT/'results/tables/LUO_SAMPLE_UPSTREAM_v1';F=ROOT/'results/figures/LUO_SAMPLE_UPSTREAM_v1';R=ROOT/'reports/代表样本独立上游对照_20261026_v1'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
checks=[]
def ck(ok,label):
 checks.append(dict(check=label,pass_check=bool(ok)))
 if not ok:raise AssertionError(label)
for z in json.loads((RUN/'collection_receipt.json').read_text())['manifest']:ck(sha(D/z['name'])==z['sha256'],'collected_hash '+z['name'])
ck(json.loads((D/'compute_exit.json').read_text())['exit']==0,'formal_compute_exit0')
ck(json.loads((D/'preflight02_exit.json').read_text())['exit']==0,'synthetic_preflight_exit0')
for z in json.loads((RUN/'local_input_manifest.json').read_text()):ck(sha(ROOT/z['path'])==z['sha256'],'old_local_input_unchanged '+z['path'])
sel=pd.read_csv(D/'selected_samples.csv');ctxold=pd.read_csv(P/'cell_comparison.csv').set_index('barcode')
base={arm:pd.read_csv(P/n).set_index('barcode') for arm,n in [('GLOBAL_PCA','new_pca_coordinates.csv'),('GLOBAL_HARMONY','new_harmony_coordinates.csv')]}
global_hvg=set(pd.read_csv(P/'new_HVGs.csv').iloc[:,0]);met=pd.read_csv(D/'highdim_and_UMAP_metrics.csv');allkeys=[]
for _,s in sel.iterrows():
 sid=s.sample_id_run;w=D/'samples'/sid;ctx=pd.read_csv(w/'context.csv');labs=pd.read_csv(w/'labels.csv',dtype=str);exp=pd.read_csv(w/'marker_expression.csv');rec=json.loads((w/'receipt.json').read_text())
 ck(len(ctx)==s.n and ctx.barcode.is_unique,sid+' cells unique')
 ck(ctx.barcode.equals(labs.barcode) and ctx.barcode.equals(exp.barcode),sid+' label_expression_alignment')
 ck(ctxold.loc[ctx.barcode,'sample_batch'].eq(s.sample_batch).all(),sid+' parent_exact_membership')
 ck(ctxold.loc[ctx.barcode,'new_cluster'].tolist()==ctx.new_cluster.tolist(),sid+' old_labels_unchanged')
 ck(rec['RNA_data_max_difference']==0,sid+' RNA_normalization_exact')
 allkeys+=ctx.barcode.tolist()
 hv=pd.read_csv(w/'HVG2000.csv');ck(len(hv)==2000 and hv.gene.is_unique,sid+' local_HVG2000')
 ck(sum(hv.gene.isin(global_hvg))==rec['HVG_overlap'],sid+' HVG_overlap_independent_check')
 for arm in ['LOCAL','GLOBAL_PCA','GLOBAL_HARMONY']:
  x=pd.read_csv(w/(arm+'_coordinates.csv'));u=pd.read_csv(w/(arm+'_UMAP.csv'))
  ck(x.barcode.equals(ctx.barcode) and u.barcode.equals(ctx.barcode),sid+' '+arm+' coordinate_keys')
  ck(x.shape==(len(ctx),31) and u.shape==(len(ctx),3) and np.isfinite(x.iloc[:,1:].to_numpy()).all() and np.isfinite(u.iloc[:,1:].to_numpy()).all(),sid+' '+arm+' dimensions_finite')
  ck(int(met.loc[met.sample_id_run.eq(sid)&met.arm.eq(arm),'n_new_clusters'].iloc[0])==labs[arm].nunique(),sid+' '+arm+' cluster_count')
  if arm!='LOCAL':ck(np.allclose(x.iloc[:,1:].to_numpy(),base[arm].loc[ctx.barcode].iloc[:,:30].to_numpy(),rtol=0,atol=1e-10),sid+' '+arm+' original_export_identity')
ck(len(allkeys)==5595 and len(set(allkeys))==5595,'total_5595_nonoverlapping_cells')
ck(len(met)==24,'24_UMAP_metric_rows')
p=R/'00_对照结果.html';links=re.findall(r'(?:href|src)="([^"]+)"',p.read_text(encoding='utf-8'))
for link in links:ck((p.parent/link).is_file(),'html_link '+link)
for p in F.glob('*.png'):
 with Image.open(p) as im:ck(im.width>=1000 and im.height>=800,'png_dimensions '+p.name);im.verify()
pdfs=[]
try:
 import fitz
 for p in F.glob('*.pdf'):
  with fitz.open(p) as doc:ck(len(doc)==1,'pdf_one_page '+p.name);pdfs.append(dict(name=p.name,pages=len(doc)))
except ImportError:
 for p in F.glob('*.pdf'):ck(p.read_bytes().startswith(b'%PDF-'),'pdf_signature '+p.name);pdfs.append(dict(name=p.name,check='signature_only'))
pd.DataFrame(checks).to_csv(RUN/'delivery_checks.csv',index=False)
manifest=[]
for folder in [T,F,R,Path(__file__).parent]:
 for p in folder.iterdir():
  if p.is_file():manifest.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
(RUN/'delivery_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
qa=dict(status='PASS',checks=len(checks),failed=0,figures_png=5,figures_pdf=5,pdf_checks=pdfs,html_links=len(links),visual_review='all five PNGs inspected; marker legend corrected and rechecked',browser_QA=False,old_scientific_inputs_preserved=True,formal_annotation_changed=False,third_step_started=False)
(RUN/'delivery_QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(qa,ensure_ascii=False,indent=2))
