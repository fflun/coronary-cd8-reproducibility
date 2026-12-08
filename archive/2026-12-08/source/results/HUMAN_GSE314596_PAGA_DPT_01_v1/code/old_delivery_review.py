"""Independent table arithmetic and delivery integrity, no graph/model rerun."""
from pathlib import Path
import json,hashlib,itertools
import numpy as np,pandas as pd
from pypdf import PdfReader
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_PAGA_DPT_01_v1';A=RUN/'remote/analysis';OUT=RUN/'delivery_review';OUT.mkdir(exist_ok=False)
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
checks=[]
def ck(name,ok,detail=''):checks.append(dict(check=name,passed=bool(ok),detail=str(detail)))
protected=json.loads((RUN/'protected_inputs.json').read_text())
for x in protected:ck('protected:'+x['path'],sha(ROOT/x['path'])==x['sha256'])
for x in json.loads((RUN/'input_manifest.json').read_text()):ck('staged:'+x['path'],sha(RUN/'inputs'/x['path'])==x['sha256'])
mf=pd.read_csv(A/'output_manifest.csv');copyrows=[]
for x in mf.itertuples():
 p=A/x.path
 if p.exists():
  good=sha(p)==x.sha256 and p.stat().st_size==x.bytes;ck('output:'+x.path,good);copyrows.append(dict(path=x.path,status='LOCAL_BYTES_SHA_MATCH'))
 else:ck('server_only:'+x.path,x.path.endswith('.h5ad'));copyrows.append(dict(path=x.path,status='SERVER_ONLY_VERIFIED_BY_ssh49' if x.path.endswith('.h5ad') else 'MISSING'))
meta=pd.read_csv(RUN/'inputs/cells.csv',dtype={'cluster':str}).set_index('cell_key');roots=pd.read_csv(A/'roots.csv').set_index('root');dpts={};summaries=[];trend=[]
for k,r in itertools.product([15,30],[1,2,3]):
 d=A/f'k{k}/root{r}';pt=pd.read_csv(d/'all2698_dpt.csv',index_col='cell_key',dtype={'cluster':str});dpts[f'k{k}_r{r}']=pt.DPT
 ck(f'{k}/{r}:keys_order',list(pt.index)==list(meta.index));ck(f'{k}/{r}:labels',pt.cluster.equals(meta.cluster));ck(f'{k}/{r}:membership',pt[['is_A','is_B']].equals(meta[['is_A','is_B']]))
 ck(f'{k}/{r}:root_zero',pt.loc[roots.loc[r,'cell_key'],'DPT']==0);ck(f'{k}/{r}:NA_exact_C6',pt.DPT.isna().equals(meta.is_C6))
 rec=json.loads((d/'numeric_receipt.json').read_text());ck(f'{k}/{r}:no_loess_failure',rec['loess_not_evaluable']==0)
 paths=pd.read_csv(A/f'k{k}/paths.csv').set_index('path_id');win=pd.read_csv(d/'windows.csv');nmatch=True;abmatch=True
 for w in win.itertuples():
  inpath=meta.cluster.isin(str(paths.loc[w.path,'node_ids']).split(','));sel=inpath&pt.DPT.ge(w.start)&(pt.DPT.le(w.end) if w.end==1 else pt.DPT.lt(w.end));nmatch&=sel.sum()==w.n;abmatch&=meta.loc[sel,'is_A'].sum()==w.A and meta.loc[sel,'is_B'].sum()==w.B
 ck(f'{k}/{r}:window_denominator',nmatch);ck(f'{k}/{r}:window_AB_numerators',abmatch)
 summaries.append(dict(k=k,root=r,n=pt.DPT.count(),q50=pt.DPT.quantile(.5),q95=pt.DPT.quantile(.95),q99=pt.DPT.quantile(.99),A_median=pt.loc[meta.is_A,'DPT'].median(),B_median=pt.loc[meta.is_B,'DPT'].median(),nonAB_median=pt.loc[~meta.is_AB,'DPT'].median()))
 tr=pd.read_csv(d/'loess_values.csv.gz');tr=tr[(tr.scale=='raw')&tr.variable.str.startswith('program:')]
 for (path,var),x in tr.groupby(['path','variable'],sort=False):trend.append(dict(k=k,root=r,path=path,variable=var,raw_first=x.value.iloc[0],raw_last=x.value.iloc[-1],raw_min=x.value.min(),raw_max=x.value.max(),end_minus_start=x.value.iloc[-1]-x.value.iloc[0],interpretation='curve_endpoint_description_not_monotonicity_or_test'))
 layout=RUN/f'layout_v2/k{k}_root{r}';lr=json.loads((layout/'layout_receipt.json').read_text());ck(f'{k}/{r}:old_pdf_preserved',sha(d/'all_paths_trends_and_native_heatmaps.pdf')==lr['old_sha256']);ck(f'{k}/{r}:new_pdf',sha(layout/'all_paths_trends_and_native_heatmaps_layout_v2.pdf')==lr['new_sha256']);ck(f'{k}/{r}:page_count',len(PdfReader(layout/'all_paths_trends_and_native_heatmaps_layout_v2.pdf').pages)==170)
 for n,h in lr['native_csv_hashes'].items():ck(f'{k}/{r}:native_values_unchanged:'+n,sha(d/n)==h)
corr=pd.read_csv(A/'six_combination_concordance.csv')
for c in corr.itertuples():
 x=pd.concat([dpts[c.run1],dpts[c.run2]],axis=1).dropna();ranked=x.rank(method='average');rho=np.corrcoef(ranked.iloc[:,0],ranked.iloc[:,1])[0,1];ck('concordance:'+c.run1+'/'+c.run2,np.isclose(rho,c.spearman,rtol=1e-10))
pd.DataFrame(checks).to_csv(OUT/'independent_checks.csv',index=False);pd.DataFrame(copyrows).to_csv(OUT/'local_delivery_coverage.csv',index=False);pd.DataFrame(summaries).to_csv(OUT/'DPT_distribution_summary.csv',index=False);pd.DataFrame(trend).to_csv(OUT/'raw_program_curve_endpoint_summary.csv',index=False)
assert all(x['passed'] for x in checks)
(OUT/'receipt.json').write_text(json.dumps(dict(status='INDEPENDENT_TABLE_AND_HASH_PASS',checks_pass=len(checks),checks_fail=0,graph_or_model_rerun=False,independent_patients_not_inferred_from_cells=True),indent=2))
print(json.dumps(dict(pass_count=len(checks),fail_count=0)))
