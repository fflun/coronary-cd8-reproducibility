"""Independent per-library input and QC; official Scrublet implementation unchanged."""
import os
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')
import concurrent.futures,csv,gzip,hashlib,json,sys,time,traceback
from pathlib import Path
import numpy as np,pandas as pd,scipy.io,scipy.sparse as sp,scrublet as scr
from threadpoolctl import threadpool_limits
ROOT=Path(sys.argv[1]);OUT=Path.cwd();INPUT=ROOT/'input/GSE253903'
MARKERS=['CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2','CD8A','CD8B','CD4','KLRD1','FCER1G','TYROBP','GNLY','NKG7','LST1','LYZ','S100A8','S100A9','CSF1R','MS4A1','CD79A','CD79B','CD74','COL1A1','COL1A2','DCN','LUM','VWF','PECAM1','EMCN','KDR','TRDC','TRGC1','TRGC2']
def madflag(a):
 z=np.log1p(a);med=np.median(z);mad=np.median(abs(z-med))*1.4826
 return (abs(z-med)>3*mad) if mad>0 else np.zeros(len(a),bool)
def one(args):
 i,row=args;gsm=row['gsm'];out=OUT/gsm;out.mkdir();begin=time.time()
 try:
  with threadpool_limits(limits=1):
   files=row['files'].split(';');mp=INPUT/next(x for x in files if x.endswith('matrix.mtx.gz'));fp=INPUT/next(x for x in files if '_features.' in x);bp=INPUT/next(x for x in files if '_barcodes.' in x)
   features=pd.read_csv(fp,sep='\t',header=None,dtype=str,keep_default_na=False);barcodes=pd.read_csv(bp,sep='\t',header=None,dtype=str,keep_default_na=False)[0].tolist()
   with gzip.open(mp,'rb') as f:matrix=scipy.io.mmread(f).tocsc()
   assert matrix.shape==(len(features),len(barcodes));assert len(set(barcodes))==len(barcodes);assert features[0].is_unique
   assert np.isfinite(matrix.data).all() and (matrix.data>=0).all() and (matrix.data==np.floor(matrix.data)).all()
   assert not np.any(matrix.data==0),'Stored explicit zeros: inspect before continuing'
   symbols=features[1].tolist();mapping=pd.DataFrame(dict(row_index_1based=np.arange(len(features))+1,feature_id=features[0],submitted_symbol=features[1],analysis_feature_id=features[0],feature_type=features[2] if features.shape[1]>2 else 'NOT_PROVIDED',symbol_duplicated=features[1].duplicated(keep=False),canonical_rule='EXACT_SUBMITTED_SYMBOL_NO_SUFFIX_STRIPPING'))
   mapping.to_csv(out/'feature_mapping.csv',index=False)
   ncount=np.asarray(matrix.sum(axis=0)).ravel();nfeature=np.diff(matrix.indptr);mt=np.array([s.upper().startswith('MT-') for s in symbols]);mtfrac=np.asarray(matrix[mt,:].sum(axis=0)).ravel()/np.maximum(ncount,1)*100
   reasons=[]
   for n,g,m in zip(ncount,nfeature,mtfrac):reasons.append(';'.join(k for k,c in [('zero_count',n<=0),('genes_lt200',g<200),('genes_gt6000',g>6000),('UMI_gt40000',n>40000),('MT_gt30pct',m>30)] if c) or 'PASS')
   keep=np.array(reasons)=='PASS';keys=[gsm+'__'+b for b in barcodes]
   tab=pd.DataFrame(dict(cell_key=keys,gsm=gsm,barcode_original=barcodes,nCount=ncount,nFeature=nfeature,percent_mt=mtfrac,mitochondrial_features=int(mt.sum()),basic_qc_pass=keep,qc_reason=reasons,mt_gt20_flag=mtfrac>20,log_depth_3mad_flag=madflag(ncount),log_feature_3mad_flag=madflag(nfeature)))
   tab['scrublet_score']=np.nan;tab['scrublet_predicted_doublet']=pd.Series([pd.NA]*len(tab),dtype='boolean');tab['scrublet_status']='NOT_EVALUATED_QC_FAIL'
   for g in MARKERS:
    ix=[j for j,s in enumerate(symbols) if s==g]
    if len(ix)==1:tab['count_'+g]=np.asarray(matrix[ix[0],:].toarray()).ravel()
    else:tab['count_'+g]=np.nan
   pd.DataFrame([dict(marker=g,n_exact_rows=symbols.count(g),status='EXACT_UNIQUE' if symbols.count(g)==1 else 'ABSENT' if symbols.count(g)==0 else 'AMBIGUOUS') for g in MARKERS]).to_csv(out/'marker_availability.csv',index=False)
   score_status='PASS';threshold=None;detected=None;warning=None
   try:
    model=scr.Scrublet(matrix[:,keep].T,expected_doublet_rate=.06,sim_doublet_ratio=2,random_state=20260919+i)
    scores,pred=model.scrub_doublets(min_counts=2,min_cells=3,min_gene_variability_pctl=85,n_prin_comps=30,verbose=False)
    assert np.isfinite(scores).all()
    tab.loc[keep,'scrublet_score']=scores
    if pred is None or not hasattr(model,'threshold_'):raise RuntimeError('No automatic threshold')
    threshold=float(model.threshold_);detected=float(np.mean(pred));tab.loc[keep,'scrublet_predicted_doublet']=pred;tab.loc[keep,'scrublet_status']='EVALUATED_AUTOMATIC_PRIOR_0.06'
    bins=np.linspace(0,1,101);obs,_=np.histogram(scores,bins);sim,_=np.histogram(model.doublet_scores_sim_,bins)
    pd.DataFrame(dict(bin_left=bins[:-1],bin_right=bins[1:],observed=obs,simulated=sim)).to_csv(out/'scrublet_histogram.csv',index=False)
    pd.DataFrame(dict(simulated_doublet_score=model.doublet_scores_sim_)).to_csv(out/'scrublet_simulated_scores.csv',index=False)
   except Exception as e:
    score_status='NOT_EVALUATED_ERROR';warning=str(e);tab.loc[keep,'scrublet_status']=score_status;(out/'scrublet_error.txt').write_text(traceback.format_exc())
   tab.to_csv(out/'barcode_qc.csv',index=False,na_rep='NA')
   # Sparse task checkpoint for new-cohort-only coarse annotation, original counts unmodified.
   with gzip.open(out/'qc_counts.mtx.gz','wb') as f:scipy.io.mmwrite(f,matrix[:,keep],field='integer')
   pd.Series(np.array(keys)[keep]).to_csv(out/'qc_cell_keys.txt',index=False,header=False)
   receipt=dict(gsm=gsm,status='INPUT_PASS',input_features=matrix.shape[0],input_barcodes=matrix.shape[1],nonzero=int(matrix.nnz),nonnegative_integer=True,barcode_unique=True,feature_id_unique=True,mitochondrial_features=int(mt.sum()),n_qc_keep=int(keep.sum()),n_qc_fail=int((~keep).sum()),median_genes=float(np.median(nfeature)),median_UMI=float(np.median(ncount)),median_mt=float(np.median(mtfrac)),scrublet_status=score_status,scrublet_threshold=threshold,predicted_doublet_fraction=detected,warning=warning,seed=20260919+i,seconds=time.time()-begin)
   (out/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True);return receipt
 except Exception as e:
  (out/'input_error.txt').write_text(traceback.format_exc());r=dict(gsm=gsm,status='INPUT_FAIL',error=str(e));(out/'receipt.json').write_text(json.dumps(r));return r
if __name__=='__main__':
 assert json.loads((ROOT/'environment_resume/receipt.json').read_text())['status']=='ENVIRONMENT_PASS'
 assert json.loads((ROOT/'manual_input01/receipt.json').read_text())['status']=='TRIPLES_INTEGRITY_PASS'
 rows=list(csv.DictReader((ROOT/'prepare/sample_design.csv').open()))
 with concurrent.futures.ProcessPoolExecutor(max_workers=4) as ex:results=list(ex.map(one,enumerate(rows)))
 pd.DataFrame(results).to_csv(OUT/'sample_input_qc_summary.csv',index=False,na_rep='NA')
 ok=all(r['status']=='INPUT_PASS' for r in results)
 (OUT/'receipt.json').write_text(json.dumps(dict(status='INPUT_QC_COMPLETE' if ok else 'PARTIAL_INPUT_FAILURE',n_samples=len(results),n_pass=sum(r['status']=='INPUT_PASS' for r in results),workers=4,threads_per_worker=1,counts_only_new_cohort=True),indent=2))
 assert ok,'Inspect failed libraries; no automatic skip'
