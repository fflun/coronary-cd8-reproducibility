from pathlib import Path
import csv,json,hashlib,gzip,math,sys
ROOT=Path(__file__).resolve().parents[1];W=ROOT/'results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1'
import numpy as np
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def num(v):return float(v) if v not in ['NA','','NaN'] else float('nan')
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def bh(p):
 p=np.array(p);n=len(p);order=np.argsort(p);q=np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1];r=np.empty(n);r[order]=np.minimum(q,1);return r
def write(p,rows):
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
 checks=[]
 def ck(name,ok,detail=''):
  checks.append(dict(check=name,pass_check=bool(ok),detail=detail));assert ok,(name,detail)
 cfg=json.loads((W/'inputs/CONFIG.json').read_text(encoding='utf-8'))
 for r in read(W/'inputs/protected_sources.csv'):ck('protected_source_sha:'+r['path'],sha(ROOT/r['path'])==r['sha256'])
 for r in cfg['staged']:ck('staged_sha:'+r['path'],sha(W/r['path'])==r['sha256'])
 sets=json.loads((W/'inputs/gene_sets41.json').read_text());core={r['pathway'] for r in read(W/'inputs/core17.csv')}
 allprograms=[];ifns=[];genes_summary=[];shared={}
 for c in cfg['cohorts']:
  p=W/c;rank=read(p/'full_nondefinition_rank.csv');allfit=read(p/'all_fit_features.csv');programs=read(p/'full41_with_old_comparison.csv');ds=read(W/'inputs'/c/'library_design.csv')
  if c=='GSE246315':ds=[r for r in ds if r['model']=='P8']
  ck(c+'_fitted_test_counts',len(allfit)==(3460 if c=='GSE246315' else 1170) and len(rank)==(3447 if c=='GSE246315' else 1159))
  ck(c+'_definition_exclusion',all(x['definition25']=='FALSE' for x in rank))
  ck(c+'_full_gene_BH',np.allclose(bh([num(r['PValue']) for r in rank]),[num(r['q_BH_full_nondefinition']) for r in rank],rtol=1e-12,atol=1e-14))
  ck(c+'_rank_order',[(num(r['logFC']),r['feature_id']) for r in rank]==sorted([(num(r['logFC']),r['feature_id']) for r in rank],key=lambda r:(-r[0],r[1])))
  v=np.array([num(r['logFC']) for r in rank]);symbols=[r['symbol'] for r in rank];ck(c+'_unique_symbols',len(set(symbols))==len(symbols))
  for family,field in [('all41','q_BH_all41'),('core17','q_BH_core17')]:
   eligible=[r for r in programs if r['eligible']=='TRUE' and (family=='all41' or r['pathway'] in core)]
   ck(c+'_'+family+'_BH',np.allclose(bh([num(r['pval']) for r in eligible]),[num(r[field]) for r in eligible],rtol=1e-12,atol=1e-14))
  for r in programs:
   hits=np.array([s in sets[r['pathway']] for s in symbols]);size=int(hits.sum());ck(c+'_'+r['pathway']+'_coverage',size==int(r['size']))
   if r['eligible']=='TRUE':
    steps=np.where(hits,np.abs(v)/np.abs(v[hits]).sum(),-1/(len(v)-size));running=np.cumsum(steps);es=running.max() if running.max()>-running.min() else running.min()
    ck(c+'_'+r['pathway']+'_independent_ES',abs(es-num(r['ES']))<1e-12)
    le=set(r['leading_edge'].split(';'));expected=set(np.array(symbols)[hits & (np.arange(len(v))<=running.argmax() if es>0 else np.arange(len(v))>running.argmin())])
    ck(c+'_'+r['pathway']+'_leading_edge',le==expected)
   else:ck(c+'_'+r['pathway']+'_NA_retained',r['NES']=='NA' and r['pval']=='NA' and r['q_BH_all41']=='NA')
  # Read already-aggregated small pseudobulk; independently verify exported logCPM and paired deltas.
  with gzip.open(W/'inputs'/c/'counts.csv.gz','rt') as f:
   rr=csv.reader(f);header=next(rr);j=[header.index(r['library']) for r in ds];raw={r[0]:[int(r[k]) for k in j] for r in rr}
  lc=read(p/'full_fit_logCPM.csv');lq=read(p/'library_QC.csv');cols=[r['library'] for r in ds]
  eff=np.array([float(r['lib.size'])*float(r['norm.factors']) for r in lq]);prior=2*eff/eff.mean()
  counts=np.array([raw[r['feature_id']] for r in lc]);pred=np.log2((counts+prior)/(eff+2*prior)*1e6);observed=np.array([[float(r[k]) for k in cols] for r in lc])
  ck(c+'_logCPM_independent',np.max(np.abs(pred-observed))<1e-11,str(float(np.max(np.abs(pred-observed)))))
  delta=read(p/'patient_deltas.csv');pts=list(dict.fromkeys(r['patient_unit'] for r in ds));error=0
  for pt in pts:
   a=next(i for i,r in enumerate(ds) if r['patient_unit']==pt and r['arm']=='candidate');b=next(i for i,r in enumerate(ds) if r['patient_unit']==pt and r['arm']=='reference')
   error=max(error,float(np.max(np.abs((pred[:,a]-pred[:,b])-np.array([float(r[pt]) for r in delta])))))
  ck(c+'_paired_delta_independent',error<1e-11,str(error))
  old=read(p/'old853_statistic_pairs.csv')
  for k in ['logFC','logCPM','F','PValue']:ck(c+'_old853_'+k,all(abs(float(r['new_'+k])-float(r['old_'+k]))<=1e-8*max(1,abs(float(r['old_'+k]))) for r in old))
  allprograms.extend(programs)
  for r in programs:
   if 'INTERFERON' in r['pathway']:
    ifns.append(r);shared[c]=set(r['leading_edge'].split(';'))
  genes_summary.append(dict(cohort=c,tested=len(rank),up_q05=sum(num(r['q_BH_full_nondefinition'])<.05 and num(r['logFC'])>0 for r in rank),down_q05=sum(num(r['q_BH_full_nondefinition'])<.05 and num(r['logFC'])<0 for r in rank)))
 write(W/'tables/ALL82_PROGRAM_RESULTS.csv',allprograms);write(W/'tables/IFNG_FULL_BACKGROUND_COMPARISON.csv',ifns);write(W/'tables/GENE_TEST_SUMMARY.csv',genes_summary)
 intersect=sorted(set.intersection(*shared.values()));write(W/'tables/IFNG_SHARED_LEADING_EDGE.csv',[dict(symbol=s) for s in intersect])
 ck('IFNalpha_not_in_frozen41_no_added_test',not any('INTERFERON_ALPHA' in s for s in sets))
 write(W/'receipts/INDEPENDENT_ARITHMETIC_CHECKS.csv',checks)
 receipt=dict(status='PASS',checks=len(checks),all_pass=True,models_refit_by_QA=0,permutations_rerun_by_QA=0,author_final_QC_still_pending=True,IFNgamma_shared_LE=intersect,IFNalpha_in_frozen41=False,independence='same executor; independent Python arithmetic path, not external auditor')
 (W/'receipts/ARITHMETIC_QA.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(receipt))
if __name__=='__main__':main()
