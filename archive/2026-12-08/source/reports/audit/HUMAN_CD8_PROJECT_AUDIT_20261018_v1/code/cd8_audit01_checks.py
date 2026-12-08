"""Read-only arithmetic rechecks of already exported tables; no new scientific models."""
from pathlib import Path
from collections import Counter,defaultdict
import csv,json,gzip,hashlib,math,statistics,shutil
import numpy as np
ROOT=Path(__file__).resolve().parents[1];W=ROOT/'reports/audit/HUMAN_CD8_PROJECT_AUDIT_20261018_v1'
files={};checks=[]
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rd(p):
 p=ROOT/p if isinstance(p,str) else p;files[str(p)]=sha(p)
 with (gzip.open if p.suffix=='.gz' else open)(p,'rt',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def ck(n,v,domain):checks.append(dict(domain=domain,check=n,status='PASS' if v else 'FAIL'))
def yes(x):return str(x).lower()=='true'
def finite(x):
 try:return math.isfinite(float(x))
 except:return False
def bh(rows,p,q,n=None,domain='BH'):
 vals=sorted((float(r[p]),i) for i,r in enumerate(rows) if finite(r[p]));running=1.;out={}
 for j in range(len(vals),0,-1):
  v,i=vals[j-1];running=min(running,(n or len(vals))*v/j);out[i]=running
 ck('BH '+p+' '+q+' n='+str(n or len(vals)),all(abs(float(rows[i][q])-v)<1e-10 for i,v in out.items()),domain)
P='results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/'
cells=rd(P+'inputs/cells.csv');by={r['cell_key']:r for r in cells};bg=rd(P+'tables/cell_backgrounds.csv.gz');bc={r['cell_key']:r for r in bg};counts=rd(P+'tables/patient_group_counts.csv')
ck('13330 unique RNA/ADT keys',len(by)==len(cells)==13330 and set(by)==set(bc),'mapping')
ck('same patient key every cell',all(r['patient_unit']==by[r['cell_key']]['patient_unit'] for r in bg),'mapping')
ck('frozen A/B/C/U totals',Counter(r['layer'] for r in cells)==dict(A=1295,B=1624,C=5114,U=5297),'definition')
ck('AB flag exact',all(yes(r['is_AB'])==(r['layer'] in ['A','B']) for r in cells),'definition')
panel=rd(P+'tables/full279_panel.csv');ck('279 ADT 9 isotype 270 CLR',len(panel)==279 and sum(yes(r['isotype']) for r in panel)==9 and sum(yes(r['in_CLR_denominator']) for r in panel)==270,'gating')
summ=[]
for branch in ['TR_Tcm','TR_naive','TR_CCR7','Vallejo_Tcm']:
 subset=[by[r['cell_key']] for r in bg if yes(r[branch])];ct=Counter((r['patient_unit'],r['layer']) for r in subset)
 for r in [x for x in counts if x['branch']==branch]:
  ck(branch+' '+r['patient_unit']+' counts',all(int(r[k])==ct[(r['patient_unit'],k)] for k in ['A','B','C','U']),'gating')
  ck(branch+' '+r['patient_unit']+' eligibility',yes(r['eligible'])==(yes(r['gate_resolved']) and int(r['AB'])>=5 and int(r['nonAB'])>=5),'pairing')
 cr=[x for x in counts if x['branch']==branch and yes(x['eligible'])];summ.append(dict(branch=branch,n_pairs=len(cr),AB=sum(int(x['AB']) for x in cr),nonAB=sum(int(x['nonAB']) for x in cr)))
defs={r['feature_ids'] for r in rd(P+'inputs/definition.csv')}
for b,nfit,ntest in [('TR_Tcm',790,780),('TR_naive',819,808),('TR_CCR7',949,938)]:
 ledger=rd(P+f'tables/{b}_all33538_ledger.csv');tested={r['feature_id'] for r in ledger if yes(r['tested'])};fit={r['feature_id'] for r in ledger if yes(r['filter_pass'])}
 ck(b+' full filter then definition exclusion',len(ledger)==33538 and len(fit)==nfit and len(tested)==ntest and tested==fit-defs,'background')
 for branch in [b]+(['TR_Tcm_depth'] if b=='TR_Tcm' else []):
  genes=rd(P+f'tables/{branch}_all_genes.csv');rank=rd(P+f'tables/{branch}_full_rank.csv');pr=rd(P+f'tables/{branch}_all41.csv');d=rd(P+f'tables/{branch}_design.csv')
  ck(branch+' full nondefinition rank',len(rank)==ntest and {r['feature_id'] for r in rank}==tested,'background')
  ck(branch+' no definition gene tested',not (tested&defs),'definition');bh(genes,'PValue','q_BH_all',ntest,'gene_BH');bh(pr,'pval','q_BH_all',domain='set_BH')
  ck(branch+' all41 including NA',len(pr)==41 and sum(yes(r['eligible']) for r in pr)==sum(finite(r['pval']) for r in pr),'set_BH')
  cols=[k for k in d[0] if k!='library'];mat=np.array([[float(r[k]) for k in cols] for r in d]);rk=np.linalg.matrix_rank(mat)
  ck(branch+' full design rank and df>=5',rk==len(cols) and len(d)-rk>=5,'pairing')
 # Existing aggregated count export only, no original cell matrix/RDS reads.
 pb=rd(P+f'tables/{b}_all33538_pseudobulk.csv.gz');libs=rd(P+f'tables/{b}_library_QC.csv');fid=next(iter(pb[0]));libnames=[k for k in pb[0] if k!=fid]
 sums={l:sum(float(r[l]) for r in pb) for l in libnames};fit_sums={l:sum(float(r[l]) for r in pb if r[fid] in fit) for l in libnames}
 ck(b+' counts nonnegative integers',all(float(r[l])>=0 and float(r[l]).is_integer() for r in pb for l in libnames),'pseudobulk')
 ck(b+' library totals match full33538',all(sums[r['library']]==float(r['full_gene_UMI']) for r in libs),'pseudobulk')
 ck(b+' TMM input retains filtered definition genes',all(fit_sums[r['library']]==float(r['lib.size']) for r in libs),'pseudobulk')
del1=rd(P+'tables/TR_Tcm_patient_deltas.csv');del2=rd(P+'tables/TR_Tcm_depth_patient_deltas.csv');ck('depth deltas are identical raw descriptive deltas',del1==del2,'depth')
libs=rd(P+'tables/TR_Tcm_library_QC.csv');dl=rd(P+'tables/TR_Tcm_depth_design.csv');means=defaultdict(list)
for r in libs:means[r['patient_unit']].append(math.log2(float(r['median_cell_UMI'])))
cov={r['library']:math.log2(float(r['median_cell_UMI']))-statistics.mean(means[r['patient_unit']]) for r in libs}
ck('depth covariate centered within patient',all(abs(float(r['depth_log2_medianUMI'])-cov[r['library']])<1e-12 for r in dl),'depth')
ck('same TMM normalization depth vs baseline',libs==rd(P+'tables/TR_Tcm_depth_library_QC.csv'),'depth')

clinical=[]
for folder,filename in [('HUMAN_GSE314596_CLINICAL_01_v1','all_48_tests_with_BH.csv'),('HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1','all_24_indicator_effects.csv'),('HUMAN_PAULI_CLINICAL_01_v1/run01','all_8_tests_with_BH.csv')]:
 rows=rd(f'results/{folder}/tables/{filename}');families=defaultdict(list)
 for r in rows:families[r['family']].append(r)
 for fam,rs in families.items():bh(rs,'p','q',domain='clinical_BH')
 ck(folder+' no BH-supported result',all(float(r['q'])>=.05 for r in rows if finite(r['q'])),'clinical')
 clinical.append(dict(task=folder,rows=len(rows),families=';'.join(f'{k}:{len(v)}' for k,v in families.items()),raw_p05=sum(float(r['p'])<.05 for r in rows),q05=sum(float(r['q'])<.05 for r in rows)))
 if 'REGRESSION' in folder:
  for r in rows:
   d=rd(f"results/{folder}/designs/{r['model_id']}.csv");cols=[k for k in d[0] if k not in ['model_id','patient']];mat=np.array([[float(x[k]) for k in cols] for x in d]);rk=np.linalg.matrix_rank(mat)
   ck(r['model_id']+' design',len(d)==int(r['n']) and rk==int(r['rank']) and len(d)-rk==int(r['df_residual']),'clinical_design')
   ck(r['model_id']+' effect unit',abs(float(r['effect'])-float(r['increment'])*float(r['beta']))<1e-10,'clinical_scale')

D='results/HUMAN_CD8_PAGA_DPT_01_v1/';dc=rd(D+'inputs/cells.csv');keys=[r['cell_key'] for r in dc];vectors={};med=[]
def rankmean(v):
 order=np.argsort(v);out=np.empty(len(v));i=0
 while i<len(v):
  j=i+1
  while j<len(v) and v[order[j]]==v[order[i]]:j+=1
  out[order[i:j]]=(i+j-1)/2;i=j
 return out
for k in [15,30]:
 for root in [1,2,3]:
  rs=rd(D+f'remote/analysis/k{k}/root{root}/all2698_dpt.csv');checkmap={r['cell_key']:r for r in rs}
  ck(f'k{k}r{root} all2698 identities',len(checkmap)==2698 and set(checkmap)==set(keys),'trajectory')
  ck(f'k{k}r{root} labels unchanged',all(yes(checkmap[r['cell_key']]['is_A'])==yes(r['is_A']) and yes(checkmap[r['cell_key']]['is_B'])==yes(r['is_B']) for r in dc),'trajectory')
  ck(f'k{k}r{root} 20 C6 NA',sum(not finite(r['DPT']) for r in rs)==20 and all(finite(r['DPT'])!=yes(r['is_C6']) for r in rs),'trajectory')
  vectors[(k,root)]=np.array([float(checkmap[x]['DPT']) for x in keys if finite(checkmap[x]['DPT'])])
  for group in ['A','B','non_AB']:
   vals=[float(r['DPT']) for r in rs if finite(r['DPT']) and (yes(r['is_A']) if group=='A' else yes(r['is_B']) if group=='B' else not (yes(r['is_A']) or yes(r['is_B'])))]
   med.append(dict(k=k,root=root,group=group,n=len(vals),median=statistics.median(vals)))
corr=[]
for root in [1,2,3]:corr.append(dict(comparison=f'k15_vs_k30_root{root}',rho=float(np.corrcoef(rankmean(vectors[(15,root)]),rankmean(vectors[(30,root)]))[0,1])))
for k in [15,30]:
 for r1,r2 in [(1,2),(1,3),(2,3)]:corr.append(dict(comparison=f'k{k}_root{r1}_vs_root{r2}',rho=float(np.corrcoef(rankmean(vectors[(k,r1)]),rankmean(vectors[(k,r2)]))[0,1])))

for name,rows in [('arithmetic_checks.csv',checks),('protein_coverage_recomputed.csv',summ),('clinical_families.csv',clinical),('dpt_medians_recomputed.csv',med),('dpt_correlations_recomputed.csv',corr)]:
 with (W/'tables'/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
manifest=[dict(path=str(Path(p).relative_to(ROOT)),sha256_before=h,sha256_after=sha(Path(p)),unchanged=h==sha(Path(p))) for p,h in files.items()]
(W/'receipts/READ_RECEIPT.json').write_text(json.dumps(dict(real_models=0,new_GSEA=0,original_singlecell_object_reads=0,files=manifest,checks=len(checks),failures=[r for r in checks if r['status']!='PASS']),ensure_ascii=False,indent=2),encoding='utf-8')
shutil.copy2(__file__,W/'code'/Path(__file__).name)
print(json.dumps(dict(files=len(files),checks=len(checks),failed=[r for r in checks if r['status']!='PASS'],clinical=clinical,correlations=corr),indent=2))
