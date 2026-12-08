"""Independent selected-row readback and technical delivery; no state inference."""
import csv, gzip, json, hashlib, sys, concurrent.futures
from collections import Counter
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1'
PREFIX='HUMAN-GSE253902-TPEX-ORTHOGONAL-INPUT-FEASIBILITY-01'
OUT=ROOT/'results/tables'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def writecsv(p,rows):
 with p.open('x',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def readcsv(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
checks=[]
def chk(name,test,detail):
 checks.append(dict(check=name,status='PASS' if test else 'FAIL',detail=str(detail)))
 assert test,(name,detail)
def one(s):
 d=RUN/s['gsm'];npz=np.load(d/'selected_input_counts.npz')
 names=npz['feature_names'].tolist();n=npz['counts'].shape[1]
 selected=['CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2','CD8A','CD8B','TRDC','TRGC1','TRGC2','TYROBP','FCER1G','FCGR3A','CD279_PD-1_ADT','CD366_Tim-3_ADT','CD352_NTB-A_ADT']
 fp=RUN/'input'/next(u.rsplit('/',1)[-1] for u in s['urls'] if 'features' in u)
 with gzip.open(fp,'rt') as f: features=[x.rstrip().split('\t') for x in f]
 rowmap={str(i+1).encode(): selected.index(x[1]) for i,x in enumerate(features) if x[1] in selected}
 # Independent line/token parser instead of the production float/chunk parser.
 recovered=np.zeros((len(selected),n),dtype=np.int64)
 mp=RUN/'input'/next(u.rsplit('/',1)[-1] for u in s['urls'] if 'matrix' in u)
 with gzip.open(mp,'rb') as f:
  header=f.readline();line=f.readline()
  while line.startswith(b'%'):line=f.readline()
  nr,nc,nnz=map(int,line.split());seen=0
  for line in f:
   first,rest=line.split(None,1);seen+=1
   if first in rowmap:
    col,value=map(int,rest.split());recovered[rowmap[first],col-1]=value
 assert seen==nnz
 expected=npz['counts'][[names.index(x) for x in selected]]
 assert np.array_equal(recovered,expected),(s['patient'],'selected raw count mismatch')
 def g(x):return recovered[selected.index(x)]
 t=np.sum(recovered[:6]>0,axis=0)>=2
 ab=t&(g('CD8A')>0)&(g('CD8B')>0);bb=t&(g('CD8B')>0)
 assert np.array_equal(ab,npz['CD8AB_proxy']) and np.array_equal(bb,npz['CD8B_proxy'])
 assert np.all(~ab|bb)
 panel=[x for x in features if x[2]=='Antibody Capture'];iso=[x for x in panel if x[0].startswith('IsoCtrl')]
 return dict(patient=s['patient'],raw_selected_rows=len(selected),n_cells=n,raw_count_values_compared=n*len(selected),raw_count_exact=True,n_CD8AB_proxy=int(ab.sum()),n_CD8B_supported_proxy=int(bb.sum()),n_ADT_features=len(panel),n_isotype_features=len(iso),n_non_isotype_features=len(panel)-len(iso)),[s['patient']+'|'+b for b in npz['barcodes'].tolist()],npz['barcodes'].tolist(),panel

if __name__=='__main__':
 sys.stdout.reconfigure(encoding='utf-8')
 samples=json.loads((RUN/'sample_mapping.json').read_text())
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex: verified=list(ex.map(one,samples))
 patients=readcsv(RUN/'patient_coverage.csv');signals=readcsv(RUN/'protein_technical_signal.csv');presence=readcsv(RUN/'protein_presence.csv')
 patient_by={x['patient']:x for x in patients}
 for r,_,_,_ in verified:
  chk(r['patient']+'_independent_raw_readback',r['raw_count_exact'],r['raw_count_values_compared'])
  for field in ['n_CD8AB_proxy','n_CD8B_supported_proxy']:
   chk(r['patient']+'_'+field,r[field]==int(patient_by[r['patient']][field]),r[field])
 keys=[k for x in verified for k in x[1]];raw=[k for x in verified for k in x[2]]
 chk('namespaced_cell_key_unique',len(set(keys))==len(keys),len(keys))
 chk('matrix_presence_all_prespecified',all(r['matrix_present']=='True' for r in presence),len(presence))
 chk('shared_panel_names',all({x[1] for x in v[3]}=={x[1] for x in verified[0][3]} for v in verified),283)
 chk('ADT_283_equals_274_plus_9',all(v[0]['n_ADT_features']==283 and v[0]['n_isotype_features']==9 for v in verified),'274 non-isotype feature rows + 9 isotype rows')
 pre=json.loads((RUN/'protected_pre.json').read_text())
 for r in pre:chk('protected_'+Path(r['path']).name,sha(ROOT/r['path'])==r['sha256'],r['sha256'])
 allkeys=Counter(raw);colliding_barcodes=sum(n>1 for n in allkeys.values())
 tech=[]
 for name in ['PD-1','TIM-3','SLAMF6','CD3','CD8','CD45RA','CD45RO','CCR7','CD62L','IL7R','CD27','CD28','CD95','CD44','TIGIT','LAG3','CD39','CD69','CD137','CD103']:
  ss=[r for r in signals if r['population']=='CD8AB_proxy' and r['marker']==name]
  n=sum(int(r['n']) for r in ss);nz=sum(int(r['nonzero']) for r in ss)
  tech.append(dict(marker=name,n_patients_measured=len(ss),n_CD8AB_proxy=n,n_nonzero_counts=nz,fraction_nonzero_counts=nz/n,min_patient_median_raw_count=min(float(r['median']) for r in ss),max_patient_median_raw_count=max(float(r['median']) for r in ss),interpretation='TECHNICAL_SIGNAL_ONLY_NOT_PROTEIN_POSITIVITY'))
 total={k:sum(int(r[k]) for r in patients) for k in ['n_barcodes','n_both_modalities_nonzero','n_T_evidence_proxy','n_CD8AB_proxy','n_CD8B_supported_proxy','n_broader_CD8_detection_proxy','n_CD8AB_gamma_delta_boundary','n_CD8AB_innate_boundary']}
 maxp=max(patients,key=lambda r:int(r['n_CD8AB_proxy']))
 summary=dict(time=datetime.now(timezone.utc).isoformat(),status='INPUT_FEASIBLE_FOR_BOUNDED_ORTHOGONAL_PHENOTYPE_DESIGN_WITH_LIMITATIONS',**total,n_patients=6,symptomatic=5,asymptomatic=1,largest_CD8AB_contributor=maxp['patient'],largest_CD8AB_fraction=int(maxp['n_CD8AB_proxy'])/total['n_CD8AB_proxy'],shared_raw_barcodes_across_patients=colliding_barcodes,namespaced_keys_unique=True,author_conventional_CD8='NOT_ESTABLISHED',background_above_positive='NOT_ESTABLISHED',Tpex_identity='NOT_EVALUATED',next_analysis_authorized=False,old_membership_unchanged=True,checks_pass=len(checks))
 table_sources={'patient_coverage':patients,'protein_presence':presence,'protein_technical_signal':signals,'protein_technical_overview':tech,'matrix_QC':readcsv(RUN/'matrix_QC.csv'),'independent_readback':[v[0] for v in verified],'checks':checks}
 for name,rows in table_sources.items():writecsv(OUT/f'{PREFIX}_{name}_v1.csv',rows)
 panel=[dict(feature_id=x[0],feature_symbol=x[1],feature_type=x[2],isotype_control=x[0].startswith('IsoCtrl'),all_six_matrices_present=True) for x in verified[0][3]]
 writecsv(OUT/f'{PREFIX}_actual_ADT_panel_v1.csv',panel)
 with (OUT/f'{PREFIX}_decision_v1.json').open('x',encoding='utf-8') as f:json.dump(summary,f,ensure_ascii=False,indent=2)
 print(json.dumps(summary,ensure_ascii=False,indent=2))
 print(json.dumps(tech,ensure_ascii=False,indent=2))
