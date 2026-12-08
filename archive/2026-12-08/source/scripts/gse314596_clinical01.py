"""Authorized GSE314596 clinical analysis: preflight, freeze, R statistics, QC, figures.
No expression/RDS access. Never executes at import. All hypotheses fixed in config.
"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
import sys, json, csv, hashlib, shutil, subprocess, platform, datetime, math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
PRIVATE=ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'
sys.path.insert(0,str(PRIVATE))
import numpy as np
import pandas as pd
import scipy
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
BASE=ROOT/'results/HUMAN_GSE314596_CLINICAL_01_v1'
RSCRIPT=Path('C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe')
RFILE=ROOT/'scripts/gse314596_clinical01_stats.R'
PROPS=['A_pct','B_pct']
PROGS=['D_memory_progenitor_associated','D_cytotoxic','D_exhaustion_associated','D_MYC','D_central_memory','D_Tpex']
METRICS=PROPS+PROGS
LABELS=dict(zip(METRICS,['A / frozen CD8 (%)','B / frozen CD8 (%)','Memory / progenitor','Cytotoxic','Exhaustion-associated','MYC','Central memory','Tpex']))
GROUPS=['ICM','NICM','Donor']; COLORS={'ICM':'#D47539','NICM':'#416C9B','Donor':'#5E9679'}
SOURCE={
 'clinical':'results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/tables/sample_clinical_match.csv',
 'author_clinical':'results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/tables/author_clinical_28x35_parsed.csv',
 'counts':'results/HUMAN_GSE314596_ADT_RNA_01_v1/tables/full_cd8/ABCU_patient_counts.csv',
 'summaries':'results/HUMAN_GSE314596_ADT_RNA_01_v1/tables/full_cd8/ABCU_patient_continuous.csv',
 'cells':'results/HUMAN_GSE314596_ADT_RNA_01_v1/tables/full_cd8/cell_values_scores.csv.gz',
 'score_config':'results/HUMAN_GSE314596_ADT_RNA_01_v1/config.json',
 'planning':'reports/GSE314596_CLINICAL_PLANNING_INPUTS_20261017_v1.md',
 'author_code':'results/HUMAN_CD8_MANUSCRIPT_COMPOSITION_ADDENDUM_20261013_v1/sources/Jin2025_06_scRNAseq.R',
 'project_effect_code':'scripts/atlas/HUMAN_GSE253903_PATIENT_SYMPTOM_PROGRAM_01_v1.R'}
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def log(event,**kw):
    with (BASE/'logs/execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),event=event,**kw),ensure_ascii=False)+'\n')
def save(df,name):df.to_csv(BASE/'tables'/name,index=False,float_format='%.17g')
def run_r(mode,out):
    env=os.environ.copy();env['LC_ALL']='C';env['LANG']='C'
    attempt=1+len(list((BASE/'logs').glob(f'R_{mode}*.stdout')))
    start=now();r=subprocess.run([str(RSCRIPT),'--vanilla',RFILE.relative_to(ROOT).as_posix(),mode,Path(out).relative_to(ROOT).as_posix()],cwd=ROOT,env=env,capture_output=True)
    (BASE/'logs'/f'R_{mode}_{attempt:02d}.stdout').write_bytes(r.stdout);(BASE/'logs'/f'R_{mode}_{attempt:02d}.stderr').write_bytes(r.stderr)
    log('R_'+mode,start=start,end=now(),exit=r.returncode,command='Rscript --vanilla scripts/gse314596_clinical01_stats.R '+mode)
    if r.returncode:raise RuntimeError(r.stderr.decode('utf-8',errors='replace'))
def bh(p):
    p=np.asarray(p,float);order=np.argsort(p,kind='stable');q=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    out=np.empty_like(p);out[order]=np.minimum(1,q);return out
def preflight():
    if (BASE/'receipts/preflight.json').exists():raise RuntimeError('Existing preflight: resume next phase; do not overwrite')
    for d in ['inputs','receipts','tables','figures','reports','logs','code','administrative_before']: (BASE/d).mkdir(parents=True,exist_ok=True)
    # Preserve the initial environment probe issue; use an existing cache, no install.
    log('initial_probe_note',issue='Default Python scipy absent; reused existing verified project private_packages',R_locale='Initial C.UTF-8 startup warnings; child process uses LC_ALL=C',scientific_started=False)
    out=BASE/'receipts'/('synthetic'+str(1+len(list((BASE/'receipts').glob('synthetic*')))));out.mkdir()
    run_r('preflight',out)
    r=pd.read_csv(out/'synthetic_stats.csv')
    x=[1,2,2,4,6];y=[2,3,3,5];z=[0,1,4,7]
    w=stats.mannwhitneyu(x,y,alternative='two-sided',method='asymptotic',use_continuity=True)
    k=stats.kruskal(x,y,z);c=stats.spearmanr([1,1,2,3,5,7,8],[6,3,3,2,8,5,9])
    expected=[(w.statistic,w.pvalue),(k.statistic,k.pvalue),(c.statistic,c.pvalue)]
    assert np.allclose(r[['stat','p']].to_numpy(),expected,atol=2e-13,rtol=2e-12)
    b=pd.read_csv(out/'synthetic_BH.csv');assert np.allclose(bh(b.p),b.q,atol=1e-14)
    fig,ax=plt.subplots();ax.scatter(x[:4],y);fig.savefig(out/'plot.png');plt.close(fig)
    with Image.open(out/'plot.png') as im:im.verify()
    pd.DataFrame({'label':['合成','test'],'value':[1.25,2.5]}).to_csv(out/'utf8.csv',index=False)
    assert pd.read_csv(out/'utf8.csv').label.iloc[0]=='合成'
    dump(BASE/'receipts/preflight.json',dict(status='PASS',time=now(),real_research_objects_read=False,
      tests=['R stats functions','SciPy independent tied fixtures','BH unsorted tied fixture','PNG render/read','UTF8 CSV roundtrip'],
      python=sys.version,executable=sys.executable,versions={m.__name__:m.__version__ for m in [np,pd,scipy,matplotlib]},
      locations={m.__name__:m.__file__ for m in [np,pd,scipy,matplotlib]},Rscript=str(RSCRIPT),resources='1 local process, 1 internal thread; tiny donor tables, parallel overhead exceeds benefit'))
    print('PREFLIGHT PASS; no real input read; no dependency installation')
def prepare():
    assert json.loads((BASE/'receipts/preflight.json').read_text())['status']=='PASS'
    assert not (BASE/'inputs/config.json').exists(),'Input freeze already exists'
    config=dict(task='HUMAN-GSE314596-CLINICAL-01',time=now(),authorization='User confirmed fixed clinical plan in delegated transcript; full execution authorized',
      units='26 unique author Labels',HF_counts={'ICM':12,'NICM':9,'Donor':5},proportion_denominator='all frozen CD8 per donor; A_pct and B_pct in percent',
      program_features=PROGS,aggregation='weighted mean of frozen A and B patient means by their valid feature n; retain patient-full-CD8 midrank background',
      HF_pairs=[['ICM','NICM'],['ICM','Donor'],['NICM','Donor']],KW='R stats::kruskal.test; asymptotic chi-square, average ranks and tie correction; raw P only; no gate',
      wilcoxon=dict(implementation='R stats::wilcox.test',alternative='two.sided',paired=False,exact=False,correct=True,ties='average ranks and tie-corrected normal approximation'),
      spearman=dict(implementation='R stats::cor.test',method='spearman',alternative='two.sided',exact=False,continuity=False,ties='average ranks; t approximation'),
      BH_families={'HF_proportion_pairwise':6,'HF_program_pairwise':18,'EF_disease21':8,'EF_all26':8,'MI_ICM12':8},
      EF_scopes={'primary':'ICM+NICM 21','supplement':'all26'},MI_scope='ICM only; MI1=8 vs MI0=4',
      effects='median(group1)-median(group2); rank-biserial 2U/(n1*n2)-1; additional mean difference and unadjusted 95% Welch CI from existing project helper',
      display='raw P<.05 and BH q<.05 separately; no new trend cutoff; all tests and donors shown',
      exclusions='none; no cluster6 clinical analysis; no extra clinical covariates; no new scores',resources={'processes':1,'internal_threads':1,'max_expected_memory_GB':1},source=SOURCE)
    dump(BASE/'inputs/config.json',config)
    manifest=[]
    for key,path in SOURCE.items():
        p=ROOT/path;assert p.is_file();manifest.append(dict(key=key,path=path,bytes=p.stat().st_size,sha256=sha(p)))
        if key!='cells':shutil.copy2(p,BASE/'inputs'/f'{key}{p.suffix}')
    dump(BASE/'inputs/source_manifest.json',manifest)
    for f in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/f,BASE/'administrative_before'/f)
    for p in [Path(__file__),RFILE]:shutil.copy2(p,BASE/'code'/p.name)
    c=pd.read_csv(BASE/'inputs/clinical.csv',keep_default_na=False);c=c[c.in_frozen_CD8.astype(str).str.lower().eq('true')].copy()
    cnt=pd.read_csv(BASE/'inputs/counts.csv');s=pd.read_csv(BASE/'inputs/summaries.csv')
    assert len(c)==26 and c.Label.nunique()==26 and c['Seurat sampleID'].nunique()==26
    assert c['HF etiology'].value_counts().to_dict()==config['HF_counts']
    rows=[];audit=[]
    for _,a in c.iterrows():
        patient=a.Label;ct=cnt[cnt.patient.eq(patient)].set_index('layer');assert set(ct.index)==set('ABCU')
        assert ct.n_patient.nunique()==1 and int(ct.n.sum())==int(ct.n_patient.iloc[0])==int(a.n_frozen_CD8)
        row=dict(sampleID=a['Seurat sampleID'],patient=patient,HF=a['HF etiology'],EF_original=a.EF,
          EF_percent=float(str(a.EF).replace('%','').strip()),MI=int(a.MI),N_CD8=int(ct.n.sum()),
          A=int(ct.loc['A','n']),B=int(ct.loc['B','n']),C=int(ct.loc['C','n']),U=int(ct.loc['U','n']))
        row['N_AB']=row['A']+row['B'];row['A_pct']=100*row['A']/row['N_CD8'];row['B_pct']=100*row['B']/row['N_CD8']
        for f in PROGS:
            q=s[s.patient.eq(patient)&s.layer.isin(['A','B'])&s.feature.eq(f)].set_index('layer')
            assert set(q.index)=={'A','B'} and q['mean'].notna().all()
            assert int(q.loc['A','n'])==row['A'] and int(q.loc['B','n'])==row['B']
            row[f]=float((q['n']*q['mean']).sum()/q['n'].sum())
            audit.append(dict(patient=patient,feature=f,nA=row['A'],nB=row['B'],meanA=q.loc['A','mean'],meanB=q.loc['B','mean'],weighted_AB_mean=row[f]))
        rows.append(row)
    d=pd.DataFrame(rows);assert list(d[['A','B','C','U']].sum())==[1295,1624,5114,5297]
    save(d,'donor_analysis_input.csv');save(pd.DataFrame(audit),'program_aggregation_audit.csv')
    dump(BASE/'receipts/input_prepared.json',dict(time=now(),n=26,status='PASS',N_CD8=int(d.N_CD8.sum()),N_AB=int(d.N_AB.sum()),EF_format_only=[{'sampleID':'sample10','old':'7%','new':7}]))
    log('INPUT_FROZEN_AND_PREPARED',donors=26,cells=13330)
    print('INPUT PREPARED: 26 donors, all counts and summary keys match')
def analyze():
    assert not (BASE/'tables/MI_ICM12.csv').exists(),'Completed stats exist; do not rerun'
    run_r('run',BASE/'tables')
    dump(BASE/'receipts/statistics_complete.json',dict(time=now(),status='PASS',KW_tests=8,tests_with_BH=48))
    for name in ['HF_proportion_pairwise','HF_program_pairwise','EF_disease21','EF_all26','MI_ICM12']:
        r=pd.read_csv(BASE/'tables'/f'{name}.csv');print(name,'raw P<.05',int((r.p<.05).sum()),'q<.05',int((r.q<.05).sum()))
        print(r[r.p<.05].to_string(index=False))
if __name__=='__main__':
    {'preflight':preflight,'prepare':prepare,'analyze':analyze}[sys.argv[1]]()
