from common import *
import shutil, urllib.request, importlib.metadata as im, ast
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
assert not (RUN/'plan.json').exists(),'Existing run must be resumed rather than overwritten'

# New-interface preflight: synthetic only. Existing environment is reused unchanged.
rng=np.random.default_rng(20261208)
x=rng.normal(size=25);hf=np.array([0]*5+[1]*20);y=.7*x+.2*hf+rng.normal(0,.1,25)
idx=np.concatenate([rng.choice(np.where(hf==g)[0],(100, int(sum(hf==g))),replace=True) for g in [0,1]],axis=1)
rho=stats.pearsonr(stats.rankdata(x[idx],axis=1),stats.rankdata(y[idx],axis=1),axis=1).statistic
for i in range(4):assert abs(rho[i]-stats.spearmanr(x[idx[i]],y[idx[i]]).statistic)<1e-12
fit=sm.OLS(y,sm.add_constant(pd.DataFrame({'x':x,'HF':hf}))).fit(cov_type='HC3',use_t=True)
assert fit.params['x']>.5 and len(multipletests([.01,.3,.8],method='fdr_bh')[1])==3
syn=pd.DataFrame({'patient':['s1','s2'],'score':[1.,2.]});syn.to_csv(RUN/'synthetic.csv.gz',index=False)
assert len(pd.read_csv(RUN/'synthetic.csv.gz'))==2
dump(RUN/'python_preflight.json',{'status':'PASS','real_research_data_read':False,'python':sys.executable,'versions':{p:im.version(p) for p in ['numpy','pandas','scipy','statsmodels','matplotlib']},'checks':['Spearman/bootstrap batch vs scipy.spearmanr','OLS HC3','BH family','CSV round trip']})

url='https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=HALLMARK_APOPTOSIS&fileType=json'
req=urllib.request.Request(url,headers={'User-Agent':'C2-public-research/1.0'})
raw=urllib.request.urlopen(req,timeout=30).read()
(RUN/'inputs/HALLMARK_APOPTOSIS_official.json').write_bytes(raw)
apop=json.loads(raw)['HALLMARK_APOPTOSIS']['geneSymbols']
old=ROOT/'results/DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1/tables/T3B0_MSigDB_External_IL7_GeneSets_Manifest.json'
hall=json.loads(old.read_text(encoding='utf-8'))['HALLMARK_IL2_STAT5_SIGNALING']
cfg=json.loads((ROOT/'results/LUO_DISCOVERY_REFINEMENT_v1/run01/config.json').read_text(encoding='utf-8'))
tree=ast.parse((ROOT/'scripts/run_dir3b_multicohort_il7_symptom_20261202.py').read_text(encoding='utf-8-sig'))
excl=next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='GATING_EXCL' for t in n.targets))|{'CD44','CD69','FAS'}
programs={
 'STAT5':{'name':'HALLMARK_IL2_STAT5_SIGNALING','genes':hall['official_symbols'],'source':hall['source_url']},
 'Apoptosis':{'name':'HALLMARK_APOPTOSIS','genes':apop,'source':url},
 'Activation_AP1':{'name':'Activation_AP1','genes':cfg['gene_programs']['Activation_AP1'],'source':'Existing project gene_programs; not a Luo original standalone signature'},
}
for p in programs.values():
    p['genes']=sorted(set(p['genes']));p['excluded']=sorted(set(p['genes'])&excl);p['clean_genes']=sorted(set(p['genes'])-excl)
dump(RUN/'inputs/programs_frozen.json',{'programs':programs,'excluded_definition_genes':sorted(excl),'auxiliary':['BCL2','IL7R','OXPHOS_Core'],'full_versions':'Supplementary source/parity only; primary uses clean sets.'})

sources=[
 'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz',
 'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_donor26_C2a_C2b_clinical_multimodal.csv',
 'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T02_patient_comparison_and_eligibility.csv',
 'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T05_primary_effects_and_direct_interaction.csv',
 'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T11_common_patient_C2_composition_standardization.csv',
 'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T12_composition_sensitivity_effects.csv',
 'results/GSE253902_C2_CD127_20261208_v1/run01/inputs/reference_counts.rds',
 'results/GSE253902_C2_CD127_20261208_v1/run01/inputs/reference_metadata.csv',
 'results/LUO_DISCOVERY_REFINEMENT_v1/run01/config.json',
 str(old.relative_to(ROOT)),
 'reports/CD127受体表型与维持状态_后续任务书_20261208_v1/后续任务书.md',
]
dump(RUN/'input_manifest_before.json',[{'path':p,'bytes':(ROOT/p).stat().st_size,'sha256':sha(ROOT/p)} for p in sources])
plan={'date':'2026-12-08','authorization':'User approved executing the follow-up plan; published-method alignment and proportionate exploratory standards.',
 'task':'Frozen pure C2 continuous CD127-RNA association; public disease protein cohort eligibility only',
 'C2_cells':2153,'pure_CD8_cells':15973,'patient_eligibility':'Frozen primary table:25 patients,5 Donor20HF; no new gating',
 'main_predictor':'C2_CD127_mean','companion_predictor':'D_mean=C2-GZMK CD127',
 'primary_endpoints':list(programs),'gene_sets_sha256':sha(RUN/'inputs/programs_frozen.json'),
 'scoring':'Exact reuse/Seurat LogNormalize scale10000, full frozen gene denominator, mean clean genes per cell then patient C2 mean. Must match archived AP1/BCL2/IL7R before association.',
 'main_test':'SciPy Spearman two-sided conventional asymptotic P; BH across3 primary programs; percentile patient bootstrap10000 stratified5/20',
 'models':'statsmodels OLS HC3 use_t, standardized RNA score~standardized continuous CD127+HF; separate explanatory +C2b_fraction or +RNAdepth, no covariate fishing',
 'supplementary':'Same3 associations with internal D_mean, own BH family; BCL2/IL7R/OXPHOS auxiliary; frozen prior composition/technical tables reused; LOO direction/effect and nominal significance separately',
 'seed':20261208,'bootstraps':10000,'resources':{'workers':1,'math_threads':1,'CPU_budget':2,'memory_GiB':8},
 'scientific_adaptation':'No C2 identity alteration. Clean programs remove fixed definition overlaps, not original untouched gene sets. Retrospective exploratory analysis.',
 'stop':'Input/cell/clinical mismatch or normalization not recoverable; retain failures and fix technical errors within authorized scope.',
 'exclusions':'No new cohort science, no GSE190570 rerun, no functional or causal claims.'}
dump(RUN/'plan.json',plan)
for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,RUN/'source_snapshot'/n)
shutil.copy2(ROOT/'reports/CD127受体表型与维持状态_后续任务书_20261208_v1/后续任务书.md',RUN/'source_snapshot/approved_plan.md')
print('PYTHON SYNTHETIC PREFLIGHT PASS; PLAN AND GENE SETS FROZEN', {k:len(v['clean_genes']) for k,v in programs.items()})

