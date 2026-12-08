"""Stage 3: inventory existing results only; no statistical tests or normalization."""
from pathlib import Path
import pandas as pd
import numpy as np
import hashlib,json,shutil,datetime
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1'
S=R/'results/HUMAN_CD8_STATE_DEPTH_01_v1';D=R/'results/HUMAN_CD8_STATE_DEPTH_DESCRIPTIVE_01_v1';P=R/'results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1';F=R/'results/HUMAN_CD8_IFN_FOLLOWUP_01_v1'
for d in ['inputs','tables','receipts','reports','code','logs']:(W/d).mkdir(exist_ok=True)
sources={};checks=[]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def reg(p):
 p=Path(p);k=p.relative_to(R).as_posix();h=sha(p)
 if k in sources:assert sources[k]['sha256']==h
 sources[k]=dict(path=k,bytes=p.stat().st_size,sha256=h);return p
def rd(p):return pd.read_csv(reg(p),float_precision='round_trip')
def js(p):return json.loads(reg(p).read_text(encoding='utf-8'))
def ck(k,v):
 checks.append(dict(check=k,passed=bool(v)))
 if not v:raise AssertionError(k)
def csv(d,n):d.to_csv(W/'tables'/n,index=False,encoding='utf-8-sig',na_rep='NA')
def put(n,v):(W/n).write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf-8')
sets=js(S/'inputs/SIX_SETS.json');sets41=js(P/'inputs/gene_sets41.json');genes=sorted(set(sets['gamma_full'])|set(sets['alpha_full']));focus=['HLA-DRB1','CD74','PSMB9','PSME1','PSME2','B2M','CD69','GZMA','LY6E','MT2A']
inventory=rd(F/'inputs/IFN_MEMBER_INVENTORY.csv');ck('legacy dictionary224',set(inventory.gene)==set(genes))
shutil.copyfile(F/'inputs/IFN_MEMBER_INVENTORY.csv',W/'inputs/LEGACY_IFN_MEMBER_INVENTORY.csv')
for g,t in inventory.groupby('gene'):ck('membership '+g,t.in_gamma.eq(g in sets['gamma_full']).all() and t.in_alpha.eq(g in sets['alpha_full']).all())
sixmembers=rd(D/'tables/SIX_SET_ALL_MEMBERS_COMPARISON.csv');basegene=rd(D/'tables/IFN224_UNIQUE_MEMBERS_COMPARISON.csv');spec=js(S/'inputs/COHORTS.json')
reg(D/'reports/RESULTS_AND_RULES.md');reg(S/'reports/RESULTS.md')
rna_base6=rd(R/'results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1/tables/ALL24_SIX_SET_RESULTS.csv');rna_base6['cohort']=rna_base6.analysis_id.replace({'GSE253903_ABref_C1':'GSE253903'})
rna_d6=rd(S/'tables/ALL24_DEPTH_SIX_SET_RESULTS.csv');prot6=rd(F/'tables/sensitivity_all_planned.csv')
rows=[];branches=[];programrows=[];program_sources={};rankmaps={}
for s in spec:
 co=s['cohort'];q=basegene[basegene.cohort==co]
 for phase in ['baseline','depth']:
  bid=co+'_RNA_'+phase
  branches.append(dict(branch=bid,cohort=co,background=s['background'],modality='RNA_BACKGROUND',phase=phase,patients=s['pairs'],AB=s['AB'],CU=s['CU'],rank_n=s['full_nondefinition_rank_n'],independence='SAME_COHORT_BASELINE_DEPTH_NOT_REPLICATES'))
  rankmaps[bid]=q[q.comparable].set_index('gene').feature_id.to_dict()
  for a in q.to_dict('records'):
   rows.append(dict(branch=bid,cohort=co,phase=phase,modality='RNA_BACKGROUND',gene=a['gene'],feature_id=a['feature_id'],available=bool(a['comparable']),status=a['previous_availability_status'],logFC=a['logFC_'+phase],P=a['PValue_'+phase],gene_q=a['gene_q_existing_'+phase],gene_q_scope=a['baseline_gene_q_scope'] if phase=='baseline' else 'NOT_COMPUTED_IN_SINGLE_D_TASK',source=a['baseline_source'] if phase=='baseline' else a['depth_source']))
  pr=(rna_base6 if phase=='baseline' else rna_d6);pr=pr[pr.cohort==co]
  program_sources[(bid,'SIX_FIXED')]=pr
  if phase=='baseline':program_sources[(bid,'ORIGINAL41')]=rd(R/s['existing_main_program'])
ledger=rd(P/'tables/TR_Tcm_all33538_ledger.csv').set_index('feature_id')
for phase in ['baseline','depth']:
 name='TR_Tcm'+('_depth' if phase=='depth' else '');bid='GSE314596_PROTEIN_'+phase
 p=P/'tables'/f'{name}_all_genes.csv';d=rd(p).set_index('feature_id');ck(bid+' rank780',len(d)==780)
 branches.append(dict(branch=bid,cohort='GSE314596',background='CCR7+CD45RA-CD45RO+ frozen TR_Tcm, no cluster6 restriction',modality='PROTEIN_BACKGROUND',phase=phase,patients=8,AB=98,CU=345,rank_n=780,independence='SAME_GSE314596_NOT_EXTERNAL_VALIDATION'))
 rankmaps[bid]={g:g for g in genes if g in d.index}
 for g in genes:
  present=g in d.index
  status='TESTED_FULL_RANK' if present else 'ABSENT_EXACT_SOURCE_SYMBOL' if g not in ledger.index else 'EXCLUDED_DEFINITION_RELATED' if ledger.loc[g,'definition25'] else 'BELOW_FROZEN_EXPRESSION_FILTER'
  rows.append(dict(branch=bid,cohort='GSE314596',phase=phase,modality='PROTEIN_BACKGROUND',gene=g,feature_id=g if g in ledger.index else np.nan,available=present,status=status,logFC=d.loc[g,'logFC'] if present else np.nan,P=d.loc[g,'PValue'] if present else np.nan,gene_q=d.loc[g,'q_BH_all'] if present else np.nan,gene_q_scope='EXISTING_BH_780_NONDEFINITION_GENES',source=p.relative_to(R).as_posix()))
 program_sources[(bid,'ORIGINAL41')]=rd(P/'tables'/f'{name}_all41.csv')
 program_sources[(bid,'SIX_FIXED')]=prot6[prot6.analysis_id=='GSE314596_'+name]
members=pd.DataFrame(rows);branch=pd.DataFrame(branches)
members['direction']=np.where(~members.available,'NOT_EVALUABLE',np.where(members.logFC<0,'negative',np.where(members.logFC>0,'positive','exact_zero')))
members['user_focus']=members.gene.isin(focus);members['fixed_memberships']=members.gene.map(lambda g:';'.join(k for k,v in sets.items() if g in v));members['original41_memberships']=members.gene.map(lambda g:';'.join(k for k,v in sets41.items() if g in v))
# Original and fixed-six runs stay separate, including absent original41 depth runs.
for b in branch.itertuples():
 for family,definition in [('ORIGINAL41',sets41),('SIX_FIXED',sets)]:
  src=program_sources.get((b.branch,family));absent=src is None
  for path,gs in definition.items():
   row=dict(branch=b.branch,cohort=b.cohort,phase=b.phase,modality=b.modality,family=family,pathway=path,defined_n=len(gs))
   if absent:row.update(status='NOT_RUN_EXISTING_SCOPE',covered_n=np.nan,eligible=False,NES=np.nan,P=np.nan,q=np.nan,q_scope='NOT_RUN',BH_n=np.nan,leading_edge=np.nan,source='NO_EXISTING_ORIGINAL41_RNA_DEPTH_RUN')
   else:
    t=src[src.pathway==path];ck(b.branch+' '+family+' '+path+' unique',len(t)==1);t=t.iloc[0];elig=bool(t.eligible)
    qcol='q_BH_sensitivity' if family=='SIX_FIXED' else 'q_BH_all' if 'q_BH_all' in t.index else 'q_BH_all41' if 'q_BH_all41' in t.index else 'FDR'
    lecol='leadingEdge' if 'leadingEdge' in t.index else 'leading_edge';covered=t['covered_n'] if 'covered_n' in t.index else t['size'];n=int(t['BH_family_planned_n']) if family=='SIX_FIXED' else int(src.pval.notna().sum())
    if family=='SIX_FIXED':srcpath=(F/'tables/sensitivity_all_planned.csv') if b.modality=='PROTEIN_BACKGROUND' else (S/'tables/ALL24_DEPTH_SIX_SET_RESULTS.csv') if b.phase=='depth' else (R/'results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1/tables/ALL24_SIX_SET_RESULTS.csv')
    elif b.modality=='PROTEIN_BACKGROUND':srcpath=P/'tables'/('TR_Tcm'+('_depth' if b.phase=='depth' else '')+'_all41.csv')
    else:srcpath=R/next(s['existing_main_program'] for s in spec if s['cohort']==b.cohort)
    row.update(status='EXISTING_TESTED' if elig else 'EXISTING_UNTESTABLE_COVERAGE',covered_n=covered,eligible=elig,NES=t.NES,P=t.pval,q=t[qcol],q_scope=f'EXISTING_{family}_BH_{n}_'+('PLANNED_INCLUDING_NA' if family=='SIX_FIXED' else 'ELIGIBLE_WITHIN_BRANCH'),BH_n=n,leading_edge=t[lecol],source=srcpath.relative_to(R).as_posix())
    ck(b.branch+' '+family+' '+path+' covered',int(covered)==len(set(gs)&set(rankmaps[b.branch]))) if family=='SIX_FIXED' else None
   programrows.append(row)
program=pd.DataFrame(programrows)
# LE observability is gene AND program availability, separate denominators by evidence layer.
lerows=[]
for a in members.itertuples():
 for family,path in [('ORIGINAL41','HALLMARK_INTERFERON_GAMMA_RESPONSE')]+[('SIX_FIXED',p) for p in sets if a.gene in sets[p]]:
  if family=='ORIGINAL41' and a.gene not in sets['gamma_full']:continue
  rr=program[(program.branch==a.branch)&(program.family==family)&(program.pathway==path)].iloc[0]
  eval_=bool(a.available and rr.eligible and rr.status=='EXISTING_TESTED');le=set(rr.leading_edge.split(';')) if isinstance(rr.leading_edge,str) else set()
  ck(a.branch+' '+family+' '+path+' LE '+a.gene,not (a.gene in le) or eval_)
  lerows.append(dict(branch=a.branch,cohort=a.cohort,phase=a.phase,modality=a.modality,family=family,pathway=path,gene=a.gene,member_in_rank=a.available,program_status=rr.status,evaluable=eval_,in_LE=(a.gene in le) if eval_ else pd.NA,LE_status='IN_LE' if eval_ and a.gene in le else 'NOT_IN_LE' if eval_ else 'MEMBER_NOT_IN_RANK' if not a.available else 'PROGRAM_NOT_TESTED',program_source=rr.source))
le=pd.DataFrame(lerows);freq=[]
for key,g in le.groupby(['modality','phase','family','pathway','gene'],sort=False):
 freq.append(dict(zip(['modality','phase','family','pathway','gene'],key),planned_branches=len(g),evaluable_branches=int(g.evaluable.sum()),LE_count=int(g.in_LE.fillna(False).astype(bool).sum()),denominator_note='RNA: max4 cohorts within one phase; protein:max1 same-cohort background; never pool baseline/depth/protein as independent repeats'))
freq=pd.DataFrame(freq)
directions=[]
for key,g in members.groupby(['modality','phase','gene'],sort=False):
 directions.append(dict(zip(['modality','phase','gene'],key),planned_branches=len(g),evaluable_branches=int(g.available.sum()),negative=int((g.direction=='negative').sum()),positive=int((g.direction=='positive').sum()),exact_zero=int((g.direction=='exact_zero').sum()),missing=int((~g.available).sum())))
# Existing patient deltas: only baseline measurements, no pretend conditional patient effects.
deltapaths={
 'GSE253903_RNA_baseline':'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/primary/patient_paired_logCPM_delta.csv',
 'GSE246315_RNA_baseline':'results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/GSE246315/patient_deltas.csv',
 'GSE314596_RNA_baseline':'results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/GSE314596/patient_deltas.csv',
 'GSE196943_RNA_baseline':'results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1/tables/patient_deltas_all_fit.csv',
 'GSE314596_PROTEIN_baseline':'results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/tables/TR_Tcm_patient_deltas.csv'}
delta=[];delta_summary=[];readiness=[]
for bid,pp in deltapaths.items():
 t=rd(R/pp).set_index('feature_id');patients=[c for c in t.columns if c not in ['definition25','symbol']];bm=members[members.branch==bid];ck(bid+' patients',len(patients)==int(branch[branch.branch==bid].patients.iloc[0]))
 shutil.copyfile(R/pp,W/'inputs'/('RAW_DELTA_'+bid+'.csv'))
 for a in bm.itertuples():
  ok=a.available and a.feature_id in t.index
  vals=t.loc[a.feature_id,patients].to_numpy(float) if ok else np.full(len(patients),np.nan)
  for pt,v in zip(patients,vals):delta.append(dict(branch=bid,cohort=a.cohort,modality=a.modality,gene=a.gene,feature_id=a.feature_id,patient_unit=pt,existing_delta_log2CPM=v,status='EXISTING_UNADJUSTED_PAIRED_DELTA' if ok else 'NOT_AVAILABLE_IN_COMPARABLE_NONDEFINITION_SCOPE',source=pp,scale='edgeR TMM log2CPM prior.count=2; AB minus CU; not conditional on D',user_focus=a.gene in focus))
  delta_summary.append(dict(branch=bid,gene=a.gene,n_patients_total=len(patients),n_available=int(np.isfinite(vals).sum()),negative=int((vals<0).sum()),positive=int((vals>0).sum()),exact_zero=int((vals==0).sum()),median=float(np.median(vals)) if ok else np.nan,q25=float(np.quantile(vals,.25)) if ok else np.nan,q75=float(np.quantile(vals,.75)) if ok else np.nan,source=pp,scope='Description of saved patient values only, no new normalization/test',user_focus=a.gene in focus))
 readiness.append(dict(branch=bid,available='EXISTING_UNADJUSTED_DELTA',source=pp,fields='feature_id plus patient columns; frozen source logCPM tables available',recommended_use='Copy existing AB-CU values; no new normalization'))
 readiness.append(dict(branch=bid.replace('_baseline','_depth'),available='NO_EXISTING_DEPTH_CONDITIONAL_PATIENT_DELTA',source=pp,recommended_use='Same unadjusted patient measurements may contextualize both models; do not duplicate as independent or adjusted effects',fields='Frozen design matrix, pseudobulk/library depth and fitted coefficient tables; no newly defined conditional patient estimand'))
protdepth=rd(P/'tables/TR_Tcm_depth_patient_deltas.csv');protbase=rd(P/'tables/TR_Tcm_patient_deltas.csv');ck('protein depth delta remains baseline',protdepth.equals(protbase))
# Record code-based scale evidence, not execute any of these scripts.
for pp in ['results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/HUMAN_GSE253903_patient_function_analysis_v1.R','results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/code/fullbackground_validation01.R','results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1/code/gse196943_mixed_ifn_model.R','results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/code/protein_background01_analysis.R']:reg(R/pp)
csv(members,'ALL224_MEMBERS_10_BRANCHES.csv');csv(members[members.user_focus],'FOCUS10_GENE_EVIDENCE.csv');csv(branch,'BRANCH_INVENTORY.csv');csv(program,'ALL41_AND_SIX_PROGRAMS_EXISTING.csv');csv(le,'LE_OBSERVABILITY_ALL_MEMBERS.csv');csv(freq,'LE_FREQUENCY_WITH_DENOMINATORS.csv');csv(freq[freq.gene.isin(focus)],'FOCUS10_LE_FREQUENCY.csv');csv(pd.DataFrame(directions),'DIRECTION_COUNTS_WITH_DENOMINATORS.csv');csv(pd.DataFrame(delta),'EXISTING_PATIENT_DELTA_LONG.csv');csv(pd.DataFrame(delta_summary),'PATIENT_DELTA_DESCRIPTIVE.csv');csv(pd.DataFrame(readiness),'PATIENT_DELTA_READINESS.csv')
context_names=['REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION','KEGG_PROTEASOME','PID_TCR_PATHWAY','PID_NFAT_TFPATHWAY','PID_AP1_PATHWAY','HALLMARK_TNFA_SIGNALING_VIA_NFKB','HALLMARK_IL2_STAT5_SIGNALING','PID_IL2_1PATHWAY','PID_IL2_STAT5_PATHWAY','CD8+.EM','CD8+.TRM','CD8+.cytotoxic','Central.memory','Effector.memory','NK-like.activating','Progenitor.exhausted']
csv(program[(program.family=='ORIGINAL41')&program.pathway.isin(context_names)],'ORIGINAL41_NAMED_CONTEXT.csv')
ck('all members2240',len(members)==2240 and not members[['branch','gene']].duplicated().any());ck('all program470',len(program)==470);ck('LE counts valid',(freq.LE_count<=freq.evaluable_branches).all());ck('all missing effects NA',members.loc[~members.available,['logFC','P','gene_q']].isna().all().all())
for k,v in sources.items():ck('source unchanged '+k,sha(R/k)==v['sha256'])
csv(pd.DataFrame(sources.values()),'SOURCE_MANIFEST.csv');csv(pd.DataFrame(checks),'QA_CHECKS.csv');put('receipts/INVENTORY_COMPLETE.json',dict(status='COMPLETE',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),members=len(members),branches=len(branch),program_rows=len(program),patient_rows=len(delta),source_files=len(sources),checks=len(checks),new_DE=0,new_GSEA=0,new_tests=0,new_normalization=0,new_depth=0,EF_read_or_write=0,blockers=[]))
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print('COMPLETE',len(members),len(program),len(delta),len(checks));print(pd.DataFrame(directions)[lambda d:d.gene.isin(focus)].to_string(index=False))
