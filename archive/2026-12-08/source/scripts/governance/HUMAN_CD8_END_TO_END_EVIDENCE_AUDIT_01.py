"""Read-only, deterministic audit of existing Human evidence; no scientific reanalysis.
Run from project root. Outputs are isolated from all audited versions.
"""
from pathlib import Path
import json, hashlib, shutil, datetime, concurrent.futures
import numpy as np
import pandas as pd

ROOT=Path.cwd(); T=ROOT/'results/tables'
TASK='HUMAN-CD8-END-TO-END-EVIDENCE-AUDIT-AND-RESULTS-INTEGRATION-01'
OUT=ROOT/'results/HUMAN_CD8_END_TO_END_EVIDENCE_AUDIT_AND_RESULTS_INTEGRATION_01_v1'
OUT.mkdir(exist_ok=True)
if not (OUT/'PROJECT_CURRENT.before.md').exists(): shutil.copy2(ROOT/'PROJECT_CURRENT.md',OUT/'PROJECT_CURRENT.before.md')
checks=[]
def save(d,name):
    pd.DataFrame(d).to_csv(T/(TASK+'_'+name+'_v1.csv'),index=False,encoding='utf-8-sig')
def check(name,ok,detail='',evidence=''):
    checks.append(dict(check=name,status='PASS' if bool(ok) else 'FAIL',detail=str(detail),evidence=evidence))
def read(prefix,suffix): return pd.read_csv(T/(prefix+'_'+suffix))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''): h.update(b)
    return h.hexdigest()
def bh(p):
    p=np.asarray(p,float);o=np.argsort(p,kind='stable');r=np.empty(len(p));r[o]=np.minimum(1,np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);return r
def boolcol(s): return s.astype(str).str.lower().eq('true')
B='HUMAN-GSE253903-CD8-ENTRY-STATE-01'
F='HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01'
I='HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01'
S='HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01'
M='HUMAN-GSE246315-MODULE-VALIDATION-01'
R='HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01'
P='HUMAN-GSE253903-RESTRICTED-PATHWAY-ANALYSIS-01'
Q='HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01'
V='HUMAN-ARTERY-SINGLECELL-DATASET-INVENTORY-ROLE-AUDIT-01'
W='HUMAN-GSE253903-PATHWAY-REVIEW-WRITING-01'

# Snapshot local manifests and their reachable local records; never load RDS.
manifests=[]
for pre in [B,F,I,M,R,P,Q,V,W]:
    manifests+=list(T.glob(pre+'*output_manifest*'))
manifests += [p for p in [T/'atlas_frozen_v1_manifest.csv',T/'atlas_CD8_metadata_gate01_reviewed_v1_manifest.csv',T/'atlas_CD8_metadata_gate01_orchestrator_freeze_v1.csv'] if p.exists()]
records=[]; paths=set()
def walk(obj):
    if isinstance(obj,list):
        for x in obj: yield from walk(x)
    elif isinstance(obj,dict):
        if any(k in obj for k in ['path','local_path','file']) and any(k in obj for k in ['sha256','sha256_after','md5']): yield obj
        else:
            for x in obj.values(): yield from walk(x)
for mf in manifests:
    paths.add(mf)
    rs=list(walk(json.loads(mf.read_text(encoding='utf-8-sig')))) if mf.suffix=='.json' else pd.read_csv(mf,keep_default_na=False).to_dict('records')
    for r in rs:
        raw=str(r.get('path',r.get('local_path',r.get('file',r.get('server_path',r.get('source_manifest',''))))));p=Path(raw)
        if not p.is_absolute():p=ROOT/p
        if not p.is_file() and raw and not Path(raw).is_absolute() and (mf.parent/raw).is_file():p=mf.parent/raw;raw=str(p.relative_to(ROOT))
        remote=raw.startswith('/home/') or raw.startswith('/root/')
        h=str(r.get('sha256',r.get('sha256_after',r.get('source_manifest_sha256',''))))
        rec=dict(manifest=str(mf.relative_to(ROOT)),path=raw,expected_bytes=r.get('bytes',r.get('size',r.get('size_bytes',''))),expected_sha256=h,canonical_md5=r.get('md5',''))
        if remote or p.suffix.lower()=='.rds':rec['status']='REMOTE_OR_RDS_CANONICAL_ONLY_NOT_REHASHED'
        elif not raw or not p.is_file():rec['status']='PATH_NOT_LOCAL_OR_NOT_PRESENT'
        else: paths.add(p);rec['status']='PENDING'
        records.append(rec)
# Include current authoritative CSV, reports, taskbooks, logs, figures and scripts.
for folder in ['reports','reports/tasks','results/tables','results/figures','scripts/atlas','scripts/governance','logs']:
    for p in (ROOT/folder).glob('*'):
        if not p.is_file() or TASK in p.name or p.suffix.lower()=='.rds':continue
        if any(k in p.name for k in ['GSE253903','GSE246315','GSE253903'.replace('-','_'),'HUMAN-ARTERY-SINGLECELL','ATLAS-FREEZE-01','UPSTREAM-PROVENANCE-REVIEW-01','CD8-METADATA-GATE-01','HUMAN-CD8-GRAPH-SEMANTICS','HUMAN-CD8-METHOD-EXPLANATION','atlas_CD8_metadata_gate01_reviewed_v1','atlas_frozen_v1','atlas_major_reviewed_v1','atlas_Tcell_reviewed_v1','atlas_CD8_entry_reviewed_v1','atlas_CD8_target01_cell_proposed_status']):paths.add(p)
paths.update([ROOT/'STATUS.md',ROOT/'PROJECT_CURRENT.md'])
def fingerprint(p):return str(p.resolve()),dict(path=str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else str(p),bytes=p.stat().st_size,sha256=sha(p))
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex: cache=dict(ex.map(fingerprint, sorted(paths)))
snapshot=list(cache.values());save(snapshot,'input_snapshot')
for r in records:
    if r['status']!='PENDING':continue
    p=Path(r['path']);p=p if p.is_absolute() else ROOT/p;a=cache[str(p.resolve())]
    r.update(actual_bytes=a['bytes'],actual_sha256=a['sha256'])
    h=r['expected_sha256'];size=r['expected_bytes']
    hashok=not h or h==a['sha256'];sizeok=size in ['',None] or int(float(size))==a['bytes']
    r['status']='MATCH' if hashok and sizeok else ('ADMIN_NAVIGATION_VERSION_CHANGED' if p.name in ['PROJECT_CURRENT.md','STATUS.md'] else 'MISMATCH_REQUIRES_REVIEW')
save(records,'manifest_verification')

meta=read(Q,'patient_mapping_reviewed_v1.csv');runs=read(Q,'technical_runs_audit.csv')
core=read(B,'CD8_core_reviewed_v1.csv');ext=read(B,'CD8_extended_reviewed_v1.csv');boundary=read(B,'CD8_boundary_reviewed_v1.csv')
ann=read(B,'PhaseB_cell_annotations_reviewed_v1.csv').set_index('cell_key')
scores=read(B,'PhaseCD_core_cell_scores_and_layers.csv.gz').set_index('cell_key')
side=read(I,'analysis_metadata_sidecar_v1.csv').set_index('cell_key')
elig=read(F,'cell_analysis_eligibility_v1.csv').set_index('cell_key')
design=read(F,'primary_library_design_v1.csv');end=read(S,'patient_endpoint_table_v2.csv')
check('253903_independent_key_chain',len(meta)==meta.patient_unit_id.nunique()==meta.gsm.nunique()==meta.biosample.nunique()==meta.technical_unit.nunique()==12)
check('253903_technical_runs_not_patients',len(runs)==runs.run_accession.nunique()==int(meta.n_sequencing_runs.sum())==27 and runs.experiment_accession.nunique()==12)
check('253903_run_bridge',set(runs.experiment_accession)==set(meta.technical_unit) and set(runs.library_name)==set(meta.gsm))
check('core_extended_boundary_counts',[len(core),len(ext),len(boundary)]==[2698,4088,617])
check('entry_unique_nested_disjoint',all(d.cell_key.is_unique for d in [core,ext,boundary]) and set(core.cell_key)<set(ext.cell_key) and not(set(ext.cell_key)&set(boundary.cell_key)))
check('five_stage_barcode_closure',all(set(d.index)==set(core.cell_key) and d.index.is_unique for d in [ann,scores,side,elig]))
check('frozen_state_join',all(np.array_equal(scores.cluster, d.loc[scores.index,'cluster']) for d in [ann,side,elig]))
check('gsm_patient_one_to_one_join',all(side.gsm.map(meta.set_index('gsm').patient_unit_id)==side.patient_unit_id))
check('seven_state_counts',scores.cluster.value_counts().sort_index().tolist()==[946,708,404,303,241,76,20])

# Re-evaluate ONLY frozen boolean rules on saved scores/thresholds, not recomputing any score.
th=read(B,'PhaseCD_prespecified_quantile_thresholds.csv').set_index(['gsm','field','quantile']).value
def threshold(field,q):return scores.gsm.map({g:th[g,field,q] for g in scores.gsm.unique()})
ep=read(B,'PhaseB_extended_canonical_cell_evidence.csv.gz').set_index('cell_key').loc[scores.index]
low=(ep.existing_logdata_GZMB<=threshold('existing_logdata_GZMB',.5)+1e-10)&(ep.existing_logdata_FGFBP2<=threshold('existing_logdata_FGFBP2',.5)+1e-10)
a=(scores.stem_like_candidate_score>=threshold('stem_like_candidate_score',.75)-1e-10)&(scores.score_memory_progenitor_associated>=threshold('score_memory_progenitor_associated',.75)-1e-10)&(scores.memory4_detected>=3)&boolcol(scores.TCF7_or_LEF1_detected)&low
b=(~a)&(scores.stem_like_candidate_score>=threshold('stem_like_candidate_score',.5)-1e-10)&(scores.score_memory_progenitor_associated>=threshold('score_memory_progenitor_associated',.5)-1e-10)&(scores.memory4_detected>=2)&boolcol(scores.TCF7_or_LEF1_detected)&(scores.terminal_two_gene_z<=threshold('terminal_two_gene_z',.5)+1e-10)
a &= scores.cluster.ne(6);b &= scores.cluster.ne(6)
check('frozen_rule_A90_B222',int(a.sum())==90 and int(b.sum())==222 and not(a&b).any(),'Saved rounded thresholds tolerance1e-10; no new score/cutoff')
check('rule_exact_membership',np.array_equal(a,side.loc[scores.index,'is_A']) and np.array_equal(b,side.loc[scores.index,'is_B']))
check('candidate_membership_downstream',all(np.array_equal(side[c],elig.loc[side.index,c]) for c in ['is_A','is_B','is_AB','is_C6']))
check('C6_never_candidate',not side.loc[side.cluster.eq(6),'is_AB'].any())
cnt=side.groupby('patient_unit_id').agg(n_core=('gsm','size'),n_A=('is_A','sum'),n_B=('is_B','sum'),n_AB=('is_AB','sum'))
check('endpoint_denominators_exact',all(np.array_equal(cnt.loc[end.patient_unit_id,c],end[c]) for c in ['n_core','n_A','n_B','n_AB']))
sel=elig[boolcol(elig.primary_C1)]
check('paired_cells_143_467',len(sel)==610 and int(sel.is_AB.sum())==143 and sel.patient_unit_id.nunique()==7 and sel.cluster.eq(1).all())
check('paired_reference_disjoint',not set(sel[sel.is_AB].index)&set(sel[~sel.is_AB].index))
check('design_14_paired_libraries',len(design)==14 and design.library_id.is_unique and design.groupby('patient_unit_id').candidate_status.nunique().eq(2).all())
g=sel.assign(candidate_status=np.where(sel.is_AB,'Candidate','Reference')).groupby(['patient_unit_id','candidate_status']).size()
check('design_counts_match_cells',all(int(g[r.patient_unit_id,r.candidate_status])==r.n_cells for r in design.itertuples()))
x=np.column_stack([np.ones(len(design)),pd.get_dummies(design.patient_unit_id,drop_first=True).astype(int),design.candidate_status.eq('Candidate').astype(int)])
check('paired_design_rank_8_df6',np.linalg.matrix_rank(x)==8 and x.shape==(14,8))
pb=read(F,'primary_raw_pseudobulk_14_libraries_v1.csv.gz')
libs=design.library_id.tolist();v=pb[libs].to_numpy()
check('fullgene_raw_pseudobulk_integrity',len(pb)==36601 and np.isfinite(v).all() and (v>=0).all() and (v==np.floor(v)).all())
check('pseudobulk_library_sums',np.array_equal(v.sum(axis=0),design.raw_library_counts))
pdrows=[]
for r in meta.itertuples():
 d=side[side.gsm==r.gsm];sd=sel[sel.gsm==r.gsm]
 pdrows.append(dict(patient_unit_id=r.patient_unit_id,gsm=r.gsm,symptom=r.symptom,n_runs=r.n_sequencing_runs,n_core=len(d),n_A=int(d.is_A.sum()),n_B=int(d.is_B.sum()),n_AB=int(d.is_AB.sum()),C1_AB=int(d.loc[d.cluster.eq(1),'is_AB'].sum()),primary_candidate=int(sd.is_AB.sum()),primary_reference=int((~sd.is_AB).sum()),primary_eligible=not sd.empty,exclusion='NONE' if not sd.empty else 'C1_minimum_candidate_reference_coverage_not_met',evidence=F+'_primary_library_design_v1.csv'))
save(pdrows,'patient_design_audit')

de=read(F,'primary_all_gene_effects_v1.csv');flt=read(F,'all_feature_filter_ledger_v1.csv');family=de[de.primary_family].copy();report=de[de.report_flag].copy();cons=read(F,'gene_patient_consistency_sensitivity_summary_v1.csv')
check('filter864_minus11_equals853',int(flt.filterByExpr_pass.sum())==864 and int((flt.filterByExpr_pass&flt.selection_or_previously_described).sum())==11 and len(family)==853)
check('family_unique_and_nondefinition',family.feature_id.is_unique and family.submitted_symbol.is_unique and not family.selection_or_previously_described.any())
check('DE_BH_from853_pvalues',np.max(abs(bh(family.PValue)-family.FDR))<1e-12)
check('report_rule_exact19',set(de.loc[de.primary_family&(de.FDR<.05)&(de.logFC.abs()>=.5),'feature_id'])==set(report.feature_id) and len(report)==19)
check('report_directions4up15down',int(report.logFC.gt(0).sum())==4 and int(report.logFC.lt(0).sum())==15)
cr=cons.set_index('feature_id').loc[report.feature_id]
check('19_LOO7_S1_direction',cr.LOO_sign_agree_n.eq(7).all() and boolcol(cr.S1_sign_agreement).all())
check('19_patient_direction_coverage',int(cr.patient_delta_same_sign_n.eq(7).sum())==9 and int(cr.patient_delta_same_sign_n.ge(6).sum())==18)
check('S1_significance_not_universal',int(cr.S1_FDR.lt(.05).sum())==15 and int((cr.S1_FDR.lt(.05)&cr.S1_logFC.abs().ge(.5)).sum())==14)
save(report,'report19_verified_values')
pr=read(S,'primary_result_v1.csv').iloc[0]
means=end.groupby('symptom').p_AB.mean();delta=(means.Symptomatic-means.Asymptomatic)*100
check('symptom_equal_patient_weight',abs(delta-pr.delta_pp)<1e-10 and end.groupby('symptom').size().eq(6).all())
check('symptom_permutation_report',pr.n_extreme==342 and pr.n_permutations==924 and abs(pr.p_perm-342/924)<1e-14)
check('symptom_CI_not_equivalence',pr.CI_low_pp<0<pr.CI_high_pp and 'Welch' in pr.CI_method)

pathsums=[]
for db,n,nall in [('Hallmark',28,50),('Reactome',268,1787),('GO_BP',893,7583)]:
 pp=T/(P+'_'+db+'_complete_enrichment_v1.csv')
 if not pp.exists():
    check('pathway_file_'+db,False,str(pp));continue
 d=pd.read_csv(pp);z=d[d.test_status.eq('TESTED')]
 check('pathway_coverage_'+db,len(d)==nall and len(z)==n)
 check('pathway_BH_'+db,np.max(abs(bh(z.nominal_p)-z.BH_FDR))<1e-12)
 pathsums.append(dict(database=db,all_sets=len(d),tested=len(z),significant=int(z.BH_FDR.lt(.05).sum()),status='EXISTING_RESULTS_RECHECKED'))
pg=read(P,'pathway_integrated_adjudication_v1.csv');hm=pg[pg.database.eq('Hallmark')&pg.BH_FDR.lt(.05)]
check('four_Hallmark_directions',len(hm)==4 and hm.LOO_same_direction_n.eq(7).all() and boolcol(hm.S1_same_direction).all())
check('only_MYC_depth_FDR',hm.loc[hm.S1_BH_FDR.lt(.05),'term'].tolist()==['HALLMARK_MYC_TARGETS_V1'])
neg=hm[hm.NES<0];check('negative_LE_overlap_GZMA',all('GZMA' in s.split(';') for s in neg.leading_edge_symbols))
check('complement_small_LE',int(hm.loc[hm.term.eq('HALLMARK_COMPLEMENT'),'leading_edge_n'].iloc[0])==6)
save(pathsums,'gene_pathway_family_audit');save(pg,'pathway_claim_values')

effects=read(M,'patient_effects_v1.csv');em=effects[effects.eligible]
ind=read(R,'new_reused_independence_v1.csv')
check('external_12_new_11_eligible',len(effects)==12 and effects.patient_unit.is_unique and len(em)==11)
check('external_main_cell_counts',int(em.naive_n.sum())==2685 and int(em.GZMK_EM_n.sum())==2168)
check('external_patient_direction',em.delta_naive_minus_GZMK.gt(0).all() and abs(em.delta_naive_minus_GZMK.mean()-1.862623)<1e-6)
check('external_public_GSM_distinct',not set(effects.gsm)&set(meta.gsm))
save(ind,'external_independence_audit')
cor=read('atlas_CD8_metadata_gate01_reviewed_v1','cell_metadata.csv')
target=read('atlas_CD8_target01','cell_proposed_status.csv')
check('coronary16323_127_473',len(cor)==cor.barcode.nunique()==16323 and cor.in_candidate127.sum()==127 and cor.in_supporting473.sum()==473 and not(cor.in_candidate127&cor.in_supporting473).any())
check('coronary_candidate_exact_status',set(cor.loc[cor.in_candidate127,'barcode'])==set(target.loc[target.proposed_status.eq('target_compatible_provisional_candidate'),'barcode']))
check('coronary_disjoint_from_carotid',not set(cor.barcode)&set(core.cell_key))
check('coronary_no218166',not cor.dataset.eq('GSE218166').any())
per=read(S,'primary_permutation_distribution_v1.csv')
check('existing_permutation_extreme_flags',len(per)==924 and per.at_least_as_extreme.sum()==342 and np.array_equal(per.at_least_as_extreme,per['T'].abs()>=abs(pr['T'])-1e-12))
definition=read(I,'selection_evidence_feature_inventory_v1.csv')
check('25definition_genes_disjoint853_19',len(definition)==25 and not set(definition.feature_ids)&set(family.feature_id) and not set(definition.gene)&set(report.submitted_symbol))
rankroot=ROOT/'results/HUMAN_GSE253903_RESTRICTED_PATHWAY_ANALYSIS_01_v1/run01'
rank=pd.read_csv(rankroot/'rank_main.csv')
rankcol='rank' if 'rank' in rank else 'rank_stat'
if rankcol not in rank: rankcol=next(c for c in rank if 'stat' in c)
check('853_rank_direct_frozen_DE',len(rank)==853 and set(rank.feature_id)==set(family.feature_id) and np.allclose(rank[rankcol],(np.sign(family.set_index('feature_id').loc[rank.feature_id,'logFC'])*np.sqrt(family.set_index('feature_id').loc[rank.feature_id,'F'])),atol=1e-12,rtol=1e-12))
stagecore=read(B,'PhaseB_cluster_decisions_reviewed_v1.csv')
save(stagecore,'core_sevenstate_audit')
den=[('study_total',21,'PAPER_REPORTED; not analysis N'),('public_unique_labels',18,'12 scRNA + 6 CITE; no additive modalities'),('unresolved_study_minus_public',3,'UNKNOWN; not assigned to an analysis'),('scRNA_patients',12,'12 GSM/12 libraries/27 technical runs'),('core_CD8_patients',side.patient_unit_id.nunique(),'2698 cells'),('AB_positive_patients',side.loc[side.is_AB,'patient_unit_id'].nunique(),'312 cells; source-relative rules'),('same_patient_state_reference_patients',side.loc[side.is_AB,'patient_unit_id'].nunique(),'Availability audit:312/312 with potential references; not all inference-eligible'),('symptom_analysis_patients',12,'6 symptomatic / 6 asymptomatic'),('paired_C1_patients',design.patient_unit_id.nunique(),'143 candidate /467 reference;14 libraries'),('each_LOO_patients',6,'7 deletions from same seven; not 42 independent patients')]
save([dict(denominator=k,n=n,meaning=meaning) for k,n,meaning in den],'GSE253903_denominators')
save(checks,'deterministic_checks')
(OUT/'audit_summary.json').write_text(json.dumps(dict(task=TASK,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),checks=pd.Series([x['status'] for x in checks]).value_counts().to_dict(),snapshot_files=len(snapshot),manifest_rows=len(records),manifest_status=pd.Series([x['status'] for x in records]).value_counts().to_dict(),libraries=design.to_dict('records'),candidate_by_patient=pdrows),ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(checks=pd.Series([x['status'] for x in checks]).value_counts().to_dict(),manifest_status=pd.Series([x['status'] for x in records]).value_counts().to_dict(),snapshot_files=len(snapshot)),ensure_ascii=False))
print('FAILED CHECKS', [x for x in checks if x['status']=='FAIL'])
print('MANIFEST ANOMALIES', [r for r in records if r['status'] not in ['MATCH','REMOTE_OR_RDS_CANONICAL_ONLY_NOT_REHASHED']][:30])
