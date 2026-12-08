"""Frozen-table support diagnostics only; no endpoint model or membership edits."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[k]='1'
import sys, json, hashlib, warnings, platform, shutil
from pathlib import Path
from datetime import datetime, timezone
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import linprog, OptimizeWarning

TASK='HUMAN-GSE253903-C1-COMMON-SUPPORT-IDENTIFIABILITY-01'
OUT=ROOT/'results/HUMAN_GSE253903_C1_COMMON_SUPPORT_IDENTIFIABILITY_01_v1'
T=ROOT/'results/tables'
BASE='HUMAN-GSE253903-CD8-ENTRY-STATE-01_'
PLAN=ROOT/'reports/tasks'/f'{TASK}_plan_v1.md'
INPUTS={
 'scores':T/(BASE+'PhaseCD_core_cell_scores_and_layers.csv.gz'),
 'eligibility':T/'HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_cell_analysis_eligibility_v1.csv',
 'old_denominators':T/'HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_six_patient_denominators_v1.csv',
 'programs':T/(BASE+'PhaseCD_program_feature_coverage.csv'),
 'panel':T/(BASE+'PhaseB_frozen_panel_definition.csv'),
 'marker_export':T/(BASE+'PhaseB_extended_canonical_cell_evidence.csv.gz'),
 'endpoints':T/'HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_fixed19_evidence_summary_v1a.csv',
 'original_scoring_code':ROOT/'scripts/atlas/HUMAN_GSE253903_PhaseCD_v1.py',
 'old_U_task':ROOT/'reports/tasks/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_executor_task_v1.md',
 'old_U_acceptance':ROOT/'reports/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_controller_acceptance_v1.md',
 'external_acceptance':ROOT/'reports/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_controller_acceptance_v1.md',
 'project_current':ROOT/'PROJECT_CURRENT.md','status':ROOT/'STATUS.md',
 'plan':PLAN,'script':Path(__file__).resolve()
}
ACT=['CD69','FOS','JUN','JUNB','DUSP1','NR4A1','NR4A2']
STATE=['score_memory_progenitor_associated','score_effector_memory','score_cytotoxic']
QUALITY=['ln1p_nCount','ln1p_nFeature']
LAYERS={'Q2':QUALITY,'QS5':QUALITY+STATE,'QSA6':QUALITY+STATE+['activation7_diagnostic']}
CHECKS=[]
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write_json(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def log(x):
    print(x,flush=True)
    with (OUT/'execution.log').open('a',encoding='utf-8') as f:f.write(now()+' '+x+'\n')
def check(name,ok,detail=''):
    CHECKS.append({'check':name,'pass':bool(ok),'detail':str(detail)})
    if not ok:raise RuntimeError(name+': '+str(detail))
def truth(s):return s.astype(str).str.upper().eq('TRUE')
def hull(x,V,scale):
    # Convex-combination LP; t is the minimum maximum scaled coordinate residual.
    v=V/scale; x=x/scale; n=len(v)
    A=np.vstack([np.column_stack([v.T,-np.ones(len(x))]),np.column_stack([-v.T,-np.ones(len(x))])])
    b=np.r_[x,-x]
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        r=linprog(np.r_[np.zeros(n),1.],A_ub=A,b_ub=b,
            A_eq=np.array([np.r_[np.ones(n),0.]]),b_eq=[1.],bounds=[(0,None)]*(n+1),
            method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9,'threads':1})
    unknown=[str(q.message) for q in w if not(isinstance(q.message,OptimizeWarning) and 'Unrecognized options' in str(q.message) and 'threads' in str(q.message))]
    if unknown:raise RuntimeError(';'.join(unknown))
    if not r.success:raise RuntimeError('LP status '+str(r.status)+' '+r.message)
    residual=float(np.max(np.abs(v.T@r.x[:n]-x)))
    if abs(r.x[:n].sum()-1)>1e-7 or r.x[:n].min() < -1e-8 or residual>r.x[-1]+1e-7:
        raise RuntimeError('invalid LP witness')
    return max(float(r.fun),residual),int(r.nit)

def preflight():
    triangle=np.array([[0.,0.],[1.,0.],[0.,1.]])
    for name,x,expected in [('inside',[.2,.2],True),('boundary',[.5,.5],True),('marginal_inside_joint_outside',[.9,.9],False),('outside',[2,2],False)]:
        d,_=hull(np.array(x),triangle,np.ones(2));check('synthetic_'+name,(d<=1e-7)==expected,d)
    d0,_=hull(np.array([.9,.9]),triangle,np.ones(2))
    d1,_=hull(np.array([.9,.9])*[10,3]+[5,-2],triangle*[10,3]+[5,-2],np.array([10,3]))
    check('synthetic_affine_scaling',abs(d0-d1)<1e-8)
    d2,_=hull(np.array([.9,.9]),triangle[::-1],np.ones(2));check('synthetic_reference_permutation',abs(d0-d2)<1e-8)
    d3,_=hull(np.array([.2,.2,0]),np.column_stack([triangle,np.zeros(3)]),np.ones(3));check('synthetic_constant_dimension',d3<=1e-7)
    d4,_=hull(np.array([.9,.9]),np.vstack([triangle,triangle]),np.ones(2));check('synthetic_duplicate_points',abs(d4-d0)<1e-8)
    d5,_=hull(np.array([0.,1.]),np.array([[0.,0.]]),np.ones(2));check('synthetic_single_point',abs(d5-1)<1e-8)
    write_json(OUT/'environment_preflight.json',{'time_utc':now(),'python':sys.version,'executable':sys.executable,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'private_library':str(scipy.__file__),'workers':1,'internal_threads':1,'scipy_threads_forwarding_warning':'Known wrapper message; threads=1 explicitly forwarded to HiGHS. Other warnings are errors.','synthetic_checks':CHECKS.copy(),'real_data_read':False})

def run():
    if OUT.exists():raise RuntimeError('No overwrite: output directory exists')
    OUT.mkdir(parents=True)
    log('START support feasibility only; no endpoint expression/model')
    log('Prior discovery: default Python lacked scipy; reused existing private scipy, no install. Old coronary result was mistakenly returned after context compaction; not counted as this task.')
    records=[]
    for name,p in INPUTS.items():
        check('input_exists_'+name,p.is_file())
        records.append(dict(name=name,path=str(p),bytes=p.stat().st_size,sha256=sha(p)))
    write_json(OUT/'design_and_input_freeze.json',{'frozen_utc':now(),'task':TASK,'scope':'FEASIBILITY_ONLY_NO_ENDPOINT_EFFECTS','layers':LAYERS,'tolerance':1e-7,'activation_markers':ACT,'inputs':records})
    shutil.copy2(PLAN,OUT/'plan_snapshot.md')
    shutil.copy2(INPUTS['project_current'],OUT/'PROJECT_CURRENT.before.md')
    shutil.copy2(INPUTS['status'],OUT/'STATUS.before.md')
    preflight()
    log('Synthetic preflight PASS; now read only frozen small exports')
    endpoints=pd.read_csv(INPUTS['endpoints'],usecols=['gene']).gene.tolist()
    check('19_unique_endpoints',len(endpoints)==len(set(endpoints))==19)
    programs=pd.read_csv(INPUTS['programs'])
    panel=pd.read_csv(INPUTS['panel'])
    check('activation_panel_exact',set(panel.loc[panel.program.eq('activation_stress'),'gene'])==set(ACT))
    audit=[]
    for _,r in programs.iterrows():
        for g in r.genes.split(';'):audit.append(dict(program=r.program,gene=g,is_endpoint=g in endpoints,origin='existing_score'))
    audit += [dict(program='activation7_diagnostic',gene=g,is_endpoint=g in endpoints,origin='existing_PhaseB_panel_new_diagnostic_mean_z') for g in ACT]
    audit=pd.DataFrame(audit);check('no_endpoint_in_any_program',not audit.is_endpoint.any());audit.to_csv(OUT/'endpoint_isolation_audit.csv',index=False)
    s=pd.read_csv(INPUTS['scores'],keep_default_na=False).set_index('cell_key',drop=False)
    e=pd.read_csv(INPUTS['eligibility'],keep_default_na=False).set_index('cell_key',drop=False)
    check('2698_unique_closure',len(s)==len(e)==2698 and s.index.is_unique and e.index.is_unique and set(s.index)==set(e.index))
    s=s.loc[e.index]
    for col in ['gsm','cluster','exploratory_layer','nCount','nFeature']:
        check('metadata_same_'+col,np.array_equal(s[col].to_numpy(),e[col].to_numpy()))
    marker_cols=['existing_logdata_'+g for g in ACT]
    m=pd.read_csv(INPUTS['marker_export'],usecols=['cell_key','gsm']+marker_cols).set_index('cell_key')
    check('marker_export_closure',len(m)==4088 and m.index.is_unique and set(e.index)<=set(m.index))
    m=m.loc[e.index];check('marker_export_source',np.array_equal(m.gsm,e.gsm))
    a=m[marker_cols].astype(float);mu=a.mean();sd=a.std(ddof=1)
    check('activation_finite_and_nonzero_sd',np.isfinite(a.to_numpy()).all() and (sd>0).all())
    pd.DataFrame({'gene':ACT,'core_mean':mu.values,'core_sd_ddof1':sd.values}).to_csv(OUT/'activation7_diagnostic_baseline.csv',index=False)
    s['activation7_diagnostic']=((a-mu)/sd).mean(axis=1)
    check('activation_zero_global_mean',abs(s.activation7_diagnostic.mean())<1e-10)
    selected=truth(e.primary_AB_U)
    d=e.loc[selected,['cell_key','gsm','patient_unit_id','cluster','exploratory_layer','is_AB','analysis_group','nCount','nFeature','S_depth_eligible']].copy()
    d['group']=np.where(truth(d.is_AB),'AB','U')
    for col in STATE+['score_exhaustion_associated','score_cycling','activation7_diagnostic']:
        d[col]=s.loc[d.index,col].astype(float)
    d['ln1p_nCount']=np.log1p(d.nCount.astype(float));d['ln1p_nFeature']=np.log1p(d.nFeature.astype(float))
    check('six_patient_136_237_C1',len(d)==373 and d.patient_unit_id.nunique()==6 and d.group.eq('AB').sum()==136 and d.group.eq('U').sum()==237 and d.cluster.astype(int).eq(1).all())
    check('U_frozen_role',d.loc[d.group.eq('U'),'exploratory_layer'].str.startswith('U_').all())
    check('all_covariates_finite',np.isfinite(d[LAYERS['QSA6']].to_numpy()).all())
    old=pd.read_csv(INPUTS['old_denominators']).set_index('patient_unit_id')
    expected_patients=set(old.index);check('six_patient_ids_exact',set(d.patient_unit_id)==expected_patients)
    cellrows=[];distrows=[];rankrows=[];corrrows=[];counts=[]
    for patient,v in d.groupby('patient_unit_id',sort=True):
        check('frozen_n_'+patient,int(v.group.eq('AB').sum())==int(old.loc[patient,'AB']) and int(v.group.eq('U').sum())==int(old.loc[patient,'U']))
        log('Diagnose '+patient+'; no endpoint expression')
        for col in LAYERS['QSA6']:
            av=v.loc[v.group.eq('AB'),col].to_numpy();uv=v.loc[v.group.eq('U'),col].to_numpy()
            denom=np.sqrt((np.var(av,ddof=1)+np.var(uv,ddof=1))/2)
            smd=(av.mean()-uv.mean())/denom if denom>0 else None
            distrows.append(dict(patient=patient,covariate=col,AB_n=len(av),U_n=len(uv),AB_min=float(av.min()),AB_median=float(np.median(av)),AB_max=float(av.max()),U_min=float(uv.min()),U_median=float(np.median(uv)),U_max=float(uv.max()),SMD=smd))
        for layer,cols in LAYERS.items():
            X=v[cols].to_numpy(float);scale=np.std(X,axis=0,ddof=1);scale=np.where(scale>0,scale,1.)
            center=np.mean(X,axis=0);Z=(X-center)/scale
            rank=int(np.linalg.matrix_rank(Z));design=np.column_stack([np.ones(len(v)),v.group.eq('AB').astype(float),Z])
            rankrows.append(dict(patient=patient,layer=layer,dimensions=len(cols),covariate_rank=rank,design_columns=design.shape[1],design_rank=int(np.linalg.matrix_rank(design)),condition_number=float(np.linalg.cond(design))))
            corr=pd.DataFrame(Z,columns=cols).corr()
            for i,c1 in enumerate(cols):
                for c2 in cols[i+1:]:corrrows.append(dict(patient=patient,layer=layer,covariate1=c1,covariate2=c2,correlation=corr.loc[c1,c2]))
            rows=[]
            for pos,(_,r) in enumerate(v.iterrows()):
                opp=v.group.ne(r['group']).to_numpy();V=Z[opp];x=Z[pos]
                marginal=bool(np.all(x>=V.min(axis=0)-1e-7) and np.all(x<=V.max(axis=0)+1e-7))
                distance,nit=hull(x,V,np.ones(len(cols)))
                joint=distance<=1e-7
                check('joint_subset_marginal_'+layer+'_'+r.cell_key,not joint or marginal)
                rows.append(dict(cell_key=r.cell_key,patient=patient,group=r['group'],layer=layer,marginal_range_inside=marginal,joint_convex_hull_inside=joint,minimum_scaled_Linf_residual=distance,lp_iterations=nit,opposite_group_n=int(opp.sum()),frozen_membership_changed=False))
            cellrows.extend(rows)
            q=pd.DataFrame(rows)
            row=dict(patient=patient,layer=layer,AB=int(v.group.eq('AB').sum()),U=int(v.group.eq('U').sum()))
            for g in ['AB','U']:
                qq=q.loc[q.group.eq(g)]
                row[g+'_marginal']=int(qq.marginal_range_inside.sum());row[g+'_joint']=int(qq.joint_convex_hull_inside.sum())
                row[g+'_residual_median']=float(qq.minimum_scaled_Linf_residual.median())
            row['operational_5_10_both_directions']=row['AB_joint']>=5 and row['U_joint']>=10
            counts.append(row)
    c=pd.DataFrame(counts);cells=pd.DataFrame(cellrows)
    q2=c[c.layer.eq('Q2')].set_index('patient')
    for p in expected_patients:
        check('reproduce_old_AB_quality_marginal_'+p,int(q2.loc[p,'AB_marginal'])==int(old.loc[p,'S_depth_AB']))
    check('1119_cell_layer_rows',len(cells)==373*3 and not cells.duplicated(['cell_key','layer']).any())
    for k in ['AB','U']:
        pivot=c.pivot(index='patient',columns='layer',values=k+'_joint')
        check('nested_diagnostic_support_'+k,((pivot.Q2>=pivot.QS5)&(pivot.QS5>=pivot.QSA6)).all())
    # Existing fields are descriptive only; no fitting or candidate rule recomputation.
    d.to_csv(OUT/'fixed_cell_covariates.csv',index=False)
    cells.to_csv(OUT/'cell_support_diagnostics.csv',index=False)
    c.to_csv(OUT/'patient_support_summary.csv',index=False)
    pd.DataFrame(distrows).to_csv(OUT/'patient_covariate_distribution.csv',index=False)
    pd.DataFrame(rankrows).to_csv(OUT/'patient_covariate_rank.csv',index=False)
    pd.DataFrame(corrrows).to_csv(OUT/'patient_covariate_correlations.csv',index=False)
    final=c[c.layer.eq('QSA6')];eligible=int(final.operational_5_10_both_directions.sum())
    conclusion='COUNTS_SCREEN_PASSED_ONLY' if eligible==6 else 'LIMITED_EMPIRICAL_JOINT_SUPPORT / NO_CONDITIONAL_ENDPOINT_MODEL'
    receipt={'task':TASK,'completed_utc':now(),'status':conclusion,'patients':6,'AB':136,'U':237,'QSA6_AB_empirical_hull':int(final.AB_joint.sum()),'QSA6_U_empirical_hull':int(final.U_joint.sum()),'QSA6_patients_meeting_5_10':eligible,'no_endpoint_model':True,'no_endpoint_expression_read':True,'no_candidate_change':True,'no_manuscript_change':True,'no_external_reanalysis':True,'activation_score':'new fixed seven-marker diagnostic using existing normalized small export; not a new identity score','population_positivity_not_tested':True,'full_definition_conditional_identification':'Candidate status is determined by full selection rule; no separate label effect identifiable at fixed complete rule.'}
    write_json(OUT/'feasibility_receipt.json',receipt)
    post=[]
    for r in records:
        p=Path(r['path']);same=p.stat().st_size==r['bytes'] and sha(p)==r['sha256'];check('post_integrity_'+r['name'],same)
        post.append(dict(**r,post_sha256=sha(p),pre_post_same=same))
    pd.DataFrame(post).to_csv(OUT/'input_pre_post_integrity.csv',index=False)
    pd.DataFrame(CHECKS).to_csv(OUT/'qc_checks.csv',index=False)
    # A read-only companion notebook: displays saved outputs, never re-runs scientific steps.
    nb={'nbformat':4,'nbformat_minor':5,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}},'cells':[
        {'cell_type':'markdown','metadata':{},'source':['# Common-support feasibility (read-only results)\n','Exact implementation: scripts/governance/HUMAN_GSE253903_C1_COMMON_SUPPORT_IDENTIFIABILITY_01.py.\n','No endpoint DE, no causal interpretation; support counts are empirical diagnostics.']},
        {'cell_type':'code','execution_count':None,'metadata':{},'outputs':[],'source':['from pathlib import Path\n','import pandas as pd, json\n',f'root=Path({str(OUT)!r})\n','display(pd.read_csv(root/"patient_support_summary.csv"))\n','display(pd.read_csv(root/"patient_covariate_rank.csv"))\n','print((root/"feasibility_receipt.json").read_text(encoding="utf-8"))']}]}
    write_json(OUT/'read_only_support_review.ipynb',nb)
    log('COMPLETE '+conclusion+'; diagnostics only, stopped')
    shutil.copy2(OUT/'execution.log',OUT/'execution.log.sealed')
    artifacts=[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.iterdir()) if p.is_file()]
    pd.DataFrame(artifacts).to_csv(OUT/'output_manifest.csv',index=False)
    print(json.dumps(receipt,ensure_ascii=False))

if __name__=='__main__':
    try:run()
    except Exception as exc:
        if OUT.exists():
            log('TECHNICAL_RETURN '+repr(exc));write_json(OUT/'failure.json',{'time':now(),'error':repr(exc),'no_endpoint_model':True})
            pd.DataFrame(CHECKS).to_csv(OUT/'qc_checks.csv',index=False)
        raise
