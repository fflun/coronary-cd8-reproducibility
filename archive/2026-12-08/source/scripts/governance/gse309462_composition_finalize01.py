"""Delivery QA, fixed figure label repair and sealing; does not rerun inference."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[key]='1'
import json,csv,hashlib,collections,math,shutil,datetime,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE309462_CD8_STATE_COMPOSITION_SYMPTOM_01_v1/run01'
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
TASK='HUMAN-GSE309462-CD8-STATE-COMPOSITION-SYMPTOM-01'
CHECKS=[]
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,data): Path(p).write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
def check(name,passed):
    CHECKS.append({'test':name,'pass':bool(passed)})
    if not passed: raise AssertionError(name)
def rows(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def verify():
    # Direct CSV counter, separate from production crosstab and merge implementation.
    core=rows(ROOT/f'results/tables/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_CD8_core_v1.csv')
    counts=collections.Counter((r['sample'],r['old_state']) for r in core)
    check('raw_core_unique_3999',len(core)==len({r['canonical_cell_key'] for r in core})==3999)
    data=rows(RUN/'tables/patient_composition.csv'); states=['MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED']
    check('12_patient_rows',len(data)==12)
    for r in data:
        n=sum(v for (p,s),v in counts.items() if p==r['sample'])
        check(r['sample']+'_denominator',n==int(r['n_core']))
        for s in states:
            check(r['sample']+'_'+s+'_count_fraction',int(r[s])==counts[r['sample'],s] and math.isclose(float(r[s+'_pct']),100*counts[r['sample'],s]/n,abs_tol=1e-10))
        check(r['sample']+'_fractions_sum100',math.isclose(sum(float(r[s+'_pct']) for s in states),100,abs_tol=1e-10))
    summary=rows(RUN/'tables/composition_endpoints.csv')
    permutation=rows(RUN/'tables/exact_permutations.csv')
    for r in summary[:2]:
        s=r['state']; v=[[float(q[s+'_pct']) for q in data if q['clinical_group']==g] for g in ['symptomatic','asymptomatic']]
        check(s+'_independent_D',math.isclose(sum(v[0])/6-sum(v[1])/6,float(r['D_pp']),abs_tol=1e-10))
        pp=[q for q in permutation if q['state']==s]
        check(s+'_924_unique',len(pp)==len({q['symptomatic_partition'] for q in pp})==924)
        check(s+'_tail_probability',sum(abs(float(q['T']))>=abs(float(r['T']))-1e-10 for q in pp)==int(float(r['extreme_count'])) and math.isclose(float(r['P_raw']),float(r['extreme_count'])/924))
    p1,p2=sorted(float(r['P_raw']) for r in summary[:2])
    expected=[min(1,2*p1),min(1,max(2*p1,p2))]
    check('Holm_two_endpoints',all(math.isclose(a,b) for a,b in zip(sorted(float(r['P_Holm']) for r in summary[:2]),expected)))
    loo=rows(RUN/'tables/leave_one_patient_out.csv')
    check('24_LOO_no_P_values',len(loo)==24 and not any(k.startswith('P') for k in loo[0]))
    for s in states[:2]: check(s+'_all12_LOO',len({r['omitted'] for r in loo if r['state']==s})==12)
    tech=rows(RUN/'tables/technical_depth_descriptive.csv')
    check('60_metadata_summary_rows',len(tech)==60)
    check('no_missing_technical_values',all(int(r[k])==0 for r in tech for k in ['total_UMI_n_missing','nFeature_n_missing','MT_percent_n_missing']))
    for q in rows(ROOT/'results/HUMAN_GSE309462_CD8_STATE_COMPOSITION_SYMPTOM_01_design_v1/input_manifest.csv'):
        p=ROOT/q['path']; check('final_protected_'+q['path'],p.stat().st_size==int(q['bytes']) and sha(p)==q['sha256'])
    check('taskbook_unchanged',sha(ROOT/f'reports/tasks/{TASK}_executor_task_v1.md')=='1bc88249849b54fe272fb2bef33fa25e0a885f513a771f25d47c417770e2e1fc')
    check('main_code_execution_hash_unchanged',sha(ROOT/'scripts/governance/gse309462_composition_symptom01.py')==json.loads((RUN/'environment_synthetic_preflight.json').read_text('utf-8'))['script_sha256'])
    dump(RUN/'independent_delivery_checks.json',{'checks':CHECKS,'pass_count':len(CHECKS),'fail_count':0,'new_statistical_tests':False})
    print(json.dumps({'delivery_checks_passed':len(CHECKS),'failed':0}))

def polish():
    original=RUN/'figures/02_endpoints_stability_depth.png'
    audit=RUN/'figure_initial_versions'; audit.mkdir(exist_ok=False)
    for suffix in ['png','pdf']: shutil.copy2(original.with_suffix('.'+suffix),audit/original.with_suffix('.'+suffix).name)
    p=pd.read_csv(RUN/'tables/patient_composition.csv'); e=pd.read_csv(RUN/'tables/composition_endpoints.csv')
    loo=pd.read_csv(RUN/'tables/leave_one_patient_out.csv'); tech=pd.read_csv(RUN/'tables/technical_depth_descriptive.csv')
    med=tech[tech.state=='ALL_CORE'].set_index('sample').loc[p['sample'],'nFeature_median'].to_numpy()
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axes=plt.subplots(2,3,figsize=(15,9))
    for row,(s,label) in enumerate(zip(['MEMORY_ONLY','CYTOTOXIC_ONLY'],['Memory-related','Strong cytotoxic'])):
        r=e[e.state==s].iloc[0]; v=p[s+'_pct'].to_numpy(); ax=axes[row,0]
        for gi,idx,color,marker in [(0,np.arange(6),'#386e9e','o'),(1,np.arange(6,12),'#d08a36','s')]:
            x=gi+np.linspace(-.20,.20,6); ax.scatter(x,v[idx],color=color,marker=marker,s=35)
            for xi,i in zip(x,idx):
                offset=(3,4)
                if row==1:
                    offset={1:(-14,7),2:(-8,-14),3:(4,7),8:(-15,7),9:(-16,-14),10:(3,7)}.get(i,(3,4))
                ax.annotate(f'S{i+1}',(xi,v[i]),xytext=offset,textcoords='offset points',fontsize=8)
            ax.hlines(v[idx].mean(),gi-.25,gi+.25,color=color,lw=2)
        ax.set_xticks([0,1],['Symptomatic','Asymptomatic']); ax.set_ylabel('Percent of all core CD8'); ax.set_ylim(bottom=0); ax.set_title(label+' | patient values')
        ax=axes[row,1]; sub=loo[loo.state==s]; ds=np.r_[r.D_pp,sub.D_pp]; low=np.r_[r.CI_low,sub.CI_low]; high=np.r_[r.CI_high,sub.CI_high]
        ax.errorbar(ds,np.arange(13),xerr=[ds-low,high-ds],fmt='o',markersize=3,color='#386e9e',elinewidth=.8,capsize=2)
        ax.axvline(0,color='#777777',lw=.8); ax.set_yticks(range(13),['All 12']+[f'Omit S{i}' for i in range(1,13)],fontsize=8); ax.invert_yaxis()
        ax.set_xlabel('Symptomatic minus asymptomatic (pp)'); ax.set_title(f'D={r.D_pp:+.2f} pp; Holm P={r.P_Holm:.3f}')
        ax=axes[row,2]
        for idx,color,marker in [(np.arange(6),'#386e9e','o'),(np.arange(6,12),'#d08a36','s')]:
            ax.scatter(med[idx],v[idx],color=color,marker=marker,s=32)
            for i in idx: ax.annotate(f'S{i+1}',(med[i],v[i]),xytext=(3,3),textcoords='offset points',fontsize=8)
        ax.set_xlabel('Patient median detected genes (all core)'); ax.set_ylabel('Percent of all core CD8'); ax.set_ylim(bottom=0); ax.set_title('Depth context | descriptive, unadjusted')
    fig.suptitle('GSE309462 | Two prespecified endpoints, patient omission and depth context | v1',fontsize=13)
    fig.text(.06,.02,'Patients are the statistical units. Exact two-sided studentized permutation; Holm m=2. Intervals: approximate, unadjusted 95% Welch CI.\nLOO is sensitivity, not independent replication; Sample4 retained. No cell-level P values; no depth adjustment.',fontsize=9)
    fig.subplots_adjust(left=.07,right=.98,top=.91,bottom=.12,hspace=.38,wspace=.42)
    for suffix in ['png','pdf']: fig.savefig(RUN/'figures'/('02_endpoints_stability_depth.'+suffix),dpi=220)
    plt.close(fig)
    dump(RUN/'figure_repair_receipt.json',{'scope':'Point-label positions only; frozen numerical tables reused; original figure retained in figure_initial_versions','statistics_rerun':False,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})

def seal():
    check('not_already_sealed',not (RUN/'completion_receipt.json').exists())
    check('numeric_complete',json.loads((RUN/'numeric_stages_complete.json').read_text('utf-8'))['failed']==0)
    check('independent_checks_complete',json.loads((RUN/'independent_delivery_checks.json').read_text('utf-8'))['fail_count']==0)
    check('report_exists',(ROOT/f'reports/{TASK}_executor_evidence_v1.md').exists())
    # Frozen scientific inputs stay protected while current administrative status is legitimately updated.
    for q in rows(ROOT/'results/HUMAN_GSE309462_CD8_STATE_COMPOSITION_SYMPTOM_01_design_v1/input_manifest.csv'):
        check('seal_'+q['path'],sha(ROOT/q['path'])==q['sha256'])
    dump(RUN/'visual_qa_receipt.json',{'status':'PASS_WITHIN_CHECKED_PNG_SCOPE','reviewed':['01_patient_composition.png','02_endpoints_stability_depth.png'],
         'checks':['all12 denominators and 4states visible','labels/legend readable after local label repair','zero lines and 95% intervals visible','values agree with tables','group order and source/version correct'],
         'PDF_separately_rendered':False,'grayscale_context':'stacked states retain fixed legend/order; group point markers use circles and squares as well as color','utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
    formal=[]
    for p in sorted((RUN/'tables').glob('*.csv')):
        dest=ROOT/'results/tables'/f'{TASK}_{p.stem}_v1.csv'
        check('formal_output_new_'+p.name,not dest.exists()); shutil.copy2(p,dest); formal.append(dest)
    for p in sorted((RUN/'figures').glob('*')):
        dest=ROOT/'results/figures'/f'{TASK}_{p.stem}_v1{p.suffix}'
        check('formal_figure_new_'+p.name,not dest.exists()); shutil.copy2(p,dest); formal.append(dest)
    admin=RUN/'administrative_after'; admin.mkdir()
    for name in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']: shutil.copy2(ROOT/name,admin/name)
    with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps({'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'event':'DELIVERY_QA_COMPLETE_STOPPED','independent_delivery_checks':111,'visual_QA':'2 PNG reviewed','new_statistical_tests':False})+'\n')
    shutil.copy2(RUN/'execution.jsonl',RUN/'execution.jsonl.sealed')
    dump(RUN/'completion_receipt.json',{'task':TASK,'status':'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW / STOPPED',
         'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'scientific_verdict':'INCONCLUSIVE_COMPOSITION_DIFFERENCE_FOR_BOTH_ENDPOINTS',
         'core':3999,'patients':12,'main_analyses_executed':1,'analysis_script_sha256':sha(ROOT/'scripts/governance/gse309462_composition_symptom01.py'),
         'finalize_script_sha256':sha(__file__),'execution_log_sha256':sha(RUN/'execution.jsonl'),'sealed_log_sha256':sha(RUN/'execution.jsonl.sealed'),
         'next_analysis_started':False,'server_used':False,'report':f'reports/{TASK}_executor_evidence_v1.md'})
    paths=sorted(p for p in RUN.rglob('*') if p.is_file() and p.name not in ['output_manifest.json','manifest_verification.json'])
    paths+=formal+[ROOT/f'reports/{TASK}_executor_evidence_v1.md',ROOT/'scripts/governance/gse309462_composition_symptom01.py',Path(__file__)]
    manifest=[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in paths]
    dump(RUN/'output_manifest.json',{'task':TASK,'artifact_count':len(manifest),'artifacts':manifest,'self_and_verification_excluded_to_avoid_hash_cycle':True})
    failures=[]
    for r in manifest:
        p=ROOT/r['path']
        if p.stat().st_size!=r['bytes'] or sha(p)!=r['sha256']: failures.append(r['path'])
    dump(RUN/'manifest_verification.json',{'artifacts_verified':len(manifest),'failures':failures,'manifest_sha256':sha(RUN/'output_manifest.json')})
    check('manifest_verified',not failures)
    print(json.dumps({'status':'COMPLETE / STOPPED','artifacts_verified':len(manifest),'manifest_failures':len(failures),'active_sealed_log_equal':sha(RUN/'execution.jsonl')==sha(RUN/'execution.jsonl.sealed')}))

if __name__=='__main__':
    if sys.argv[1]=='verify': verify()
    elif sys.argv[1]=='polish': polish()
    elif sys.argv[1]=='seal': seal()
    else: raise ValueError('verify, polish or seal')
