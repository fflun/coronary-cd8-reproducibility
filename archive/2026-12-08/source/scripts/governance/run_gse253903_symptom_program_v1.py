"""Bounded task runner, integrity receipts, independent arithmetic QA and packaging."""
import csv, gzip, hashlib, itertools, json, math, os, statistics, subprocess, sys
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE253903-PATIENT-SYMPTOM-PROGRAM-01'
RUN=ROOT/'results/HUMAN_GSE253903_PATIENT_SYMPTOM_PROGRAM_01_v1/run01'
TABLES=ROOT/'results/tables'
R=Path('C:/Program Files/R/R-4.6.1/bin/Rscript.exe')
SCRIPT=ROOT/'scripts/atlas/HUMAN_GSE253903_PATIENT_SYMPTOM_PROGRAM_01_v1.R'
def now():return datetime.now(ZoneInfo('Asia/Hong_Kong')).isoformat()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def readj(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def savej(p,x):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2);f.write('\n')
def savecsv(p,rs):
    with p.open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
def event(stage,**kw):
    with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),stage=stage,**kw),ensure_ascii=False)+'\n')
def protected():
    freeze=readj(TABLES/f'{TASK}_design_freeze_v1.json')
    manifest=readj(TABLES/f'{TASK}_input_manifest_v1.json')
    controls=[freeze[k] for k in ('taskbook','input_manifest','design_eligibility','packaging_script')]
    return manifest['scientific_inputs']+controls
def integrity(label):
    data=[]
    for r in protected():
        p=ROOT/r['path'];h=sha(p);sz=p.stat().st_size
        data.append(dict(path=r['path'],expected_sha256=r['sha256'],actual_sha256=h,bytes=sz,passed=(h==r['sha256'] and sz==r['bytes'])))
    savecsv(RUN/f'input_{label}_integrity.csv',data)
    assert all(r['passed'] for r in data),'FROZEN_INPUT_CONFLICT'
    return data
def prepare():
    assert not RUN.exists(),'Existing run: inspect, never duplicate'
    RUN.mkdir(parents=True)
    for name in ('PROJECT_CURRENT.md','STATUS.md'):
        (RUN/f'{name}.before').write_bytes((ROOT/name).read_bytes())
    savej(RUN/'authorization.json',dict(time=now(),user_instruction='按冻结任务书执行颈动脉有症状与无症状患者的程序强弱比较，≥5主分析、≥3敏感性，复用已有分数，不改A/B候选；启动前检查代码和逻辑，完成后统一提交验收，不扩展分析。',design_taskbook_sha256=readj(TABLES/f'{TASK}_design_freeze_v1.json')['taskbook']['sha256'],cpu_workers=1,internal_threads=1,memory_budget_GB=2,no_remote=True))
    integrity('pre')
    savej(RUN/'prelaunch_code_review.json',dict(time=now(),script_sha256=sha(SCRIPT),checks={'finite_real_score_not_proportion':True,'effect_not_times100':True,'patient_median_equal_weight':True,'fixed_five_program_BH':True,'no_ge10_branch':True,'no_sensitivity_P_values':True,'no_rescore_no_RDS':True,'synthetic_preflight_before_analysis':True},status='STATIC_REVIEW_COMPLETE_SYNTHETIC_TESTS_REQUIRED'))
    event('PREPARE_COMPLETE',protected_files=26,analysis_started=False)
def run_r(mode):
    assert mode in ('environment','adapter','analysis','figures','figures_revision')
    tag=mode
    if (RUN/f'{mode}_return.json').exists():
        assert readj(RUN/f'{mode}_return.json')['exit_code']!=0,'Successful stage may not be repeated'
        assert mode=='analysis' and not (RUN/'numeric_complete.txt').exists() and not (TABLES/f'{TASK}_patient_program_summary_v1.csv').exists(),'Only documented pre-numeric input adapter repair may resume'
        tag=mode+'_resume01'
        if (RUN/f'{tag}_return.json').exists():
            assert readj(RUN/f'{tag}_return.json')['exit_code']!=0
            assert (RUN/'technical_repair_03.md').exists(),'Document the exact pre-numeric repair first'
            tag=mode+'_resume02'
        assert not (RUN/f'{tag}_return.json').exists(),'Inspect existing resume; never blind retry'
    if mode=='analysis':assert (RUN/'M0_environment_PASS.txt').exists()
    if mode in ('figures','figures_revision'):assert (RUN/'numeric_complete.txt').exists()
    # Parse the entire R source before any stage, without evaluating it.
    env=os.environ.copy()
    for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):env[k]='1'
    # ASCII relative arguments avoid Windows R command-line corruption of Chinese cwd.
    env['LANG']='C';env['LC_ALL']='C'
    pc=[str(R),'-e','parse(file=commandArgs(TRUE)[1]);cat("PARSE_OK\\n")',SCRIPT.relative_to(ROOT).as_posix()]
    parsed=subprocess.run(pc,cwd=ROOT,env=env,capture_output=True,text=True,encoding='utf-8',errors='replace')
    parse_log=RUN/f'{mode}_parse.log'
    if parse_log.exists():parse_log=RUN/f'{mode}_parse_{datetime.now().strftime("%H%M%S")}.log'
    parse_log.write_text(parsed.stdout+parsed.stderr,encoding='utf-8')
    event('PARSE_'+mode,exit_code=parsed.returncode,log=parse_log.name)
    assert parsed.returncode==0,'R_PARSE_FAILED'
    cmd=[str(R),SCRIPT.relative_to(ROOT).as_posix(),mode,'.',RUN.relative_to(ROOT).as_posix()]
    event('START_'+mode,command=cmd,script_sha256=sha(SCRIPT))
    with (RUN/f'{tag}.stdout.log').open('x',encoding='utf-8') as out,(RUN/f'{tag}.stderr.log').open('x',encoding='utf-8') as err:
        p=subprocess.run(cmd,cwd=ROOT,env=env,stdout=out,stderr=err)
    savej(RUN/f'{tag}_return.json',dict(time=now(),exit_code=p.returncode,command=cmd,script_sha256=sha(SCRIPT)))
    event('END_'+mode,exit_code=p.returncode)
    print((RUN/f'{tag}.stdout.log').read_text(encoding='utf-8'))
    print((RUN/f'{tag}.stderr.log').read_text(encoding='utf-8'))
    assert p.returncode==0,f'{mode}_FAILED_INSPECT_LOGS'

def qa():
    # Independent Python standard-library arithmetic on frozen per-cell scores.
    checks=[]
    def ck(name,ok,detail=''):
        checks.append(dict(check=name,passed=bool(ok),detail=detail))
        if not ok:raise AssertionError(name)
    def near(x,y):return math.isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-10)
    def output(n):return rows(TABLES/f'{TASK}_{n}_v1.csv')
    scorepath=TABLES/'HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_core_cell_scores_and_layers.csv.gz'
    with gzip.open(scorepath,'rt',encoding='utf-8-sig') as f:cells=list(csv.DictReader(f))
    pat=rows(TABLES/'HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_patient_endpoint_table_v2.csv')
    programs=['score_'+s for s in ['memory_progenitor_associated','effector_memory','cytotoxic','exhaustion_associated','cycling']]
    cand=[c for c in cells if c['exploratory_layer'] in ('A_strong_pattern_candidate','B_intermediate_pattern_candidate')]
    ck('raw_cell_count_and_unique',len(cells)==2698 and len({c['cell_key'] for c in cells})==2698)
    ck('raw_candidate_count',len(cand)==312)
    lookup={r['gsm']:r for r in pat};cov=output('patient_coverage')
    for r in cov:
        cs=[c for c in cand if c['gsm']==r['gsm']]
        ck('patient_count_'+r['patient'],len(cs)==int(r['n_AB']))
        ck('patient_depth_'+r['patient'],near(statistics.median(float(c['nCount']) for c in cs),r['candidate_median_nCount']) and near(statistics.median(float(c['nFeature']) for c in cs),r['candidate_median_nFeature']))
    med={}
    for r in pat:
        cc=[c for c in cand if c['gsm']==r['gsm']]
        if len(cc)>=3:
            for f in programs:med[r['author_sample_id'],f]=statistics.median(float(c[f]) for c in cc)
    for r in output('patient_program_summary'):
        if r['population']=='fixed_A_plus_B' and int(r['n_cells'])>=3:ck('median_'+r['patient']+'_'+r['program'],near(med[r['patient'],r['program']],r['value']))
        elif r['population']=='fixed_A_plus_B':ck('below3_NA_'+r['program'],r['value']=='NA')
        else:
            vv=[float(c[r['program']]) for c in cells if c['gsm']==r['gsm']]
            ck('allcore_median_'+r['patient']+'_'+r['program'],near(statistics.median(vv),r['value']))
    main=[r for r in pat if int(r['n_AB'])>=5];wide=[r for r in pat if int(r['n_AB'])>=3]
    def effect(rs,f):
        a=[med[r['author_sample_id'],f] for r in rs if r['symptom']=='Symptomatic'];b=[med[r['author_sample_id'],f] for r in rs if r['symptom']=='Asymptomatic']
        return statistics.mean(a)-statistics.mean(b)
    def stat(a,b):
        d=statistics.mean(a)-statistics.mean(b);v=statistics.variance(a)/len(a)+statistics.variance(b)/len(b)
        return d/math.sqrt(v) if v else (0 if d==0 else math.copysign(math.inf,d))
    pv=[];primary=output('primary_results')
    for r in primary:
        f=r['program'];v=[med[p['author_sample_id'],f] for p in main];ii=[i for i,p in enumerate(main) if p['symptom']=='Symptomatic'];obs=stat([v[i] for i in ii],[v[i] for i in range(9) if i not in ii]);ts=[]
        for combo in itertools.combinations(range(9),4):ts.append(stat([v[i] for i in combo],[v[i] for i in range(9) if i not in combo]))
        p=sum(abs(t)>=abs(obs)-1e-12*max(1,abs(obs)) for t in ts)/126
        ck('effect_T_P_'+f,near(effect(main,f),r['delta']) and near(obs,r['T']) and near(p,r['p']) and len(ts)==126)
        pv.append(p)
    order=sorted(range(5),key=lambda i:pv[i]);bh=[0]*5;last=1
    for rank in range(5,0,-1):
        i=order[rank-1];last=min(last,pv[i]*5/rank);bh[i]=last
    for i,r in enumerate(primary):ck('BH5_'+r['program'],near(bh[i],r['q_BH5']))
    for r in output('ge3_sensitivity'):ck('ge3_'+r['program'],near(effect(wide,r['program']),r['delta_ge3']))
    for r in output('leave_one_patient_out'):ck('LOO_'+r['program']+'_'+r['omitted_patient'],near(effect([p for p in main if p['author_sample_id']!=r['omitted_patient']],r['program']),r['delta']))
    ck('630_permutation_rows',len(output('permutation_allocations'))==630)
    ck('45_LOO_rows',len(output('leave_one_patient_out'))==45)
    ck('120_prior_summary_closure',len(output('prior_summary_closure'))==120 and all(r['pass']=='TRUE' for r in output('prior_summary_closure')))
    ck('STATUS_unchanged',sha(ROOT/'STATUS.md')==sha(RUN/'STATUS.md.before'))
    savecsv(TABLES/f'{TASK}_independent_arithmetic_qa_v1.csv',checks)
    event('INDEPENDENT_ARITHMETIC_QA',passed=len(checks),failed=0,scope='Python medians, counts, depth, effect, permutation, BH, ge3, LOO; not external scientific review')
    print(f'{len(checks)} independent arithmetic checks passed')

def finalize():
    assert (RUN/'visual_qa.json').exists()
    assert readj(RUN/'visual_qa.json')['passed']
    assert (ROOT/f'reports/{TASK}_executor_evidence_v1.md').exists()
    assert all(r['passed']=='True' for r in rows(TABLES/f'{TASK}_independent_arithmetic_qa_v1.csv'))
    integrity('post')
    assert sha(ROOT/'STATUS.md')==sha(RUN/'STATUS.md.before')
    savej(RUN/'completion_receipt.json',dict(time=now(),status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW / STOPPED',no_new_scores=True,no_membership_changes=True,no_ge10=True,no_remote=True,no_downstream=True,taskbook_sha256=readj(TABLES/f'{TASK}_design_freeze_v1.json')['taskbook']['sha256'],project_current_after_sha256=sha(ROOT/'PROJECT_CURRENT.md'),STATUS_unchanged=True))
    event('COMPLETE_STOPPED',next='Controller review only; no additional analysis authorized')
    (RUN/'execution.jsonl.sealed').write_bytes((RUN/'execution.jsonl').read_bytes())
    targets=set(RUN.rglob('*'))
    targets.update(p for p in TABLES.glob(f'{TASK}_*.csv') if 'design_eligibility' not in p.name)
    targets.update((ROOT/'results/figures').glob(f'{TASK}_*'))
    targets.add(ROOT/f'reports/{TASK}_executor_evidence_v1.md');targets.add(SCRIPT);targets.add(Path(__file__));targets.add(ROOT/'scripts/governance/gse253903_symptom_program_presentation_qa_v1.py')
    manifest=[]
    for p in sorted(targets):
        if p.is_file():manifest.append(dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
    savecsv(TABLES/f'{TASK}_output_manifest_v1.csv',manifest)
    print(f'Finalized {len(manifest)} artifacts; inputs unchanged.')

if __name__=='__main__':
    action=sys.argv[1]
    if action=='prepare':prepare()
    elif action in ('environment','adapter','analysis','figures','figures_revision'):run_r(action)
    elif action=='qa':qa()
    elif action=='finalize':finalize()
    else:raise ValueError(action)
