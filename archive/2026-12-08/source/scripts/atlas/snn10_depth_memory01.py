"""Frozen existing-score depth-range sensitivity, local/single-worker, no expression."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
import csv,json,hashlib,sys,math,statistics,subprocess,shutil,traceback
from pathlib import Path
from collections import defaultdict,Counter
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE314596-SNN10-DEPTH-MEMORY-COMPARISON-01'
B=ROOT/'results/HUMAN_GSE314596_SNN10_DEPTH_MEMORY_COMPARISON_01_v1/run01'
F=ROOT/f'reports/tasks/{TASK}_freeze_v1.json'
RS=ROOT/'scripts/atlas/snn10_depth_memory01_stats.R'
R=Path('C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe')
CEL=ROOT/'results/CD8_SNN10_EXISTING_CODETECTION_20261021'
OLD=ROOT/'results/HUMAN_GSE314596_SNN10_WITHIN_DONOR_FUNCTION_01_v1/run01/tables'
DEP=ROOT/'results/tables/SNN10_0_3_DEPTH_COVERAGE_20261021'
SCORE='score_memory_preserving_candidate'
checks=[]
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def log(event,**kw):
    with (B/'logs/execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),event=event,**kw),ensure_ascii=False)+'\n')
def ck(name,ok):
    checks.append(dict(check=name,passed=bool(ok)))
    if not ok:raise AssertionError(name)
def read(p,cols=None):
    with p.open(encoding='utf-8-sig',newline='') as f:
        it=csv.reader(f);head=next(it); use=cols or head;idx=[head.index(k) for k in use]
        return [dict(zip(use,[v[i] for i in idx])) for v in it]
def write(name,rows,folder='tables'):
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with (B/folder/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows([{k:('NA' if v is None else v) for k,v in row.items()} for row in rows])
def num(s):return None if s in ('','NA','NaN',None) else float(s)
def tf(s):return str(s).upper()=='TRUE'
def q(x,p):
    if not x:return None
    a=sorted(x);h=(len(a)-1)*p;i=math.floor(h);j=math.ceil(h)
    return a[i]+(a[j]-a[i])*(h-i)
def med(x):return statistics.median(x) if x else None
def summary(d):
    assert all(math.isfinite(x) for x in d)
    z=[x for x in d if x!=0];a=sorted(abs(x) for x in z)
    ranks={x:(a.index(x)+1+len(a)-a[::-1].index(x))/2 for x in set(a)}
    v=sum(ranks[abs(x)] for x in z if x>0);total=sum(ranks[abs(x)] for x in z)
    return dict(n=len(d),n_nonzero=len(z),positive=sum(x>0 for x in d),zero=sum(x==0 for x in d),negative=sum(x<0 for x in d),median_delta=med(d),q25=q(d,.25),q75=q(d,.75),V=v,rank_biserial=(2*v/total-1 if total else 0))
def signed_p(d):
    # QA of R's fixed normal approximation, not a second method for selecting P.
    z=[x for x in d if x!=0];n=len(z)
    if not n:return 1.
    ties=Counter(abs(x) for x in z)
    variance=n*(n+1)*(2*n+1)/24-sum(t**3-t for t in ties.values())/48
    centered=summary(d)['V']-n*(n+1)/4
    correction=0 if centered==0 else math.copysign(.5,centered)
    return math.erfc(abs((centered-correction)/math.sqrt(variance))/math.sqrt(2))
def inside(d,lohi):return all(lo<=d[k]<=hi for k,(lo,hi) in lohi.items())
def hashes():
    f=json.loads(F.read_text(encoding='utf-8')); rows=[]
    for a in [f['taskbook'],*f['scientific_and_method_inputs']]:
        p=ROOT/a['path'];ok=p.stat().st_size==a['bytes'] and sha(p)==a['sha256']
        rows.append(dict(**a,verified=ok));assert ok,a['path']
    rows.append(dict(path=str(F.relative_to(ROOT)),bytes=F.stat().st_size,sha256=sha(F),verified=True))
    return rows
def rr(mode):
    env=os.environ.copy();env.update(LC_ALL='C',LANG='C')
    cmd=[str(R),'--vanilla',str(RS.relative_to(ROOT)),mode,str(B.relative_to(ROOT))]
    start=now();p=subprocess.run(cmd,cwd=ROOT,env=env,capture_output=True,timeout=120)
    n=len(list((B/'logs').glob(f'R_{mode}_*.stdout')))+1
    (B/'logs'/f'R_{mode}_{n}.stdout').write_bytes(p.stdout);(B/'logs'/f'R_{mode}_{n}.stderr').write_bytes(p.stderr)
    log('R_'+mode,started=start,finished=now(),exit_code=p.returncode,command=cmd)
    if p.returncode:raise RuntimeError(p.stderr.decode(errors='replace'))
def preflight():
    assert not B.exists(),'Existing run: inspect instead of restarting'
    for sub in ['inputs','code','tables','figures','reports','logs','receipts','administrative_before']:(B/sub).mkdir(parents=True)
    log('USER_AUTHORIZED',scope='Frozen depth-memory task only; no diseases, other programs, expression or rescoring')
    for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,B/'administrative_before'/n)
    dump(B/'receipts/input_pre_integrity.json',hashes())
    for p in [F,ROOT/json.loads(F.read_text(encoding='utf-8'))['taskbook']['path']]:shutil.copy2(p,B/'inputs'/p.name)
    for p in [Path(__file__).resolve(),RS]:shutil.copy2(p,B/'code'/p.name)
    dump(B/'inputs/code_freeze.json',[dict(path=str(p.relative_to(ROOT)),sha256=sha(p)) for p in [Path(__file__).resolve(),RS]])
    ck('type7',q([0,10],.1)==1 and q([0,10],.9)==9 and q([], .5) is None)
    ck('closed_both_axes',inside({'x':1,'y':9},{'x':(1,2),'y':(8,9)}))
    ck('one_axis_outside',not inside({'x':1,'y':10},{'x':(1,2),'y':(8,9)}))
    ck('empty_intersection',not inside({'x':2},{'x':(3,1)}))
    ck('threshold_3_5',[(n>=5,n>=3) for n in [0,2,3,4,5]]==[(False,False),(False,False),(False,True),(False,True),(True,True)])
    ck('equal_donor_weight',med([1,2,9])==2)
    ck('reference_masks_separate',inside({'x':2},{'x':(1,3)}) and not inside({'x':2},{'x':(4,6)}))
    ck('LOO_fixed_set',all(len(set(range(6))-{x})==5 for x in range(6)))
    try: summary([1,float('nan')]); rejected=False
    except AssertionError:rejected=True
    ck('NA_not_zero',rejected and num('NA') is None and med([]) is None)
    ck('all_zero',summary([0,0])['rank_biserial']==0 and signed_p([0,0])==1)
    fixtures=[[-3,-2,-1,0,1,2,2,4],[0,0,0,0],[1,1,2,3,4],[-1,-1,-2,-3,-4]]
    rr('preflight')
    for i,row in enumerate(read(B/'receipts/synthetic_R.csv')):
        got=summary(fixtures[i])
        for k,v in got.items():ck(f'R_synthetic_{i}_{k}',math.isclose(v,float(row[k]),abs_tol=1e-13))
        ck(f'R_synthetic_{i}_p',math.isclose(signed_p(fixtures[i]),float(row['p']),abs_tol=1e-13))
    ck('png_rendered',(B/'receipts/synthetic_plot.png').stat().st_size>1000)
    write('preflight_checks.csv',checks,'receipts')
    dump(B/'receipts/preflight.json',dict(status='PASS',time=now(),checks=len(checks),python=sys.version,executable=sys.executable,R=str(R),base_R_only=True,resources='One local compute worker at a time; internal threads 1; memory budget 1GB; no server',real_expression_read=False,real_score_aggregation=False,locale='LC_ALL=C and LANG=C to avoid initial ambient C.UTF-8 startup warnings'))
    print('PREFLIGHT PASS:',len(checks))
def repair_preflight():
    assert (B/'receipts/science_started.json').exists()
    assert not list((B/'tables').iterdir()) and not list((B/'logs').glob('R_run_*'))
    assert not (B/'receipts/numeric_complete.json').exists()
    events=[json.loads(x) for x in (B/'logs/execution.jsonl').read_text(encoding='utf-8').splitlines()]
    assert events[-1]['event']=='ERROR' and events[-1]['detail']=='16323_unique_barcodes'
    assert hashes()==json.loads((B/'receipts/input_pre_integrity.json').read_text(encoding='utf-8'))
    oldcode=json.loads((B/'inputs/code_freeze.json').read_text())
    assert sha(RS)==next(x['sha256'] for x in oldcode if x['path'].endswith('.R'))
    # A scoped export is not the full parent atlas: test the corrected scope logic.
    def scope_ok(rs):return len(rs)==len(set(x[0] for x in rs)) and set(x[1] for x in rs)=={0,3,6,10,13}
    ck('subset_scope_synthetic',scope_ok([(str(i),g) for i,g in enumerate([0,3,6,10,13])]))
    ck('duplicate_subset_rejected',not scope_ok([('x',g) for g in [0,3,6,10,13]]))
    ck('missing_state_rejected',not scope_ok([('x',10)]))
    snap=B/'code/snn10_depth_memory01_repair_v1.py';assert not snap.exists()
    shutil.copy2(Path(__file__).resolve(),snap)
    dump(B/'inputs/code_repair_v1.json',[dict(path=str(p.relative_to(ROOT)),sha256=sha(p)) for p in [Path(__file__).resolve(),RS]])
    dump(B/'receipts/technical_repair.json',dict(time=now(),status='PASS',reason='Authorized CSV contains five-state subset (6240), not full parent atlas (16323). Correct scope assertions only; no numerical calculation had begun.',checks=checks,scientific_parameters_changed=False,R_unchanged=True))
    log('TECHNICAL_REPAIR_PREFLIGHT_PASS',checks=len(checks),old_error_preserved=True)
def run(resume=False):
    assert json.loads((B/'receipts/preflight.json').read_text())['status']=='PASS'
    if resume:
        assert json.loads((B/'receipts/technical_repair.json').read_text())['status']=='PASS'
        assert not list((B/'tables').iterdir()) and not list((B/'logs').glob('R_run_*'))
        assert not (B/'receipts/science_resumed.json').exists(),'Do not repeat resumed science'
    else:assert not (B/'receipts/science_started.json').exists(),'Do not repeat science'
    for x in json.loads((B/('inputs/code_repair_v1.json' if resume else 'inputs/code_freeze.json')).read_text()):assert sha(ROOT/x['path'])==x['sha256']
    hashes();dump(B/('receipts/science_resumed.json' if resume else 'receipts/science_started.json'),dict(time=now(),pid=os.getpid(),score=SCORE))
    log('SCIENCE_RESUME' if resume else 'SCIENCE_START',no_expression=True,no_new_score=True)
    freeze=json.loads(F.read_text(encoding='utf-8'))['parameters']
    bridge_rows=read(ROOT/'results/HUMAN_GSE314596_CLINICAL_01_v1/inputs/clinical.csv',['Seurat sampleID','Label','in_frozen_CD8','match_status'])
    bridge_rows=[r for r in bridge_rows if tf(r['in_frozen_CD8'])]
    bridge={r['Seurat sampleID']:r['Label'] for r in bridge_rows}
    ck('26_unique_author_bridge',len(bridge)==len(bridge_rows)==len(set(bridge.values()))==26 and all(r['match_status']=='EXACT_AUTHOR_SAMPLEID_MATCH' for r in bridge_rows))
    cols=['barcode','dataset','working_cluster','sample_id','sample_batch',SCORE,'nCount_RNA','nFeature_RNA']
    rows=read(CEL/'cell_evidence.csv',cols)
    ck('6240_unique_subset_barcodes',len(rows)==len({r['barcode'] for r in rows})==6240)
    ck('five_exported_states',Counter(r['working_cluster'] for r in rows)=={'SNN_WORK_0':2769,'SNN_WORK_3':1812,'SNN_WORK_6':1292,'SNN_WORK_10':245,'SNN_WORK_13':122})
    cells=defaultdict(list)
    ck('5634_source_CD8_in_scoped_export',sum(r['dataset']=='GSE314596' for r in rows)==5634)
    for r in rows:
        if r['dataset']!='GSE314596' or r['working_cluster'] not in ['SNN_WORK_10','SNN_WORK_0','SNN_WORK_3']:continue
        s=r['sample_id'];g=int(r['working_cluster'].split('_')[-1]);assert s in bridge and r['sample_batch']=='GSE314596_'+s
        d={k:float(r[k]) for k in [SCORE,'nCount_RNA','nFeature_RNA']};d['barcode']=r['barcode']
        assert all(math.isfinite(d[k]) for k in [SCORE,'nCount_RNA','nFeature_RNA']) and 0<=d[SCORE]<=1
        assert all(d[k]>0 and d[k].is_integer() for k in ['nCount_RNA','nFeature_RNA'])
        cells[s,g].append(d)
    ck('4291_frozen_target_reference_cells',{g:sum(len(cells[s,g]) for s in bridge) for g in [10,0,3]}=={10:240,0:2338,3:1713})
    ck('sample37_original107',len(cells['sample37',10])==107)
    cv=read(ROOT/'results/HUMAN_GSE314596_SNN10_CLINICAL_CONTEXT_01_v1/tables/eligibility_and_coverage.csv',['sample','patient','n10','n0','n3'])
    for r in cv:
        ck('original_count_bridge_'+r['sample'],r['patient']==bridge[r['sample']] and all(len(cells[r['sample'],g])==int(r['n'+str(g)]) for g in [10,0,3]))
    old=read(CEL/'by_sample_group.csv',['dataset','sample_batch','working_cluster','n',SCORE+'_median'])
    saved={(r['sample_batch'].removeprefix('GSE314596_'),int(r['working_cluster'].split('_')[-1])):r for r in old if r['dataset']=='GSE314596' and r['working_cluster'] in ['SNN_WORK_10','SNN_WORK_0','SNN_WORK_3']}
    for key,group in list(cells.items()):
        if group:ck('saved_original_median_'+str(key),len(group)==int(saved[key]['n']) and math.isclose(med([x[SCORE] for x in group]),float(saved[key][SCORE+'_median']),abs_tol=1e-13))
    oldpairs=read(OLD/'paired_program_values.csv');oldpairs={(r['sample'],int(r['reference'])):r for r in oldpairs if r['program']=='memory_preserving_candidate' and int(r['reference']) in [0,3]}
    cov=read(DEP/'donor_depth_coverage.csv');ck('52_unique_coverage',len(cov)==len({(r['sample'],r['reference']) for r in cov})==52)
    donor=[];reconcile=[];depth=[]
    for r in cov:
        s=r['sample'];ref=int(r['reference']);a=cells[s,10];b=cells[s,ref]
        assert r['patient']==bridge[s]
        bounds={k:(num(r[k+'_common_low']),num(r[k+'_common_high'])) for k in ['nCount_RNA','nFeature_RNA']}
        valid=all(lo is not None and hi is not None and lo<=hi for lo,hi in bounds.values())
        # Frozen bounds drive the masks; reconstructed bounds only verify identity.
        for k in bounds:
            expected=(max(q([x[k] for x in a],.1),q([x[k] for x in b],.1)),min(q([x[k] for x in a],.9),q([x[k] for x in b],.9))) if a and b else (None,None)
            ck(f'bound_{s}_{ref}_{k}',all(x is y if x is None or y is None else math.isclose(x,y,abs_tol=1e-8) for x,y in zip(expected,bounds[k])))
        aa=[x for x in a if inside(x,bounds)] if valid else [];bb=[x for x in b if inside(x,bounds)] if valid else []
        ck(f'coverage_{s}_{ref}',[len(a),len(b),len(aa),len(bb)]==[int(r[k]) for k in ['original_n10','original_nref','common_n10','common_nref']] and valid==tf(r['common_rectangle_exists']))
        e5=min(len(a),len(b),len(aa),len(bb))>=5;e3=min(len(a),len(b),len(aa),len(bb))>=3
        ck(f'eligibility_{s}_{ref}',e5==tf(r['common_ge5']) and e3==tf(r['common_ge3']))
        x=float(saved[s,10][SCORE+'_median']) if a else None;y=float(saved[s,ref][SCORE+'_median']) if b else None
        orig=x-y if x is not None and y is not None else None
        if orig is not None:
            oldp=oldpairs[s,ref];ck(f'prior_pair_{s}_{ref}',oldp['patient']==bridge[s] and math.isclose(orig,float(oldp['delta']),abs_tol=1e-13))
        xa=med([x[SCORE] for x in aa]) if e3 else None;yb=med([x[SCORE] for x in bb]) if e3 else None
        d=xa-yb if e3 else None
        donor.append(dict(sample=s,patient=bridge[s],reference=ref,original_n10=len(a),original_nref=len(b),common_n10=len(aa),common_nref=len(bb),eligible5=e5,eligible3=e3,original_score10=x,original_score_ref=y,original_delta=orig,common_score10=xa,common_score_ref=yb,common_delta=d,change_common_minus_original=d-orig if d is not None else None,status='EVALUABLE_GE5' if e5 else 'EVALUABLE_GE3_ONLY' if e3 else 'NA_INSUFFICIENT_COVERAGE',coverage_reason=r['reason']))
        reconcile.append(dict(**r,verified=True,common_missing_score10=sum(not math.isfinite(x[SCORE]) for x in aa),common_missing_score_ref=sum(not math.isfinite(x[SCORE]) for x in bb)))
        for layer,pair in [('original',[a,b]),('common',[aa,bb])]:
            for group,arr in zip([10,ref],pair):
                for k in ['nCount_RNA','nFeature_RNA']:
                    values=[x[k] for x in arr]
                    depth.append(dict(sample=s,patient=bridge[s],reference=ref,group=group,layer=layer,metric=k,n=len(arr),median=med(values),q25=q(values,.25),q75=q(values,.75),eligible5=e5,eligible3=e3,status='OBSERVED' if arr else 'NA_NO_CELLS'))
    for ref in [3,0]:
        for th,label in [(5,'primary'),(3,'sensitivity')]:
            selected=[r for r in donor if r['reference']==ref and r['eligible'+str(th)]]
            ck(f'fixed_donors_{ref}_{th}',sorted(r['sample'] for r in selected)==sorted(freeze[f'{label}_donors_vs{ref}']))
            ck(f'fixed_counts_{ref}_{th}',[sum(r['common_n10'] for r in selected),sum(r['common_nref'] for r in selected)]==freeze[f'{label}_cells_vs{ref}'])
    write('coverage_reconciliation.csv',reconcile);write('donor_memory_comparison.csv',donor);write('residual_depth_context.csv',depth)
    prior=[r for r in read(OLD/'primary_9_comparisons.csv') if r['program']=='memory_preserving_candidate' and int(r['reference']) in [0,3]]
    summaries=[];loo=[]
    for ref in [3,0]:
        p=next(r for r in prior if int(r['reference'])==ref)
        summaries.append(dict(reference=ref,threshold=5,layer='previous_14_donors',**{k:num(p[k]) for k in ['n','n_nonzero','positive','zero','negative','median_delta','q25','q75','V','rank_biserial']},p=num(p['holm_m9']),p_basis='CITED_PREVIOUS_HOLM_FAMILY9',samples='prior original eligible14'))
        for th in [5,3]:
            sel=[r for r in donor if r['reference']==ref and r['eligible'+str(th)]]
            for layer,field in [('same_donors_original','original_delta'),('common_depth','common_delta')]:
                summaries.append(dict(reference=ref,threshold=th,layer=layer,**summary([r[field] for r in sel]),p=None,p_basis='PENDING_SINGLE_PRIMARY_R_TEST' if ref==3 and th==5 and layer=='common_depth' else 'NO_TEST_DESCRIPTIVE',samples=';'.join(r['sample'] for r in sel)))
            if th==5:
                for removed in sel:
                    rem=[r['common_delta'] for r in sel if r['sample']!=removed['sample']]
                    loo.append(dict(reference=ref,removed_sample=removed['sample'],removed_patient=removed['patient'],**summary(rem),p=None,p_basis='NO_TEST_DESCRIPTIVE',sample37_omitted=removed['sample']=='sample37'))
    write('summary_three_layers.csv',summaries);write('leave_one_donor_out.csv',loo)
    write('python_checks.csv',checks,'receipts')
    log('AGGREGATION_COMPLETE',donor_rows=len(donor),LOO_rows=len(loo),no_other_program=True)
    rr('run')
    finalize(donor,summaries,loo)
def finalize(donor,summaries,loo):
    rtest=read(B/'tables/primary_R_test.csv')[0]
    main=[r['common_delta'] for r in donor if r['reference']==3 and r['eligible5']]
    ck('primary_R_P_independent_formula',math.isclose(float(rtest['p']),signed_p(main),abs_tol=1e-12))
    for r in summaries:
        if r['reference']==3 and r['threshold']==5 and r['layer']=='common_depth':r.update(p=float(rtest['p']),p_basis='NEW_NOMINAL_PAIRED_WILCOXON_EXPLORATORY')
    write('summary_three_layers.csv',summaries)
    post=hashes();pre=json.loads((B/'receipts/input_pre_integrity.json').read_text(encoding='utf-8'))
    ck('18_frozen_inputs_pre_post',post==pre)
    dump(B/'receipts/input_post_integrity.json',post);write('python_checks.csv',checks,'receipts')
    interpretation=[]
    for ref in [3,0]:
        m=next(r for r in summaries if r['reference']==ref and r['threshold']==5 and r['layer']=='common_depth')
        wide=next(r for r in summaries if r['reference']==ref and r['threshold']==3 and r['layer']=='common_depth')
        lr=[r['median_delta'] for r in loo if r['reference']==ref]
        vals=[m['median_delta'],wide['median_delta'],*lr];signs=[(v>0)-(v<0) for v in vals]
        interpretation.append(dict(reference=ref,main_median=m['median_delta'],main_positive=m['positive'],main_negative=m['negative'],main_n=m['n'],main_p=m['p'],wide_median=wide['median_delta'],wide_n=wide['n'],loo_min=min(lr),loo_max=max(lr),direction_preserved_all_prespecified=len(set(signs))==1 and signs[0]!=0,not_identity_or_disease_evidence=True))
    write('interpretation_matrix.csv',interpretation)
    dump(B/'receipts/numeric_complete.json',dict(status='NUMERIC_COMPLETE_PENDING_VISUAL_QA_AND_CONTROLLER_REVIEW',time=now(),python_checks=len(checks),R_checks=len(read(B/'receipts/R_independent_checks.csv')),frozen_inputs=len(post),no_expression=True,no_rescoring=True,new_P_tests=1,LOO_rows=len(loo),interpretation=interpretation))
    log('NUMERIC_COMPLETE',primary_p=float(rtest['p']));print(json.dumps(interpretation,ensure_ascii=False,indent=2))
def resume_qa():
    assert not (B/'receipts/numeric_complete.json').exists()
    assert not (B/'receipts/qa_resumed.json').exists()
    assert hashes()==json.loads((B/'receipts/input_pre_integrity.json').read_text(encoding='utf-8'))
    oldlogs=(B/'logs/R_run_1.stderr').read_text()
    assert 'count_' in oldlogs and 'ok is not TRUE' in oldlogs
    # Preserve the failed R-QA artifact and already-computed single primary test.
    snapshots=[]
    for p in [Path(__file__).resolve(),RS]:
        dest=B/'code'/(p.stem+'_repair_v2'+p.suffix);assert not dest.exists();shutil.copy2(p,dest)
        snapshots.append(dict(path=str(p.relative_to(ROOT)),sha256=sha(p)))
    dump(B/'inputs/code_repair_v2.json',snapshots)
    names=['coverage_reconciliation.csv','donor_memory_comparison.csv','residual_depth_context.csv','summary_three_layers.csv','leave_one_donor_out.csv','primary_R_test.csv']
    before={n:sha(B/'tables'/n) for n in names}
    # Test exact BOM handling on a synthetic header without touching real data.
    env=os.environ.copy();env.update(LC_ALL='C',LANG='C')
    cmd=[str(R),'--vanilla','-e',"p<-tempfile();writeBin(c(as.raw(c(239,187,191)),charToRaw('sample,x\\ns1,1\\n')),p);d<-read.csv(p,fileEncoding='UTF-8-BOM');stopifnot(identical(names(d),c('sample','x')),d$sample=='s1');cat('BOM_PREFLIGHT_PASS')"]
    p=subprocess.run(cmd,env=env,capture_output=True,timeout=30)
    (B/'logs/BOM_preflight.stdout').write_bytes(p.stdout);(B/'logs/BOM_preflight.stderr').write_bytes(p.stderr)
    assert p.returncode==0
    dump(B/'receipts/qa_resumed.json',dict(time=now(),reason='UTF-8 BOM on first CSV field under C locale; explicit UTF-8-BOM parser restores exact sample/barcode keys. Statistical result reused, not re-tested.',before_hashes=before,synthetic_BOM_preflight='PASS',science_changed=False))
    log('QA_RESUME',BOM_reader_fixed=True,primary_test_reused=True)
    rr('resume_qa')
    assert all(sha(B/'tables'/n)==h for n,h in before.items())
    def typed(name):
        ans=read(B/'tables'/name)
        for r in ans:
            for k,v in list(r.items()):
                if v=='NA':r[k]=None
                elif v in ('True','False'):r[k]=tf(v)
                else:
                    try:r[k]=float(v)
                    except ValueError:pass
        return ans
    checks.extend(read(B/'receipts/python_checks.csv'))
    finalize(typed('donor_memory_comparison.csv'),typed('summary_three_layers.csv'),typed('leave_one_donor_out.csv'))
if __name__=='__main__':
    try:
        {'preflight':preflight,'repair_preflight':repair_preflight,'run':run,'resume':lambda:run(True),'resume_qa':resume_qa}[sys.argv[1]]()
    except Exception as e:
        if (B/'logs').exists():
            log('ERROR',error=type(e).__name__,detail=str(e));(B/'logs'/f'error_{datetime.now().strftime("%H%M%S")}.txt').write_text(traceback.format_exc(),encoding='utf-8')
        raise
