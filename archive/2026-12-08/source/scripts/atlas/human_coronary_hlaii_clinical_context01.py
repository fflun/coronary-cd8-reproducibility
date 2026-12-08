"""Limited reuse of sealed unit summaries; no expression/model/scoring access."""
import argparse, csv, hashlib, json, math, platform, shutil, statistics as st, sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-CORONARY-HLAII-CLINICAL-CONTEXT-01'
RUN = ROOT / 'results/HUMAN_CORONARY_HLAII_CLINICAL_CONTEXT_01_v1'
PREFIX = TASK + '_v1_'
T = ROOT / 'results/tables'
OLD = ROOT / 'results/HUMAN_GSE314596_ICM_NICM_STATE_COMPARISON_01_v1/run01'
META = OLD / 'tables/independence_receipt_before_outcomes.csv'
GENE = T / 'HUMAN-CORONARY-HLAII-GENE-SUPPORT-01_v1_unit_gene_evidence.csv'
PROG = T / 'HUMAN-CORONARY-HLAII-GENE-SUPPORT-01_v1_existing_program_unit.csv'
QUALITY = T / 'HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01_v1_unit_sensitivity.csv'
PAIRS = T / 'HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01_v1_frozen_quality_pairs.csv'
PLAN = ROOT / 'reports/tasks' / (TASK + '_plan_v1.md')
HLA = ['HLA-DRA', 'HLA-DRB1', 'HLA-DPA1', 'HLA-DPB1']
GENES = HLA + ['IFNG', 'CD69', 'DUSP4', 'TNFRSF9']
outputs, checks = [], []

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
    with p.open(encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f))
def num(x):
    if str(x).strip().lower() in ('', 'na', 'nan', 'none'): return None
    v = float(x)
    assert math.isfinite(v)
    return v
def truth(x): return str(x).lower() == 'true'
def sign(x): return 0 if abs(x) < 1e-12 else (1 if x > 0 else -1)
def mean(x): return st.mean(x) if x else None
def check(name, condition, detail=''):
    checks.append(dict(check=name, status='PASS' if condition else 'FAIL', detail=detail))
    if not condition: raise AssertionError(name + ': ' + str(detail))
def savejson(p, value):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding='utf-8')
    outputs.append(p)
def savecsv(suffix, rr):
    p = T / (PREFIX + suffix + '.csv')
    assert rr
    with p.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rr[0])); w.writeheader()
        w.writerows({k: 'NA' if v is None else v for k,v in r.items()} for r in rr)
    outputs.append(p)
    return p
def aggregate(rr, collapse=False):
    groups = defaultdict(list)
    for r in rr:
        block = 'HYPOTHETICAL_37_47' if collapse and r['unit'] in ('sample37','sample47') else r['unit']
        groups[(r['group'],block)].append(r)
    out = []
    for (g,b), rs in groups.items():
        out.append(dict(group=g, block=b, value0=mean([r['value0'] for r in rs]),
                        value8=mean([r['value8'] for r in rs]), delta=mean([r['delta_8_minus_0'] for r in rs])))
    return out
def effect(rr, collapse=False):
    agg = aggregate(rr, collapse)
    a = [r['delta'] for r in agg if r['group']=='ICM']
    b = [r['delta'] for r in agg if r['group']=='NICM']
    return mean(a)-mean(b) if a and b else None
def preflight():
    assert num('NA') is None and num('0') == 0
    assert math.isclose((3/10-1/10)*100,20)
    z = [dict(unit='a',group='ICM',value0=0,value8=2,delta_8_minus_0=2),
         dict(unit='b',group='ICM',value0=0,value8=4,delta_8_minus_0=4),
         dict(unit='c',group='NICM',value0=0,value8=1,delta_8_minus_0=1)]
    assert effect(z)==2 and effect(z[1:])==3
    assert effect(z[:2]) is None
    z[0]['unit']='sample37'; z[1]['unit']='sample47'
    assert effect(z,True)==2 and len(aggregate(z,True))==2
    assert sign(0)==0 and sign(-0.1)==-1
    assert math.isclose(-(-.02),.02)
    assert Fraction(3,10)-Fraction(1,10)==Fraction(1,5)
    savejson(RUN/'environment_preflight.json',dict(status='PASS',synthetic_assertions=10,
        python=sys.version, executable=sys.executable, platform=platform.platform(),
        workers=1, threads=1, dependencies='Python standard library only', scientific_inputs_read=False,
        plan_sha256=sha(PLAN),script_sha256=sha(Path(__file__))))

def main():
    receipt = RUN/'environment_preflight.json'
    assert receipt.exists(), 'Run --preflight first'
    pf=json.loads(receipt.read_text(encoding='utf-8'))
    assert pf['script_sha256']==sha(Path(__file__)) and pf['plan_sha256']==sha(PLAN)
    assert not (RUN/'COMPLETE.json').exists(), 'Already complete; no automatic rerun'
    outputs.append(receipt)
    admin=RUN/'administrative_before'; admin.mkdir(parents=True,exist_ok=True)
    for name in ('PROJECT_CURRENT.md','STATUS.md'):
        dst=admin/name
        if not dst.exists(): shutil.copy2(ROOT/name,dst)
        outputs.append(dst)
    hmanifest=T/'HUMAN-CORONARY-HLAII-GENE-SUPPORT-01_v1_output_manifest.csv'
    qmanifest=T/'HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01_v1_output_manifest.csv'
    om=OLD/'output_manifest.json'
    inputs=[META,GENE,PROG,QUALITY,PAIRS,hmanifest,qmanifest,om,PLAN,Path(__file__)]
    before={str(p.relative_to(ROOT)):dict(bytes=p.stat().st_size,sha256=sha(p)) for p in inputs}
    for manifest, files in [(hmanifest,[GENE,PROG]),(qmanifest,[QUALITY,PAIRS]),(om,[META])]:
        mm=json.loads(manifest.read_text(encoding='utf-8'))['artifacts'] if manifest.suffix=='.json' else rows(manifest)
        index={r['path'].replace('\\','/'):r for r in mm}
        for p in files:
            key=p.relative_to(ROOT).as_posix(); expected=index[key]
            check('canonical_hash_'+p.name, sha(p)==expected['sha256'] and p.stat().st_size==int(expected['bytes']))
    meta=rows(META); check('26_unique_metadata_units',len(meta)==26 and len({r['sampleID'] for r in meta})==26)
    md={r['sampleID']:r for r in meta}
    check('old_P17_8_ICM_9_NICM', Counter(r['author_HF'] for r in meta if truth(r['P17']))=={'ICM':8,'NICM':9})
    check('no_patient_inference_authority',all(r['P_value_CI_permission']=='NOT_AUTHORIZED' for r in meta))
    gg=[r for r in rows(GENE) if r['dataset']=='GSE314596']
    pp=[r for r in rows(PROG) if r['dataset']=='GSE314596']
    qq=[r for r in rows(QUALITY) if r['dataset']=='GSE314596']
    # Explicit namespace bridge, never fuzzy or clinical-phenotype matching.
    for r in gg+pp+qq:
        assert r['unit'].startswith('GSE314596_')
        r['unit']=r['unit'].removeprefix('GSE314596_')
    check('gene_key_unique',len(gg)==len({(r['unit'],r['scope'],r['gene']) for r in gg}))
    check('gene_grid_complete',len(gg)==26*2*8 and {r['gene'] for r in gg}==set(GENES))
    check('program_grid_complete',len(pp)==52 and len({(r['unit'],r['scope']) for r in pp})==52)
    check('quality_keys_complete',len(qq)==26 and {r['unit'] for r in qq}==set(md))
    qd={r['unit']:r for r in qq}; pd={(r['unit'],r['scope']):r for r in pp}
    endpoints=[]; fractional={}; arithmetic=0
    for r in gg:
        u=r['unit']; m=md[u]; q=qd[u]; scope=r['scope']; g=r['gene']
        n0,n8=num(r['n0']),num(r['n8'])
        balanced=truth(q['interpretation_subset'])
        assert truth(r['balanced_subset'])==balanced
        if scope=='MATCHED' and n0 is not None and n0>0:
            assert n0==n8==num(q['pairs'])
        elif scope=='ORIGINAL':
            assert n0==num(q['original_n0']) and n8==num(q['original_n8'])
        vals=[num(r['fraction0']),num(r['fraction8']),num(r['mean_data0']),num(r['mean_data8'])]
        if n0 and n8:
            for side in (0,8):
                det=num(r['detected'+str(side)]); den=num(r['n'+str(side)])
                assert det is not None and 0<=det<=den and det==int(det)
                assert math.isclose(det/den,num(r['fraction'+str(side)]),abs_tol=1e-12)
                arithmetic+=1
            frac=100*(Fraction(int(num(r['detected8'])),int(n8))-Fraction(int(num(r['detected0'])),int(n0)))
            fractional[(u,scope,g)]=frac
            assert math.isclose(float(frac),100*num(r['detection_delta_8_minus_0']),abs_tol=1e-10)
            assert math.isclose(vals[3]-vals[2],num(r['mean_data_delta_8_minus_0']),abs_tol=1e-12)
            arithmetic+=2
        for measure,i,j,mult in [('detection_pp',0,1,100),('mean_data',2,3,1)]:
            valid=bool(n0 and n8) and vals[i] is not None and vals[j] is not None
            endpoints.append(dict(unit=u,group=m['author_HF'],P17=truth(m['P17']),scope=scope,
                endpoint=g+'__'+measure,gene=g,measure=measure,n0=n0,n8=n8,
                value0=mult*vals[i] if valid else None,value8=mult*vals[j] if valid else None,
                delta_8_minus_0=mult*(vals[j]-vals[i]) if valid else None,balanced_subset=balanced,
                missing_reason='' if valid else ('MISSING_STATE' if scope=='ORIGINAL' else 'NO_FIXED_MATCH'),
                unit_semantics='WORKING_SAMPLE_NOT_CERTIFIED_PATIENT'))
    check('source_gene_arithmetic',True,str(arithmetic)+' checks')
    for r in pp:
        u=r['unit']; m=md[u]; a,b=num(r['median0']),num(r['median8']); valid=a is not None and b is not None
        if valid: assert math.isclose(a-b,num(r['delta_0_minus_8']),abs_tol=1e-12)
        endpoints.append(dict(unit=u,group=m['author_HF'],P17=truth(m['P17']),scope=r['scope'],
            endpoint='activation_HLAII__existing_score',gene='activation_HLAII',measure='existing_score',
            n0=num(r['n0']),n8=num(r['n8']),value0=a,value8=b,delta_8_minus_0=b-a if valid else None,
            balanced_subset=truth(qd[u]['interpretation_subset']),missing_reason='' if valid else 'NOT_EVALUABLE',
            unit_semantics='WORKING_SAMPLE_NOT_CERTIFIED_PATIENT'))
    primary_units={r['unit'] for r in endpoints if r['P17'] and r['scope']=='MATCHED' and r['delta_8_minus_0'] is not None}
    matched_all={r['unit'] for r in endpoints if r['scope']=='MATCHED' and r['delta_8_minus_0'] is not None}
    coverage=[]
    for u,m in md.items():
        q=qd[u]; orig=pd[(u,'ORIGINAL')]; matched=pd[(u,'MATCHED')]
        reasons=[]
        if m['author_HF'] not in ('ICM','NICM'): reasons.append('DONOR_NOT_CLINICAL_CONTROL')
        elif not truth(m['P17']): reasons.append('OLD_CLINICAL_AMBIGUITY_EXCLUDED_FROM_PRIMARY')
        if not (num(orig['n0']) and num(orig['n8'])): reasons.append('ONE_STATE_ABSENT')
        if u not in matched_all: reasons.append('NO_FIXED_QUALITY_MATCH')
        coverage.append(dict(unit=u,group=m['author_HF'],P17=truth(m['P17']),clinical_link=m['link_class'],
            provisional_label=m['provisional_clinical_Label'],certified_patient_id=m['certified_patient_id'],
            n_CD8=m['n_CD8'],original_n0=orig['n0'],original_n8=orig['n8'],fixed_pairs=q['pairs'],
            matched_balanced=truth(q['interpretation_subset']),primary_included=u in primary_units,
            reason=';'.join(reasons) if reasons else 'PRIMARY_EVALUABLE',
            after_count_SMD=q['after_count_SMD'],after_feature_SMD=q['after_feature_SMD']))
    savecsv('coverage',coverage);savecsv('unit_endpoints',endpoints)
    valid=[r for r in endpoints if r['group'] in ('ICM','NICM') and r['delta_8_minus_0'] is not None]
    views={
      'P17_ORIGINAL_ALL':lambda r:r['P17'] and r['scope']=='ORIGINAL',
      'P17_ORIGINAL_MATCHED_UNITS':lambda r:r['P17'] and r['scope']=='ORIGINAL' and r['unit'] in primary_units,
      'P17_MATCHED':lambda r:r['P17'] and r['scope']=='MATCHED',
      'P17_MATCHED_BALANCED':lambda r:r['P17'] and r['scope']=='MATCHED' and r['balanced_subset'],
      'ALL_AUTHOR_MATCHED':lambda r:r['scope']=='MATCHED',
      'ALL_AUTHOR_EXCLUDE_37_47':lambda r:r['scope']=='MATCHED' and r['unit'] not in ('sample37','sample47'),
      'ALL_AUTHOR_COLLAPSE_37_47':lambda r:r['scope']=='MATCHED'}
    effects=[];loo=[]
    for view,filt in views.items():
        for ep in sorted({r['endpoint'] for r in valid}):
            rs=[r for r in valid if r['endpoint']==ep and filt(r)]
            agg=aggregate(rs,view=='ALL_AUTHOR_COLLAPSE_37_47')
            rec=dict(view=view,endpoint=ep,measure=rs[0]['measure'],clinical_delta_ICM_minus_NICM=effect(rs,view=='ALL_AUTHOR_COLLAPSE_37_47'))
            for g in ('ICM','NICM'):
                gr=[r for r in agg if r['group']==g]; dd=[r['delta'] for r in gr]
                rec.update({g+'_n_units':len([r for r in rs if r['group']==g]),g+'_n_blocks':len(gr),
                    g+'_mean0':mean([r['value0'] for r in gr]),g+'_mean8':mean([r['value8'] for r in gr]),
                    g+'_mean_delta':mean(dd),g+'_median_delta':st.median(dd) if dd else None,
                    g+'_min_delta':min(dd) if dd else None,g+'_max_delta':max(dd) if dd else None,
                    g+'_positive':sum(sign(d)>0 for d in dd),g+'_negative':sum(sign(d)<0 for d in dd),g+'_zero':sum(sign(d)==0 for d in dd)})
            effects.append(rec)
            if view=='P17_MATCHED':
                for u in sorted(primary_units):
                    left=[r for r in rs if r['unit']!=u]; d=effect(left)
                    loo.append(dict(endpoint=ep,removed_unit=u,removed_group=md[u]['author_HF'],
                        clinical_delta_ICM_minus_NICM=d,same_direction=sign(d)==sign(rec['clinical_delta_ICM_minus_NICM'])))
    savecsv('clinical_effects',effects);savecsv('leave_one_unit_out',loo)
    # Independent exact-rational check: source integer numerators / denominators, not exported deltas.
    exact_checks=0
    for g in HLA:
        for omit in [None]+sorted(primary_units):
            aa=[fractional[(u,'MATCHED',g)] for u in primary_units if md[u]['author_HF']=='ICM' and u!=omit]
            bb=[fractional[(u,'MATCHED',g)] for u in primary_units if md[u]['author_HF']=='NICM' and u!=omit]
            exact=sum(aa,Fraction())/len(aa)-sum(bb,Fraction())/len(bb)
            dest=next(r for r in (effects if omit is None else loo) if r['endpoint']==g+'__detection_pp' and (r.get('view')=='P17_MATCHED' if omit is None else r['removed_unit']==omit))
            assert math.isclose(float(exact),dest['clinical_delta_ICM_minus_NICM'],abs_tol=1e-10)
            exact_checks+=1
    check('independent_fraction_primary_and_LOO',True,str(exact_checks)+' checks')
    em={(r['view'],r['endpoint']):r for r in effects};robust=[]
    for ep in sorted({r['endpoint'] for r in valid}):
        ls=[r for r in loo if r['endpoint']==ep]; key='clinical_delta_ICM_minus_NICM'
        robust.append(dict(endpoint=ep,primary_D=em[('P17_MATCHED',ep)][key],
            original_same_units_D=em[('P17_ORIGINAL_MATCHED_UNITS',ep)][key],balanced_D=em[('P17_MATCHED_BALANCED',ep)][key],
            all_author_D=em[('ALL_AUTHOR_MATCHED',ep)][key],collapsed_37_47_D=em[('ALL_AUTHOR_COLLAPSE_37_47',ep)][key],
            LOO_min=min(r[key] for r in ls),LOO_max=max(r[key] for r in ls),LOO_same=sum(r['same_direction'] for r in ls),LOO_total=len(ls)))
    savecsv('robustness',robust)
    quality_summary=[]
    for g in ('ICM','NICM'):
        us=sorted(u for u in primary_units if md[u]['author_HF']==g)
        for field in ('pairs','after_count_SMD','after_feature_SMD','nCount_RNA_median_group0','nCount_RNA_median_group8','nFeature_RNA_median_group0','nFeature_RNA_median_group8'):
            vs=[num(qd[u][field]) for u in us];assert all(v is not None for v in vs)
            quality_summary.append(dict(group=g,field=field,n_units=len(us),median=st.median(vs),min=min(vs),max=max(vs),
                interpretation='Within-state quality matching; not between-clinical-group covariate adjustment'))
    savecsv('quality_summary',quality_summary)
    for p in inputs:
        key=str(p.relative_to(ROOT)); check('unchanged_'+p.name,sha(p)==before[key]['sha256'])
    savecsv('input_integrity',[dict(path=k,**v,post_sha256=sha(ROOT/k),same=True) for k,v in before.items()])
    savecsv('qc',checks)
    summary=dict(task=TASK,status='COMPUTATION COMPLETE / EXPLORATORY WORKING-SAMPLE CONTEXT / STOPPED',
        n_metadata=26,primary_units=sorted(primary_units),primary_group_counts=dict(Counter(md[u]['author_HF'] for u in primary_units)),
        paired_cells_per_state=sum(int(num(qd[u]['pairs'])) for u in primary_units),checks=len(checks),
        source_arithmetic_checks=arithmetic,independent_exact_checks=exact_checks,
        main=[r for r in effects if r['view']=='P17_MATCHED' and r['endpoint'].endswith('detection_pp') and r['endpoint'].split('__')[0] in HLA],
        robustness=[r for r in robust if r['endpoint'].split('__')[0] in HLA and r['endpoint'].endswith('detection_pp')])
    savejson(RUN/'computation_receipt.json',summary)
    nb={'cells':[{'cell_type':'markdown','metadata':{},'source':['# '+TASK+'\n','Saved source-backed calculation; no expression or model rerun.\n','Run script --preflight then --run only for an empty new run; completed-run guard prevents duplication.']},
        {'cell_type':'code','metadata':{},'execution_count':None,'outputs':[],'source':[Path(__file__).read_text(encoding='utf-8')]},
        {'cell_type':'markdown','metadata':{},'source':['## Recorded execution receipt\n','```json\n',json.dumps(summary,ensure_ascii=False,indent=2),'\n```']}],
        'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}},'nbformat':4,'nbformat_minor':5}
    savejson(RUN/'inspection_notebook.ipynb',nb)
    log=ROOT/'logs'/(TASK+'_v1.log')
    log.write_text(datetime.now(timezone.utc).isoformat()+'\n'+json.dumps(summary,ensure_ascii=False,indent=2)+'\nNo RDS/expression/scoring/matching/model/DE/server access.\n',encoding='utf-8');outputs.append(log)
    sealed=log.with_suffix(log.suffix+'.sealed');shutil.copy2(log,sealed);outputs.append(sealed)
    savejson(RUN/'COMPLETE.json',dict(status=summary['status'],finished_utc=datetime.now(timezone.utc).isoformat(),script_sha256=sha(Path(__file__))))
    savecsv('output_manifest',[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in outputs])
    print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--preflight',action='store_true');ap.add_argument('--run',action='store_true');a=ap.parse_args()
    if a.preflight: preflight();print('Synthetic environment/preflight PASS; real inputs not read')
    elif a.run: main()
    else: ap.error('Choose --preflight or --run')
