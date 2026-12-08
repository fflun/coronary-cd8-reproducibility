"""Bounded technical QC only. Stream counts; never export gene-level expression."""
import os
for _name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_name] = '1'
import csv, datetime, gzip, hashlib, io, json, platform, re, shutil, sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/'results/HUMAN_GSE260657_WHOLE_GENE_QC_CHECK_01_v1'
OLD = ROOT/'results/HUMAN_GSE260657_MINIMAL_CD8_COVERAGE_PREFLIGHT_01_v1'
META = ROOT/'results/HUMAN_GSE260657_HLADRB1_CONTEXT_READINESS_01_v1'
LINEAGE = ROOT/'results/HUMAN_GSE260657_SMARTSEQ2_LINEAGE_ENTRY_REVISION_01_v1/cell_lineage_review.csv'
HGNC = ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/sources/hgnc_complete_set.json'
AUTHOR = META/'sources/author_Carotid-seurat-object.R'
SPEC = ROOT/'reports/tasks/HUMAN-GSE260657-WHOLE-GENE-QC-CHECK-01_execution_spec_v1.md'
WORKERS = 4

def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def read(p): return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def save(p, d):
    p=Path(p); p.parent.mkdir(parents=True, exist_ok=True)
    with p.open('x', encoding='utf-8') as f: json.dump(d,f,ensure_ascii=False,indent=2,allow_nan=False)
def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for buf in iter(lambda:f.read(1048576), b''): h.update(buf)
    return h.hexdigest()
def rec(p):
    p=Path(p); return {'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':digest(p)}
def log(event, **kw):
    with (OUT/'execution.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps({'time':now(),'event':event,**kw},ensure_ascii=False)+'\n')
def csvwrite(p, rows, fields=None):
    rows=list(rows); fields=fields or list(rows[0])
    with Path(p).open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fields); w.writeheader(); w.writerows({k:('NA' if v is None else v) for k,v in r.items()} for r in rows)
def numeric(payload,n):
    tokens=payload.split()
    if len(tokens)!=n: raise ValueError('numeric column count mismatch')
    a=np.fromstring(payload.replace(b'"',b'').decode('ascii'),sep=' ',dtype=np.float64)
    if len(a)!=n or not np.isfinite(a).all() or (a<0).any() or (a!=np.floor(a)).any() or (a>2**53).any():
        raise ValueError('counts must be finite nonnegative exact integers')
    return a.astype(np.int64)
def head(line):
    s=line.decode('utf-8-sig').strip()
    a=next(csv.reader([s],delimiter='\t')) if '\t' in s else s.split()
    a=[x.strip('"') for x in a]
    if a[0] in ('','gene','gene_id','Gene','Geneid','ID','id'): a=a[1:]
    if len(a)!=len(set(a)): raise ValueError('duplicate cell key')
    return a
def aggregate(stream,expected_cells,expected_features,classes):
    cells=head(next(stream)); assert cells==expected_cells, 'cell order drift'
    n=len(cells)
    values={k:np.zeros(n,dtype=np.int64) for k in ('total','detected','ercc','ercc_detected','mt','mt_prefix')}
    count=0; scalar=0
    for line in stream:
        if not line.strip(): continue
        feature,payload=line.split(None,1); feature=feature.decode().strip('"')
        assert count<len(expected_features) and feature==expected_features[count], 'feature order drift'
        a=numeric(payload,n); detected=(a>0)
        values['total']+=a; values['detected']+=detected
        cls=classes[count]
        if cls['ercc']: values['ercc']+=a; values['ercc_detected']+=detected
        if cls['mt_confirmed']: values['mt']+=a
        if cls['mt_prefix']: values['mt_prefix']+=a
        count+=1; scalar+=int(a.sum())
    assert count==len(expected_features), 'feature loss'
    assert int(values['total'].sum())==scalar and (values['mt']<=values['mt_prefix']).all()
    assert (values['mt_prefix']+values['ercc']<=values['total']).all()
    return {k:v.tolist() for k,v in values.items()}
def tests():
    cls=[{'ercc':False,'mt_confirmed':False,'mt_prefix':False},
         {'ercc':False,'mt_confirmed':True,'mt_prefix':True},
         {'ercc':False,'mt_confirmed':False,'mt_prefix':True},
         {'ercc':True,'mt_confirmed':False,'mt_prefix':False}]
    raw=b'gene\tc1\tc2\nGENE\t10\t0\nMT-ND1\t2\t0\nMT-AMBIG\t1\t0\nERCC-00002\t7\t0\n'
    d=aggregate(iter(raw.splitlines()),['c1','c2'],['GENE','MT-ND1','MT-AMBIG','ERCC-00002'],cls)
    assert d=={'total':[20,0],'detected':[4,0],'ercc':[7,0],'ercc_detected':[1,0],'mt':[2,0],'mt_prefix':[3,0]}
    assert pct(1,0) is None and pct(7,20)==35
    failures=0
    for x in (b'1 NaN',b'1 -1',b'1 0.5',b'1',b'1 9007199254740994'):
        try: numeric(x,2)
        except ValueError: failures+=1
    assert failures==5
    assert numeric(b'1.0 2',2).tolist()==[1,2]
    assert re.fullmatch(r'ERCC-\d+','ERCC-00002') and not re.fullmatch(r'ERCC-\d+','ERCC3')
    return {'status':'PASS','synthetic_aggregate':d,'malformed_cases_rejected':failures,'zero_denominator':'NA','integer_decimal_accepted':True}
def pct(a,b): return 100*a/b if b else None
def prepare():
    assert not OUT.exists(), 'new output directory required'
    OUT.mkdir(); log('prepare_start',authorized_scope='whole-gene technical QC; no gene outcome comparison')
    env={'python':platform.python_version(),'executable':sys.executable,'numpy':np.__version__,'workers':WORKERS,'threads_per_worker':1,'cpu_budget':4,'memory_budget_GB':1,'server_used':False,
         'optional_dependency_probe':'matplotlib absent; plots not required; no dependency installation or shared changes'}
    save(OUT/'environment_preflight.json',{'time':now(),**env,'synthetic':tests()})
    patients=[{k:p[k] for k in ('gsm','patient_biopsy','geo_title')} for p in read(META/'patient_source_coverage.json')['patients']]
    ids=read(OLD/'feature_audit_v1b/GSM8121894.json')['feature_ids']
    author_text=AUTHOR.read_text(encoding='utf-8-sig')
    id_block=re.search(r'mito <- c\((.*?)\)',author_text,re.S).group(1)
    mt_ids=set(re.findall(r'ENSG\d+',id_block)); assert len(mt_ids)==37
    docs=read(HGNC)['response']['docs']
    symbols={x['symbol']:x.get('ensembl_gene_id') for x in docs if x.get('location')=='mitochondria' and x.get('ensembl_gene_id') in mt_ids}
    symbols.update({'MT-COX1':'ENSG00000198804','MT-COX2':'ENSG00000198712','MT-COX3':'ENSG00000198938','MT-CYTB':'ENSG00000198727'})
    classes=[]
    for x in ids:
        ens=re.findall(r'ENSG\d+',x)
        mt_id=next((e for e in ens if e in mt_ids),None) or symbols.get(x)
        cls={'feature':x,'ercc':bool(re.fullmatch(r'ERCC-\d+',x)), 'mt_confirmed':bool(mt_id),'mt_prefix':x.startswith('MT-'),'mt_ensembl':mt_id,
             'mapping_note':'confirmed_mt_by_stable_id_or_curated_symbol' if mt_id else 'prefix_only_identity_unresolved' if x.startswith('MT-') else 'ERCC_spike' if re.fullmatch(r'ERCC-\d+',x) else 'endogenous_non_mt'}
        classes.append(cls)
    assert sum(x['ercc'] for x in classes)==74
    assert sum(x['mt_confirmed'] for x in classes)==36
    assert [x['feature'] for x in classes if x['mt_prefix'] and not x['mt_confirmed']]==['MT-MIR12136']
    save(OUT/'feature_classification_freeze.json',classes)
    csvwrite(OUT/'mt_ercc_feature_mapping.csv',[x for x in classes if x['ercc'] or x['mt_prefix']])
    with LINEAGE.open(encoding='utf-8-sig',newline='') as f: lineage=list(csv.DictReader(f))
    assert len(lineage)==456 and len({(x['gsm'],x['cell']) for x in lineage})==456
    assert sum(x['new_review_label']=='PANEL_SUPPORTED_PROVISIONAL' for x in lineage)==60
    files=[Path(__file__),SPEC,HGNC,AUTHOR,LINEAGE,OLD/'matrix_source_cell_bridge.json',META/'patient_source_coverage.json',OLD/'output_manifest.json']
    for p in patients:
        f=OLD/'sources'/f"{p['gsm']}_{p['geo_title']}.txt.gz"
        r=f.with_suffix(f.suffix+'.receipt.json')
        assert read(r)['artifact']==rec(f), 'download hash/size mismatch'
        i=OLD/'feature_audit_v1b'/f"{p['gsm']}.json"
        assert read(i)['feature_ids']==ids
        files.extend([f,r,i])
    save(OUT/'frozen_inputs.json',[rec(f) for f in files])
    for f in (ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md'): shutil.copyfile(f,OUT/(f.name+'.before'))
    save(OUT/'admin_before.json',[rec(ROOT/'PROJECT_CURRENT.md'),rec(ROOT/'STATUS.md')])
    save(OUT/'execution_freeze.json',{'time':now(),'patients':patients,'method':'published_matrix_technical_totals_only','reference_thresholds_only':{'nfeature_all_min':500,'total_reads_strict_min':50000,'total_reads_strict_max':750000,'percent_mt_strict_max':10,'percent_ercc_strict_max':10},'env':env,'no_gene_level_exports':True,'hgnc_mt_confirmed':36,'mt_prefix_ambiguous':1,'no_membership_action':True})
    log('preflight_pass',source_files=15,review_cells=456,provisional=60,mt_confirmed=36,mt_ambiguous=1)
def check_inputs():
    for r in read(OUT/'frozen_inputs.json'): assert rec(ROOT/r['path'])==r, ('input changed',r['path'])
def worker(p):
    gsm=p['gsm']; path=OLD/'sources'/f"{gsm}_{p['geo_title']}.txt.gz"
    identity=read(OLD/'feature_audit_v1b'/f'{gsm}.json')
    classes=read(OUT/'feature_classification_freeze.json')
    with gzip.open(path,'rb') as f: a=aggregate(f,identity['cells'],identity['feature_ids'],classes)
    target=OUT/'per_source'/f'{gsm}.json'
    save(target,{'gsm':gsm,'patient':p['patient_biopsy'],'cells':identity['cells'],'qc':a,'feature_rows':len(classes),'input':rec(path),'completed':now()})
    return {'gsm':gsm,'cells':len(identity['cells']),'artifact':rec(target)}
def run():
    check_inputs(); freeze=read(OUT/'execution_freeze.json'); log('numeric_qc_start',workers=WORKERS)
    pending=[]
    for p in freeze['patients']:
        target=OUT/'per_source'/f"{p['gsm']}.json"
        if target.exists():
            d=read(target); assert d['input']==rec(ROOT/d['input']['path']); log('reuse_completed_qc',gsm=p['gsm'])
        else: pending.append(p)
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        fs=[ex.submit(worker,p) for p in pending]
        for f in as_completed(fs):
            d=f.result(); log('source_qc_complete',**d); print(json.dumps(d),flush=True)
    log('numeric_qc_complete',files=15)
def independent_worker(p):
    gsm=p['gsm']; result=read(OUT/'per_source'/f'{gsm}.json'); classes=read(OUT/'feature_classification_freeze.json')
    n=len(result['cells']); check={k:[0]*n for k in result['qc']}
    # Independent integer token parser and scalar accumulators; no saved expression values.
    with gzip.open(ROOT/result['input']['path'],'rt',encoding='utf-8-sig') as f:
        fields=next(csv.reader([next(f).rstrip()],delimiter='\t'))
        if fields[0].strip('"') in ('','gene','gene_id','Gene','Geneid','ID','id'): fields=fields[1:]
        assert [x.strip('"') for x in fields]==result['cells']
        row=0
        for line in f:
            if not line.strip(): continue
            tokens=line.split(); feature=tokens[0].strip('"'); cls=classes[row]
            assert feature==cls['feature'] and len(tokens)==n+1
            for j,t in enumerate(tokens[1:]):
                t=t.strip('"')
                # Published integer strings are expected; float spelling supported exactly with Decimal.
                if re.fullmatch(r'\d+',t): v=int(t)
                else:
                    from decimal import Decimal
                    v0=Decimal(t); assert v0.is_finite() and v0>=0 and v0==v0.to_integral_value(); v=int(v0)
                check['total'][j]+=v; check['detected'][j]+=int(v>0)
                if cls['ercc']: check['ercc'][j]+=v; check['ercc_detected'][j]+=int(v>0)
                if cls['mt_confirmed']: check['mt'][j]+=v
                if cls['mt_prefix']: check['mt_prefix'][j]+=v
            row+=1
    assert row==result['feature_rows']
    assert check==result['qc'], ('independent sum mismatch',gsm)
    receipt={'gsm':gsm,'status':'PASS','checked_cell_metrics':n*6,'source_rows':row,'methods':'independent integer token parser and scalar sums','time':now()}
    save(OUT/'verification'/f'{gsm}.json',receipt); return receipt
def verify():
    check_inputs(); log('independent_verification_start',workers=WORKERS)
    todo=[p for p in read(OUT/'execution_freeze.json')['patients'] if not (OUT/'verification'/f"{p['gsm']}.json").exists()]
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        fs=[ex.submit(independent_worker,p) for p in todo]
        for f in as_completed(fs):
            d=f.result(); log('source_verified',**d); print(json.dumps(d),flush=True)
    log('independent_verification_complete')
def cell_rows():
    bridge={(x['gsm'],x['cell_header']):x for x in read(OLD/'matrix_source_cell_bridge.json')}
    with LINEAGE.open(encoding='utf-8-sig',newline='') as f: review={(x['gsm'],x['cell']):x for x in csv.DictReader(f)}
    allrows=[]
    for p in read(OUT/'execution_freeze.json')['patients']:
        d=read(OUT/'per_source'/f"{p['gsm']}.json"); a=d['qc']
        for i,cell in enumerate(d['cells']):
            key=(p['gsm'],cell); b=bridge[key]; old=review.get(key)
            total=a['total'][i]; ercc=a['ercc'][i]; endogenous=total-ercc; mt=a['mt'][i]; mtprefix=a['mt_prefix'][i]
            pe=pct(ercc,total); pm=pct(mt,total); pmp=pct(mtprefix,total)
            r={'gsm':p['gsm'],'patient':p['patient_biopsy'],'cell':cell,'plate':b['plate'],'well':b['well'],'in_original456':old is not None,
               'in_provisional60':old is not None and old['new_review_label']=='PANEL_SUPPORTED_PROVISIONAL','old_review_label':old['new_review_label'] if old else 'OUTSIDE_456',
               'total_reads_including_ercc':total,'endogenous_reads':endogenous,'detected_features_including_ercc':a['detected'][i],'detected_endogenous_features':a['detected'][i]-a['ercc_detected'][i],
               'ercc_reads':ercc,'mt_confirmed_reads':mt,'mt_prefix_reads':mtprefix,'mt_ambiguous_prefix_reads':mtprefix-mt,
               'percent_ercc_total':pe,'percent_mt_confirmed_total':pm,'percent_mt_prefix_total':pmp,'percent_mt_confirmed_endogenous':pct(mt,endogenous),'percent_mt_prefix_endogenous':pct(mtprefix,endogenous)}
            flags={'feature_ge500':a['detected'][i]>=500,'reads_gt50000_lt750000':50000<total<750000,'ercc_lt10':pe<10 if pe is not None else None,
                   'mt_confirmed_lt10':pm<10 if pm is not None else None,'mt_prefix_lt10':pmp<10 if pmp is not None else None}
            r.update({'shadow_'+k:v for k,v in flags.items()})
            base=[flags[k] for k in ('feature_ge500','reads_gt50000_lt750000','ercc_lt10')]
            r['shadow_all_confirmed']=all(base+[flags['mt_confirmed_lt10']]) if None not in base+[flags['mt_confirmed_lt10']] else None
            r['shadow_all_prefix']=all(base+[flags['mt_prefix_lt10']]) if None not in base+[flags['mt_prefix_lt10']] else None
            allrows.append(r)
    assert len(allrows)==7690 and len({(x['gsm'],x['cell']) for x in allrows})==7690
    assert sum(x['in_original456'] for x in allrows)==456 and sum(x['in_provisional60'] for x in allrows)==60
    return allrows
METRICS=['total_reads_including_ercc','endogenous_reads','detected_features_including_ercc','detected_endogenous_features','percent_ercc_total','percent_mt_confirmed_total','percent_mt_prefix_total','percent_mt_confirmed_endogenous']
def describe(rows,scope,name,group):
    d={'scope':scope,'unit':name,'group':group,'n_cells':len(rows)}
    for k in METRICS:
        a=[r[k] for r in rows if r[k] is not None]
        d[k+'_n_valid']=len(a)
        for q,label in [(0,'min'),(.25,'q25'),(.5,'median'),(.75,'q75'),(1,'max')]:
            d[k+'_'+label]=float(np.quantile(a,q)) if a else None
    for k in ('shadow_feature_ge500','shadow_reads_gt50000_lt750000','shadow_ercc_lt10','shadow_mt_confirmed_lt10','shadow_mt_prefix_lt10','shadow_all_confirmed','shadow_all_prefix'):
        d[k+'_n_pass']=sum(r[k] is True for r in rows); d[k+'_n_na']=sum(r[k] is None for r in rows)
    d['mt_classification_shadow_changes']=sum(r['shadow_all_confirmed']!=r['shadow_all_prefix'] for r in rows)
    return d
def summarize():
    check_inputs(); rows=cell_rows()
    groups={'all_released':lambda r:True,'original456':lambda r:r['in_original456'],'provisional60':lambda r:r['in_provisional60'],'outside456':lambda r:not r['in_original456'],
            'review_HOLD':lambda r:r['old_review_label']=='HOLD','review_boundary':lambda r:r['old_review_label']=='LINEAGE_BOUNDARY','review_not_supported':lambda r:r['old_review_label']=='NOT_SUPPORTED_BY_PANEL'}
    summary=[]
    for scope,key in [('overall',None),('patient','patient'),('plate','plate')]:
        units=['ALL'] if key is None else sorted({r[key] for r in rows})
        for unit in units:
            base=rows if key is None else [r for r in rows if r[key]==unit]
            for group,fun in groups.items(): summary.append(describe([r for r in base if fun(r)],scope,unit,group))
    csvwrite(OUT/'cell_qc_metrics.csv',rows)
    csvwrite(OUT/'original456_qc_metrics.csv',[r for r in rows if r['in_original456']])
    csvwrite(OUT/'provisional60_qc_metrics.csv',[r for r in rows if r['in_provisional60']])
    csvwrite(OUT/'qc_group_patient_plate_summary.csv',summary)
    save(OUT/'overall_summary.json',[s for s in summary if s['scope']=='overall'])
    verification=[read(OUT/'verification'/f"{p['gsm']}.json") for p in read(OUT/'execution_freeze.json')['patients']]
    assert all(v['status']=='PASS' for v in verification)
    save(OUT/'independent_verification_summary.json',{'status':'PASS','sources':len(verification),'checked_cell_metrics':sum(v['checked_cell_metrics'] for v in verification),'details':verification})
    protection=[{'before':r,'after':rec(ROOT/r['path']),'same':rec(ROOT/r['path'])==r} for r in read(OUT/'frozen_inputs.json')]
    assert all(x['same'] for x in protection)
    save(OUT/'input_integrity_post.json',protection)
    log('summary_complete',cells=7690,original456=456,provisional60=60,inputs_unchanged=len(protection))
    print(json.dumps([{'group':s['group'],'n':s['n_cells'],**{k:s[k+'_median'] for k in METRICS},'shadow_pass_confirmed':s['shadow_all_confirmed_n_pass'],'shadow_pass_prefix':s['shadow_all_prefix_n_pass']} for s in summary if s['scope']=='overall'],ensure_ascii=False,indent=2))
def seal():
    check_inputs(); log('completed_and_stopped',no_membership_changes=True,no_HLA_gene_level_result=True,no_symptom_analysis=True)
    shutil.copyfile(OUT/'execution.jsonl',OUT/'execution.jsonl.sealed')
    artifacts=[p for p in OUT.rglob('*') if p.is_file() and p.name!='output_manifest.json']+[Path(__file__),SPEC,ROOT/'reports/HUMAN-GSE260657-WHOLE-GENE-QC-CHECK-01_completion_v1.md']
    save(OUT/'output_manifest.json',[rec(p) for p in artifacts])
    print('SEALED',len(artifacts))
if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    try: {'prepare':prepare,'run':run,'verify':verify,'summarize':summarize,'seal':seal}[sys.argv[1]]()
    except Exception as e:
        if OUT.exists(): log('error',phase=sys.argv[1],type=type(e).__name__,message=str(e))
        raise
