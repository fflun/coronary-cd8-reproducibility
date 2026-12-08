"""Local method-chain audit and inclusive existing-value context; no new scoring."""
import os,sys,json,csv,hashlib,shutil,statistics,math
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_TPEX_ANNOTATION_CHECK_01_v1/run01'
MAP=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';SIX=ROOT/'results/HUMAN_REFERENCE6_DESCRIBE_01_v1/run01'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def log(event,**kw):
    r=dict(utc=datetime.now(timezone.utc).isoformat(),event=event,**kw)
    with (OUT/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(r,ensure_ascii=False)+'\n')
    return r
def use(p):
    p=Path(p);p=p if p.is_absolute() else ROOT/p
    log('INPUT_READ',path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p));return p
def rd(p):
    with use(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def js(p):return json.loads(use(p).read_text(encoding='utf-8-sig'))
def start():
    OUT.mkdir(parents=True,exist_ok=False)
    print(json.dumps(log('START',pid=os.getpid(),workers=1,threads=1,python=sys.version,network=0,SSH=0,RDS=0),ensure_ascii=False))
    for name in ['AGENTS.md','PROJECT_CURRENT.md']:
        p=ROOT/name;shutil.copy2(p,OUT/(name+'.start_snapshot'));log('ADMIN_SNAPSHOT',path=name,sha256=sha(p))
    expected=[('reports/tasks/HUMAN-TPEX-ANNOTATION-CHECK-01_executor_task_v1.md','eaa3b7c9f97b0b32a7efc1bea9455cb5a495f8cc06c47a686d2242f9cc19d20e'),(SIX/'output_manifest.json','bdc075687232b4f4a73a93afed233cc629a3f83b52859f9655616a6a895616cc'),('results/tables/HUMAN-REFERENCE6-DESCRIBE-01_controller_acceptance_v1.json','a55f9504c6ca30e2ea31ebc38e2148310d000a9fb6baccae92a819c4a178cc2d'),(MAP/'output_manifest.json','3006ae85ca2ed063a2424c5e40ea94a891a9bc06d26eed50de46e324c3753d46')]
    for p,h in expected:assert sha(use(p))==h
    use('STATUS.md')
    print(json.dumps(log('INPUT_LOCKS_VERIFIED',n=4),ensure_ascii=False))
def compute():
    log('TECHNICAL_FIX',detail='Earlier read display hit Windows GBK UnicodeEncodeError; stdout now explicit UTF8. Source unchanged; no scientific computation rerun.')
    six=rd(SIX/'cell_evidence.csv');assert len(six)==6
    base=ROOT/'results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/human'
    cross=rd(base/'cell_key_crosswalk.csv');cx={r['cell_key']:r for r in cross}
    scores=rd('results/tables/atlas_CD8_state01_cell_program_scores.csv');sc={r['barcode']:r for r in scores}
    states={r['cluster']:r for r in rd(base/'all_cluster_state_overview.csv')}
    assert len(cx)==len(sc)==16323 and set(cx)==set(sc) and len(states)==11
    for b in cx:assert cx[b]['cluster']==sc[b]['cluster'] and cx[b]['cohort']==sc[b]['dataset']
    ni=rd(MAP/'mapping/nn_self_indices.csv');ri=rd(MAP/'mapping/nn_toref_indices.csv')
    rl=rd(MAP/'mapping/reference_index_labels.csv');su=rd(MAP/'mapping/class_support.csv')
    labels=[k for k in su[0] if k!='barcode'];order=[r['barcode'] for r in ni]
    assert order==[r['barcode'] for r in ri]==[r['barcode'] for r in su] and set(order)==set(cx)
    indexes={b:i for i,b in enumerate(order)}; ref={int(r['index']):r['label'] for r in rl}
    weights=[.9**i/sum(.9**j for j in range(5)) for i in range(5)]
    rows=[];errors=[]
    for s in six:
        b=s['barcode'];i=indexes[b];neigh=[];recom={l:0. for l in labels}
        for rank in range(1,6):
            j=int(ni[i][str(rank)])-1;nb=order[j]
            votes=Counter(ref[int(ri[j][str(k)])] for k in range(1,6))
            for l in labels:recom[l]+=weights[rank-1]*votes[l]/5
            neigh.append(dict(rank=rank,barcode=nb,is_self=nb==b,sample_key=cx[nb]['sample_key'],cluster=cx[nb]['cluster'],weight=weights[rank-1],reference_votes=dict(votes)))
        err=max(abs(recom[l]-float(su[i][l])) for l in labels);errors.append(err);assert err<1e-12
        original=sorted(labels,key=lambda l:-float(su[i][l]));assert original[0]==s['reference_label']
        assert abs(float(su[i][original[0]])-float(s['reference_support_raw']))<1e-12
        assert original[1]==s['second_reference_label']
        assert abs(float(su[i][original[0]])-float(su[i][original[1]])-float(s['margin_raw']))<1e-12
        vals={k:sc[b][k] for k in sc[b] if k.startswith('score_') or k in ['nFeature_RNA','nCount_RNA']}
        rows.append(dict(row_type='cell',key=s['cell_label'],grain='fixed_cell_saved_neighbor_audit',barcode=b,sample_key=cx[b]['sample_key'],cluster=s['cluster'],n=1,evaluable='TRUE',evidence_level='same_RNA_not_independent',source='SIX/cell_evidence.csv; MAP/mapping/{nn_self_indices,nn_toref_indices,reference_index_labels,class_support}.csv; STATE01',detail_json=json.dumps(dict(label=s['reference_label'],support=s['reference_support_raw'],top2=s['second_reference_label'],margin=s['margin_raw'],tie=sum(abs(float(su[i][l])-float(su[i][original[0]]))<=1e-12 for l in labels)>1,neighbors=neigh,recomposition_max_error=err,existing_values=vals),ensure_ascii=False)))
    fields=[k for k in scores[0] if k.startswith('score_')]+['nFeature_RNA','nCount_RNA']
    focus=sorted({cx[s['barcode']]['sample_key'] for s in six})
    for sample in focus:
        cohort=next(r['cohort'] for r in cross if r['sample_key']==sample)
        for cluster in sorted(states,key=int):
            same=[r['cell_key'] for r in cross if r['sample_key']==sample and r['cluster']==cluster]
            bg=same;grain='same_sample_cluster'
            if not bg:bg=[r['cell_key'] for r in cross if r['cohort']==cohort and r['cluster']==cluster];grain='same_cohort_cluster_fallback'
            if not bg:bg=[r['cell_key'] for r in cross if r['cluster']==cluster];grain='all_cluster_cross_source_fallback'
            summary={}
            for f in fields:
                values=[float(sc[b][f]) for b in bg if sc[b][f] not in ['', 'NA','NaN'] and math.isfinite(float(sc[b][f]))]
                summary[f]=dict(n=len(values),median=statistics.median(values) if values else None)
            rows.append(dict(row_type='context',key=sample+'::C'+cluster,grain=grain,barcode='NA',sample_key=sample,cluster=cluster,n=len(bg),evaluable='TRUE' if bg else 'NA',evidence_level='INCLUSIVE_CONTEXT_NOT_CASE_CONTROL',source='STATE01 + final02/human/cell_key_crosswalk.csv + all_cluster_state_overview.csv',detail_json=json.dumps(dict(same_sample_cluster_n=len(same),context_scope=cohort if grain=='same_cohort_cluster_fallback' else ('ALL_DATASETS' if grain=='all_cluster_cross_source_fallback' else sample),original_annotation=states[cluster]['original_working_annotation'],original_overlay=states[cluster]['original_state_overlay'],median_existing_values=summary),ensure_ascii=False)))
    assert len(focus)==5
    rows.append(dict(row_type='method',key='fixed_classification',grain='method',barcode='NA',sample_key='NA',cluster='NA',n=16323,evaluable='TRUE',evidence_level='verified_code_and_saved_outputs',source='MAP/preflight/author_cellstate_predict.R; implementation_and_input_lock.json; mapping/support_semantics.json',detail_json=json.dumps(dict(k=5,ndim=50,min_confidence=.2,nn_decay=.1,rank_weights=weights,NA_condition='max_support < 0.2',OOD_calibration='NOT_CALIBRATED',new_scoring=False))))
    target=OUT/'method_competing_evidence.csv';assert not target.exists()
    with target.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    log('EXISTING_VALUE_AUDIT_COMPLETE',pid=os.getpid(),rows=len(rows),cells=6,contexts=55,atlas_join=16323,max_support_recomposition_error=max(errors),new_scores=0,new_matching=0,network=0,SSH=0,RDS=0)
    for r in rows[:6]:print(r['key'],r['detail_json'])

def seal():
    log('TECHNICAL_FIX',detail='Read-only PowerShell display initially had an empty-pipe parser error; assigned foreach output to a variable and display succeeded. No source/output scientific values changed.')
    entries=[json.loads(s) for s in (OUT/'execution.jsonl').read_text(encoding='utf-8').splitlines()]
    first={}
    for e in entries:
        if e['event']=='INPUT_READ':first.setdefault(e['path'],e)
    scientific=[];administrative=[]
    for p,e in first.items():
        now=sha(ROOT/p);item=dict(path=p,bytes=(ROOT/p).stat().st_size,pre_sha256=e['sha256'],post_sha256=now,unchanged=now==e['sha256'])
        if p in ['STATUS.md','AGENTS.md','PROJECT_CURRENT.md']:administrative.append(item)
        else:scientific.append(item);assert item['unchanged'],p
    with (OUT/'method_competing_evidence.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
    counts=Counter(r['row_type'] for r in rows);assert counts==dict(cell=6,context=55,method=1)
    contexts=[r for r in rows if r['row_type']=='context'];grains=Counter(r['grain'] for r in contexts)
    assert grains==dict(same_sample_cluster=46,same_cohort_cluster_fallback=5,all_cluster_cross_source_fallback=4)
    totals={}
    for r in contexts:totals[r['sample_key']]=totals.get(r['sample_key'],0)+json.loads(r['detail_json'])['same_sample_cluster_n']
    assert sorted(totals.values())==[6,170,177,629,641]
    # Independent arithmetic identity: weighted count sum equals stored top support.
    maxerr=0
    for r in rows:
        if r['row_type']!='cell':continue
        d=json.loads(r['detail_json']);support=sum(n['weight']*n['reference_votes'].get(d['label'],0)/5 for n in d['neighbors'])
        err=abs(support-float(d['support']));maxerr=max(maxerr,err);assert err<1e-12
        assert len(d['neighbors'])==5 and d['neighbors'][0]['is_self']
    log('COMPLETE',pid=os.getpid(),status='EXECUTION COMPLETE / ANNOTATION METHOD CHECK / AWAITING CONTROLLER REVIEW',qc='executor checks satisfied; not Controller PASS',science_inputs_unchanged=len(scientific),row_types=dict(counts),context_grains=dict(grains),sample_CD8_totals=totals,max_independent_support_error=maxerr,network=0,SSH=0,RDS=0,new_scoring=0,new_mapping=0,recommendation_executed=False)
    outputs=[]
    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.name!='manifest.json':outputs.append(dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
    script=Path(__file__).resolve()
    manifest=dict(task='HUMAN-TPEX-ANNOTATION-CHECK-01',status='EXECUTION COMPLETE / ANNOTATION METHOD CHECK / AWAITING CONTROLLER REVIEW',created_utc=datetime.now(timezone.utc).isoformat(),scientific_inputs=scientific,administrative=administrative,outputs=outputs,script=dict(path=script.relative_to(ROOT).as_posix(),sha256=sha(script)),QC=dict(row_types=dict(counts),context_grains=dict(grains),sample_CD8_totals=totals,support_max_error=maxerr,scientific_hashes_unchanged=True),prohibited_operations=dict(network=0,SSH=0,RDS=0,new_scoring=0,new_matching=0,new_mapping=0,new_clustering=0,DE=0,disease=0,mouse=0),RDS_integrity='Prior accepted receipts only; not read or rehashed this task',recommendation_executed=False)
    p=OUT/'manifest.json';assert not p.exists();p.write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(dict(manifest_sha256=sha(p),science_inputs=len(scientific),outputs=len(outputs),QC=manifest['QC']),ensure_ascii=False))

if __name__=='__main__':
    if sys.argv[1]=='start':start()
    elif sys.argv[1]=='compute':compute()
    elif sys.argv[1]=='seal':seal()
    elif sys.argv[1]=='readlines':
        p=use(sys.argv[2]);a=int(sys.argv[3]);b=int(sys.argv[4])
        for n,line in enumerate(p.read_text(encoding='utf-8-sig').splitlines(),1):
            if a<=n<=b:print(str(n)+': '+line)
    elif sys.argv[1]=='read':
        for arg in sys.argv[2:]:
            p=use(arg);print('\nSOURCE '+str(p))
            for n,line in enumerate(p.read_text(encoding='utf-8-sig').splitlines(),1):print(str(n)+': '+line)
