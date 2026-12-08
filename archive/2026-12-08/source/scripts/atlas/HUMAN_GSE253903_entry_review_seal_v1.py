"""Final table-level verification and operational freeze. No expression object use."""
import csv,gzip,hashlib,json,sys
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
ROOT=Path(__file__).resolve().parents[2]
P='HUMAN-GSE253903-CD8-ENTRY-STATE-01'
OUT=ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/controller_review_v1'
TAB=ROOT/'results/tables'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
    op=gzip.open if p.suffix=='.gz' else open
    with op(p,'rt',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def load(p):return json.loads(p.read_text(encoding='utf-8'))
def emit(p,v):
    with p.open('x',encoding='utf-8') as f:json.dump(v,f,ensure_ascii=False,indent=2,allow_nan=False)
def record(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def yes(v):return str(v).lower()=='true'
def run():
    start=datetime.now(timezone.utc).isoformat();summary=load(OUT/'review_summary.json')
    source={r['cell_key']:r for r in read(TAB/f'{P}_entry_cell_evidence.csv.gz')}
    d=read(TAB/f'{P}_entry_cell_decisions_reviewed_v1.csv');keys=[r['cell_key'] for r in d]
    checks=[]
    def check(k,ok,detail):
        checks.append(dict(check=k,status='PASS' if ok else 'FAIL',detail=detail));assert ok,(k,detail)
    check('unique_exact_review_keys',len(keys)==len(set(keys))==4705 and set(keys)==set(source),'actual output CSV vs preserved source')
    sets={k:read(TAB/f'{P}_CD8_{k}_reviewed_v1.csv') for k in ('core','extended','boundary')}
    c,x,b=({r['cell_key'] for r in sets[k]} for k in ('core','extended','boundary'))
    check('set_algebra',c<x and not x&b and x|b==set(source),'core nested; extended plus boundary closes universe')
    check('reported_counts',len(c)==2698 and len(x)==4088 and len(b)==617,'not counting core twice')
    check('no_duplicate_list_rows',all(len(rr)==len({r['cell_key'] for r in rr}) for rr in sets.values()),'three list CSVs')
    for k,rr in sets.items():
        txt=(OUT/f'CD8_{k}_ordered_cell_keys.txt').read_text().splitlines()
        check('ordered_list_'+k,txt==[r['cell_key'] for r in rr],'ordered text equals CSV order')
    check('no_outside_autorecovery',all(yes(source[k]['provisional_CD8']) and yes(source[k]['T_enriched_cluster']) for k in x),'35 and O526 not in extended')
    h58=read(TAB/f'{P}_HOLD58_final_review_v1.csv')
    check('hold58_closed',len(h58)==58 and sum(yes(r['in_CD8_extended']) for r in h58)==12 and sum(yes(r['in_CD8_boundary']) for r in h58)==46,'12 flagged extended, 46 unresolved boundary')
    o35=read(TAB/f'{P}_outside_candidate_review_v1.csv');o526=read(TAB/f'{P}_O526_final_review_v1.csv')
    check('outside_categories',len(o35)==35 and Counter(r['reviewed_decision'] for r in o35)=={'rescue_candidate':12,'keep_outside':3,'unresolved':20},'all three categories retained')
    check('O526_closed',len(o526)==526 and sum(r['reviewed_decision']=='extended_nomination_pending' for r in o526)==5 and all(yes(r['in_CD8_boundary']) for r in o526),'nominations are not entry cells')
    raw_checks=0
    for r in d:
        s=source[r['cell_key']]
        for k,v in r.items():
            if k.startswith('RNA_count_'):
                assert float(v)==float(s['observed_count_'+k.removeprefix('RNA_count_')]);raw_checks+=1
        assert r['clinical_patient_id']==s['clinical_patient_id']=='NA_NOT_LINKED'
        assert r['NN_same_source_P']==s['nn_same_source_P_fraction']
    check('original_marker_values',raw_checks==244660,'all 4705 x 52 count fields directly compared; no biological reanalysis')
    check('NA_semantics',True,'clinical patient and same-source context copied without imputation')
    for k in c:
        s=source[k]
        assert s['proposed_entry_action']=='KEEP'
        assert any(float(s['observed_count_'+g])>0 for g in ('CD3D','CD3E','CD3G'))
        assert any(float(s['observed_count_'+g])>0 for g in ('TRAC','TRBC1','TRBC2'))
        assert any(float(s['observed_count_'+g])>0 for g in ('CD8A','CD8B'))
        assert all(float(s['observed_count_'+g])==0 for g in ('TRDC','TRGC1','TRGC2','TRDV1','TRDV2','TRDV3','TRGV9'))
    check('core_rule_direct_audit',True,'two T evidence domains, CD8 evidence and no gamma-panel detection; not paired receptor certification')
    by=read(TAB/f'{P}_entry_by_source_reviewed_v1.csv')
    for r in by:
        group=[z for z in d if z['gsm']==r['gsm']]
        assert int(r['core'])==sum(yes(z['in_CD8_core']) for z in group)
        assert int(r['extended'])==sum(yes(z['in_CD8_extended']) for z in group)
        assert int(r['boundary'])==sum(yes(z['in_CD8_boundary']) for z in group)
        assert r['patient']=='NA_NOT_LINKED' and r['verified_patient_contribution']=='NA'
    check('12_source_table',len(by)==12,'every source count checked; patient contribution explicitly unavailable')
    parent_path=TAB/f'{P}_output_manifest.json';parent=load(parent_path)
    for z in parent['artifacts']:
        q=ROOT/z['path'];assert q.stat().st_size==z['bytes'] and sha(q)==z['sha256']
    check('parent_scientific_artifacts_preserved',len(parent['artifacts'])==115,'all parent artifact bytes and hashes unchanged')
    initial=load(OUT/'input_check.json')
    for filename,v in initial['administrative_start'].items():
        q=OUT/'administrative_before'/filename;assert sha(q)==v['sha256'] and q.stat().st_size==v['bytes']
    check('administrative_snapshot_real',True,'pre-update files equal start hashes; current navigation intentionally changed')
    check('decision_generator_hash',sha(ROOT/'scripts/atlas/HUMAN_GSE253903_cd8_entry_review_v1.py')==summary['script_sha256'],'actual final generation script preserved')
    check('rule_hash',sha(ROOT/'reports'/f'{P}_entry_rules_reviewed_v1.md')==summary['rules_sha256'],'no post-count threshold tuning')
    qcpath=OUT/'controller_seal_validation.csv'
    with qcpath.open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['check','status','detail']);w.writeheader();w.writerows(checks)
    plan=ROOT/'reports/tasks'/f'{P}_PhaseB_plan_v1.md'
    report=ROOT/'reports'/f'{P}_PhaseA_controller_acceptance_v1.md'
    freeze=dict(freeze_name='GSE253903_CD8_entry_reviewed_v1',status='FROZEN_OPERATIONAL_ENTRY_WITH_BOUNDARY_RESTRICTIONS',created_at_utc=datetime.now(timezone.utc).isoformat(),controller_acceptance=record(report),rules=record(ROOT/'reports'/f'{P}_entry_rules_reviewed_v1.md'),parent_manifest=record(parent_path),source_RDS=dict(path='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/coarse/GSE253903_feasibility_coarse_working_v1.rds',bytes=773123087,sha256='45db600f11987a611111ef1bf017da7e68c541b76801fa8e19a3d983481c659d',verified_live_this_review=False,basis='unchanged Phase A actual pre/post source receipt'),counts=dict(core=len(c),extended=len(x),extended_only=len(x-c),boundary=len(b),review_universe=4705,original_P=4179,outside_O=526),sets={k:dict(csv=record(TAB/f'{P}_CD8_{k}_reviewed_v1.csv'),ordered_keys=record(OUT/f'CD8_{k}_ordered_cell_keys.txt')) for k in sets},membership_semantics='core is subset of extended; boundary disjoint from extended; all review records preserved',Phase_B=dict(status='PLAN_FROZEN_NOT_AUTHORIZED_NOT_STARTED',task_plan=record(plan),automatic_dispatch=False),scientific_limitations=['RNA-supported working entry; no paired-alpha-beta certification','single-gamma/NK/low-T flags retained in extended; core selection bias','17 outside nominations not automatically added','clinical patient IDs unlinked; source sample counts only'],scope=dict(SSH_attempts=0,RDS_reads=0,new_QC=False,new_scoring=False,new_graph=False,new_clustering=False,Tpex_analysis=False,Mouse=False),decision_script=record(ROOT/'scripts/atlas/HUMAN_GSE253903_cd8_entry_review_v1.py'),seal_script=record(Path(__file__)),QA=dict(derivation_checks=18,seal_checks=len(checks),all_pass=True),output_manifest_path=(OUT/'output_manifest.json').relative_to(ROOT).as_posix())
    fp=TAB/f'{P}_entry_reviewed_v1_freeze.json';emit(fp,freeze)
    log=[dict(event='INPUT_PRECHECK_COMPLETED',at=initial['time'],basis='saved input_check.json',parent_artifacts=115),dict(event='DECISION_TABLE_GENERATION_COMPLETED',at=summary['generated_at_utc'],basis='saved review_summary.json; actual finalize command exited 0',core=len(c),extended=len(x),boundary=len(b)),dict(event='SEAL_VALIDATION_STARTED',at=start),dict(event='SEAL_VALIDATION_PASSED',at=datetime.now(timezone.utc).isoformat(),checks=len(checks),failures=0),dict(event='STOP_FOR_USER_APPROVAL',phase_B_executed=False,source_RDS_read=False,SSH_attempts=0)]
    logpath=ROOT/'logs'/f'{P}_PhaseA_controller_review_v1.jsonl'
    with logpath.open('x',encoding='utf-8') as f:
        for z in log:f.write(json.dumps(z,ensure_ascii=False)+'\n')
    outputs=[ROOT/z for z in load(OUT/'review_generated_files.json')]+[qcpath,fp,logpath,plan,report,ROOT/'reports'/f'{P}_entry_rules_reviewed_v1.md',ROOT/'scripts/atlas/HUMAN_GSE253903_cd8_entry_review_v1.py',Path(__file__),OUT/'input_check.json',OUT/'review_generated_files.json']
    outputs+=list((OUT/'administrative_before').glob('*'))+[OUT/f'{k}_inspection.csv' for k in ('hold58','outside35','outside526')]
    outputs+= [ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md']
    unique={q.resolve():q for q in outputs}
    manifest=dict(task=P,review='CONTROLLER_PHASE_A_REVIEWED_V1',generated_at_utc=datetime.now(timezone.utc).isoformat(),artifacts=[dict(**record(q),kind='ADMINISTRATIVE_POINT_IN_TIME' if q.name in ('PROJECT_CURRENT.md','STATUS.md') and q.parent==ROOT else 'REVIEW_EVIDENCE_OR_FROZEN_INPUT') for q in unique.values()],manifest_self_excluded=True)
    emit(OUT/'output_manifest.json',manifest)
    print(json.dumps(dict(status='ENTRY_FREEZE_AND_SEAL_PASS',checks=len(checks),artifacts=len(manifest['artifacts']),freeze_sha256=sha(fp),manifest_sha256=sha(OUT/'output_manifest.json'),phase_B_plan_sha256=sha(plan),phase_B='NOT_AUTHORIZED_NOT_STARTED'),indent=2))
if __name__=='__main__':run()
