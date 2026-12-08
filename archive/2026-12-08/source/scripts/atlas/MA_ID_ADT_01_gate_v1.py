"""Design freeze then bounded metadata-only ADT gate. Does not analyze ADT values."""
import csv, hashlib, json, sys
from pathlib import Path
from collections import Counter, defaultdict
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/'results/MA_ID_ADT_01_v1/run01'
FREEZE = ROOT/'results/tables/MA-ID-ADT-01_task_freeze_v1.json'
TASK = 'reports/tasks/MA-ID-ADT-01_executor_task_v1.md'
FLAGS = 'results/MA_R2_v1/run01/tables/S1_flags_readonly.csv'
CW = 'results/MA_L1_v1/run02/MA_L1_v1_barcode_crosswalk.csv'
PANEL = 'results/tables/MA-L1_feature_inventory_v1.csv'
RAW = 'results/tables/MA-L1_input_manifest_v1.csv'
SOURCES = 'results/MA_U1_v1/run01/MA_U1_v1_source_mapping.csv'
INPUTS = [TASK,FLAGS,CW,PANEL,RAW,SOURCES,'STATUS.md',
 'results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv',
 'results/MA_ID_A1_v1/run01/tables/evidence_availability.csv',
 'results/MA_ID_A1_v1/run01/tables/permitted_CD8_key_projection.csv',
 'results/tables/MA-U1_source_identifier_overlay_v1.csv',
 'reports/MA-U1_controller_acceptance_v1.md','reports/MA-L1_run02_controller_acceptance.md',
 'reports/MA-F1_controller_closure_v1.md','results/tables/MA-F1_reviewed_freeze_v1.json',
 'results/MA_L1_v1/run02/MA_L1_v1_output_manifest.csv',
 'reports/MA-ID-A1_controller_acceptance_v1.md',
 'reports/MA-ID-TCR-B1_controller_acceptance_v1.md','results/tables/MA-ID-TCR-B1_reviewed_freeze_v1.json',
 'scripts/atlas/MA_ID_ADT_01_gate_v1.py','scripts/atlas/MA_ID_ADT_01_remote_metadata_v1.py']

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b)
    return h.hexdigest()
def rows(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def js(p, d):
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('x',encoding='utf-8') as f:json.dump(d,f,ensure_ascii=False,indent=2)
def table(name,d):
    assert d, name
    p=OUT/'tables'/name;p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(d[0]));w.writeheader();w.writerows(d)
def stamp():return datetime.now(timezone.utc).isoformat()
def truth(r,k):return str(r.get(k,'NA')).lower()=='true'
def false(r,k):return str(r.get(k,'NA')).lower()=='false'
def views(r):
    J=truth(r,'joint_flag')
    return dict(J=J,N=not J and truth(r,'naive_Tcm_high') and false(r,'checkpoint_context_high'),
      M=not J and any(truth(r,k) for k in ['memory_support_high','GZMK_associated_high']) and all(false(r,k) for k in ['checkpoint_context_high','activation_context_high','IEG_stress_high']),
      A=not J and truth(r,'activation_context_high') and any(truth(r,k) for k in ['memory_preservation_high','memory_support_high','GZMK_associated_high']),
      boundary=any(truth(r,k) for k in ['original_mixed','original_ambient','NK_boundary_high','innate_like_boundary_high','myeloid_boundary_high','CD4_Treg_boundary_high','IFN_response_high','IEG_stress_high','cycling_high']),
      Wang70=truth(r,'Wang70'),mixed=truth(r,'original_mixed'),ambient=truth(r,'original_ambient'))

def freeze():
    assert not FREEZE.exists() and not OUT.exists(), 'NO OVERWRITE'
    # Verify canonical parent references before freezing newly scoped inputs.
    parent=json.loads((ROOT/'results/tables/MA-F1_reviewed_freeze_v1.json').read_text(encoding='utf-8-sig'))
    for r in parent['entries']:
        if r['path'] in INPUTS and r['path'] != 'STATUS.md':
            assert sha(ROOT/r['path'])==r['sha256'], 'PARENT CONFLICT '+r['path']
    accepted=rows(ROOT/'results/MA_L1_v1/run02/MA_L1_v1_output_manifest.csv')
    rec=[r for r in accepted if r['path'].endswith('/MA_L1_v1_barcode_crosswalk.csv')]
    assert len(rec)==1 and sha(ROOT/CW)==rec[0]['sha256']
    entries=[dict(path=p,bytes=(ROOT/p).stat().st_size,sha256=sha(ROOT/p)) for p in INPUTS]
    js(FREEZE,dict(task='MA-ID-ADT-01',utc=stamp(),status='DESIGN_FROZEN_CONDITIONAL_EXECUTION_AUTHORIZED',
       taskbook_sha256=sha(ROOT/TASK),inputs=entries,gate=dict(joint_positive_units_min=2,reference_min=5,
       per_comparison_units_min=2,comparisons=['N','M','A'],panel_required=['CD279','CD62L','CD127']),
       numerical_ADT_read=False,scope='G0/G1 before any G2 numeric read; no source expansion'))
    # Source-only keys; joint/RNA views are not included in the remote audit control.
    js(OUT/'control.json',dict(raw_files=rows(ROOT/RAW),feature_inventory=rows(ROOT/PANEL),
       crosswalk=rows(ROOT/CW),freeze_sha256=sha(FREEZE)))
    print(json.dumps(dict(status='DESIGN_FROZEN',taskbook_sha256=sha(ROOT/TASK),freeze_sha256=sha(FREEZE),inputs=len(entries))))

def gate():
    x=json.loads(FREEZE.read_text(encoding='utf-8'));integrity=[];qc=[]
    def check(k,ok,detail=''):
        qc.append(dict(check=k,status='PASS' if ok else 'FAIL',detail=str(detail)))
        assert ok,k+': '+str(detail)
    for r in x['inputs']:
        h=sha(ROOT/r['path']);n=(ROOT/r['path']).stat().st_size
        check('input '+r['path'],h==r['sha256'] and n==r['bytes'])
        integrity.append(dict(**r,post_sha256=h,unchanged=True))
    receipt=json.loads((OUT/'remote_metadata_receipt.json').read_text())
    check('remote control',receipt['control_sha256']==sha(OUT/'control.json'))
    check('remote script',receipt['script_sha256']==sha(ROOT/'scripts/atlas/MA_ID_ADT_01_remote_metadata_v1.py'))
    check('host',receipt['host']=='staru06-server',receipt['host'])
    check('no numerical matrix read',receipt['matrix_numeric_read'] is False)
    raw=[r for l in receipt['libraries'] for r in l['raw_files']]
    check('raw files',len(raw)==9 and all(r['status']=='PASS' for r in raw))
    f=rows(ROOT/FLAGS);c=rows(ROOT/CW);p=rows(ROOT/PANEL);s=rows(ROOT/SOURCES)
    check('universe',len(f)==1757 and len({r['cell_key'] for r in f})==1757)
    check('8 clusters',len({r['cluster'] for r in f})==8)
    check('13 joint',sum(truth(r,'joint_flag') for r in f)==13)
    check('70 flag',sum(truth(r,'Wang70') for r in f)==70)
    original=rows(ROOT/'results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv')
    orig={r['cell_key']:r for r in original}
    check('original S1 cell universe',set(orig)=={r['cell_key'] for r in f})
    check('original joint unchanged',all(truth(r,'joint_flag')==truth(orig[r['cell_key']],'joint_flag') for r in f))
    check('crosswalk unique cell',len({r['cell_key'] for r in c})==len(c))
    check('crosswalk unique namespaced raw key',len({r['join_key'] for r in c})==len(c))
    cmap={r['cell_key']:r for r in c};mapped=[];coverage=[];unitdata=defaultdict(list)
    for r in f:
        m=cmap.get(r['cell_key']);v=views(r)
        if m:
            check('mapped metadata '+r['cell_key'],m['dataset']==r['cohort'] and m['biological_unit']==r['registered_unit'])
            mapped.append(r)
        coverage.append(dict(cell_key=r['cell_key'],cohort=r['cohort'],unit=r['registered_unit'],tissue=r['tissue'],cluster=r['cluster'],
            **v,library=m['library'] if m else 'NA',raw_barcode=m['raw_barcode'] if m else 'NA',
            mapping_status='EXACT_LINKED_ADT' if m else 'NOT_EVALUATED_NO_LINKED_ASSAY',
            protein_result='NOT_EVALUATED_INPUT_GATE',protein_zero_call='NA'))
        unitdata[(r['cohort'],r['registered_unit'],r['tissue'])].append((r,m,v))
    check('607 aligned CD8',len(mapped)==607)
    cohorts=[];units=[];refs=[];states=[]
    for cohort in sorted({r['cohort'] for r in f}):
        z=[r for r in coverage if r['cohort']==cohort]
        cohorts.append(dict(cohort=cohort,CD8=len(z),ADT_mapped=sum(r['library']!='NA' for r in z),joint=sum(r['J'] for r in z),
           joint_ADT_mapped=sum(r['J'] and r['library']!='NA' for r in z),protein_values_read=False))
        for v in ['J','N','M','A','boundary','Wang70','mixed','ambient']:
            states.append(dict(cohort=cohort,view=v,total=sum(r[v] for r in z),ADT_mapped=sum(r[v] and r['library']!='NA' for r in z),
                          note='Nonexclusive frozen RNA views; NA is not FALSE evidence'))
    for (co,un,ti),z in sorted(unitdata.items()):
        source=[r for r in s if r['cohort_id']==co and r['registered_unit_id']==un]
        check('MA-U1 registered unit '+un,len(source)>0)
        d=dict(cohort=co,unit=un,tissue=ti,CD8=len(z),ADT_mapped=sum(m is not None for r,m,v in z),
            joint=sum(v['J'] for r,m,v in z),joint_ADT_mapped=sum(v['J'] and m is not None for r,m,v in z),
            mapped_libraries='|'.join(sorted({m['library'] for r,m,v in z if m})),
            independent_collection='|'.join(sorted({r['independent_collection_id'] for r in source})),unit_semantics='MA-U1 registered pool/source; not mouse n')
        units.append(d)
        for view in ['N','M','A']:
            n=sum(v[view] and m is not None for r,m,v in z)
            refs.append(dict(cohort=co,unit=un,tissue=ti,comparison='J_vs_'+view,J_ADT=d['joint_ADT_mapped'],reference_ADT=n,
               eligible=d['joint_ADT_mapped']>=1 and n>=5,reference_min=5))
    marker_scope={'CD279':'checkpoint_context','CD62L':'naive_memory_context','CD127':'memory_survival_context',
      'Sca1':'supportive_not_specific','CD49d':'supportive_memory_activation','CX3CR1':'supportive_effector_context',
      'CD103':'supportive_tissue_context'}
    panel=[];panel_sets={}
    for lib in ['G3','G4','F7']:
        actual=[r for r in p if r['library']==lib and not r['feature_id'].startswith('Hashtag')]
        panel_sets[lib]={r['feature_id'] for r in actual}
        for r in actual:panel.append(dict(**r,interpretation_scope=marker_scope.get(r['feature_id'],'NORMALIZATION_OR_LINEAGE_ONLY'),
                            actual_panel_status='FEATURE_VERIFIED',value_read=False))
        for marker in ['CD279','CD62L','CD127','Sca1','CD49d','CX3CR1','CD103','TCF1','TOX','CD44','CD69','CD25','SLAMF6','TIM3']:
            if marker not in panel_sets[lib]:
                panel.append(dict(accession='GSE182950' if lib=='F7' else 'GSE251907',library=lib,row_index_1based='NA',
                  feature_id=marker,feature_name='NA',feature_type='NA',interpretation_scope='AVAILABILITY_ONLY_NO_EXPANSION',
                  actual_panel_status='NOT_MEASURED',value_read=False))
    joint=[r for r in coverage if r['J']];jm=[r for r in joint if r['library']!='NA']
    j_units={(r['cohort'],r['unit']) for r in jm}
    gates=[dict(gate='JOINT_REGISTERED_UNIT_COVERAGE',observed=len(j_units),required='>=2',passed=len(j_units)>=2)]
    for view in ['N','M','A']:
        count=sum(r['eligible'] for r in refs if r['comparison']=='J_vs_'+view)
        gates.append(dict(gate='REFERENCE_'+view,observed=count,required='>=2 joint-positive units each with >=5 references',passed=count>=2))
    panelpass=bool(jm) and all({'CD279','CD62L','CD127'}<=panel_sets[r['library']] for r in jm)
    gates.append(dict(gate='DISCRIMINATING_PANEL',observed=str(panelpass),required='CD279+CD62L+CD127 in joint-mapped libraries',passed=panelpass))
    passed=all(r['passed'] for r in gates)
    summary=dict(task='MA-ID-ADT-01',utc=stamp(),execution='INPUT_GATE_COMPLETE',input_gate='PASS' if passed else 'FAIL_COVERAGE_OR_PANEL',
      status='READY_FOR_AUTHORIZED_MINIMAL_ANALYSIS' if passed else 'NO ADDITIONAL TARGET DISCRIMINATION / COVERAGE-LIMITED / COMPLETE',
      evidence_grade='NOT_YET_EVALUATED' if passed else 'F',TARGET_IDENTITY='NOT_ESTABLISHED',identity_improved=False,
      numerical_ADT_read=False,mouse_CD8=1757,joint=13,ADT_mapped=len(mapped),joint_ADT_mapped=len(jm),joint_registered_units=len(j_units),
      next='CONDITIONAL_G2_WITHIN_FROZEN_TASK_ONLY' if passed else 'STOP_NO_ADT_VALUES_OR_FURTHER_ANALYSIS',
      hypotheses='Not evidence for ordinary memory; not evidence against Tpex',
      unit_independence='Not upgraded beyond MA-U1; technical G3/G4 not independent',
      gate_failures=[r['gate'] for r in gates if not r['passed']])
    for name,data in [('input_integrity.csv',integrity),('raw_integrity.csv',raw),('cell_coverage.csv',coverage),
      ('cohort_coverage.csv',cohorts),('unit_coverage.csv',units),('reference_availability.csv',refs),('state_coverage.csv',states),
      ('joint13_availability.csv',joint),('panel_scope.csv',panel),('gate_checks.csv',gates),('qc_checks.csv',qc)]:table(name,data)
    table('unexecuted_analysis.csv',[dict(stage=k,status='NOT_EXECUTED',reason='G1_NOT_PASSED' if not passed else 'G1_PASSED_PENDING_G2',
        effect='NA',protein_result='NOT_EVALUATED') for k in ['joint_protein_values','N_M_A_comparisons','unit_sensitivity','protein_identity_grade_A_D']])
    # End-of-execution byte checks, not only pre-read checks.
    for r in x['inputs']:assert sha(ROOT/r['path'])==r['sha256'], 'POST HASH CONFLICT'
    js(OUT/'gate_summary.json',summary)
    with (OUT/'execution.log').open('x',encoding='utf-8') as log:log.write(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
    manifest=[]
    for pth in sorted(OUT.rglob('*')):
        if pth.is_file():manifest.append(dict(path=pth.relative_to(ROOT).as_posix(),bytes=pth.stat().st_size,sha256=sha(pth)))
    js(OUT/'output_manifest.json',dict(task='MA-ID-ADT-01',artifacts=manifest))
    print(json.dumps(summary,ensure_ascii=False))

if __name__=='__main__':
    {'freeze':freeze,'gate':gate}[sys.argv[1]]()
