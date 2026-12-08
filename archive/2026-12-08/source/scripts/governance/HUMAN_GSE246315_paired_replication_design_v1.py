"""Read-only readiness reconciliation and design sealing; NEVER fits a model."""
from pathlib import Path
import csv, hashlib, json, sys
from collections import Counter
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
OLD = 'HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01'
NEW = 'HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01'
T = ROOT / 'results/tables'
D = ROOT / 'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/design'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024), b''): h.update(b)
    return h.hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f))
def old(s): return T / f'{OLD}_{s}_v1.csv'
def put(p, obj):
    if p.exists(): raise FileExistsError(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
def csvput(p, rows):
    if p.exists(): raise FileExistsError(p)
    with p.open('w', encoding='utf-8', newline='') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
def yes(v): return str(v).upper()=='TRUE'
def relative(p): return p.relative_to(ROOT).as_posix()

def review():
    D.mkdir(parents=True,exist_ok=True)
    if (D/'review_receipt.json').exists(): raise RuntimeError('Review already exists; do not rerun.')
    qa=[]
    def check(name, ok, detail=''):
        qa.append(dict(check=name,PASS=bool(ok),detail=str(detail)))
        if not ok: raise AssertionError((name,detail))
    manifest=old('output_manifest')
    check('parent_manifest_identity',sha(manifest)=='3b783da00102396913b5796c0a2da450c4ae674b339bc18bcf86183d0f576114')
    rows=read(manifest); check('manifest_142_unique',len(rows)==len({r['path'] for r in rows})==142)
    for r in rows:
        p=ROOT/r['path']
        check('artifact:'+r['path'],p.is_file() and p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'])
    integrity=read(old('input_post_integrity'))
    check('85_pre_post_receipts',len(integrity)==85 and all(yes(r['PASS']) and r['expected_sha256']==r['actual_sha256'] for r in integrity),
          'Reused historical byte-hash receipts; not a fresh read of 12 original large matrices.')
    num=read(old('independent_readback_QA'))
    check('3424_historical_numeric_receipts',len(num)==3424 and all(yes(r['PASS']) for r in num), 'No repeated full raw-count accumulation.')
    cells=read(old('cell_rule_sidecar')); bykey={r['cell_key']:r for r in cells}
    check('entry_unique',len(cells)==len(bykey)==12818)
    check('layers',dict(Counter(r['layer'] for r in cells))==dict(A=1601,B=1924,C=4732,U=4561))
    readiness=read(old('patient_comparison_readiness'))
    depth={(r['cell_key'],r['contrast']):yes(r['within_reference_both_marginal_ranges']) for r in read(old('depth_cell_eligibility'))}
    verified=[]
    for r in readiness:
        c=[x for x in cells if x['patient_unit']==r['patient_unit'] and yes(x['in_primary_background'])]
        a=[x for x in c if x['layer'] in ('A','B')]
        ref=[x for x in c if x['layer'] in (('C','U') if r['contrast']=='primary' else ('U',))]
        nd=sum(depth[(x['cell_key'],r['contrast'])] for x in a)
        vals=(len(c),len(a),len(ref),nd,len(a)>=5 and len(ref)>=10,nd>=5 and len(ref)>=10)
        reported=(int(r['n_state']),int(r['n_candidate']),int(r['n_reference']),int(r['candidate_after_depth']),yes(r['eligible']),yes(r['depth_count_eligible']))
        check('patient_counts:'+r['patient_unit']+':'+r['contrast'],vals==reported)
        verified.append(dict(patient_unit=r['patient_unit'],gsm=r['gsm'],contrast=r['contrast'],candidate=len(a),reference=len(ref),depth_candidate=nd,eligible=vals[4],depth_eligible=vals[5]))
    main=[r for r in verified if r['contrast']=='primary' and r['eligible']]
    u=[r for r in verified if r['contrast']=='U_sensitivity' and r['eligible']]
    expected_main={3,6,7,8,9,10,11,12}; expected_u=expected_main-{11}
    check('main_patients',{int(r['patient_unit'].split('_')[-1]) for r in main}==expected_main)
    check('U_patients',{int(r['patient_unit'].split('_')[-1]) for r in u}==expected_u)
    def sums(rr): return [len(rr),sum(r['candidate'] for r in rr),sum(r['reference'] for r in rr),sum(r['depth_candidate'] for r in rr)]
    check('main_summary',sums(main)==[8,1578,636,1520])
    check('U_summary',sums(u)==[7,1550,605,1471])
    matched=[r for r in main if r['patient_unit'] in {x['patient_unit'] for x in u}]
    check('matched_seven_primary',sums(matched)[:3]==[7,1550,624])
    primarykeys={r['patient_unit'] for r in main}
    rc=Counter(r['layer'] for r in cells if r['patient_unit'] in primarykeys and yes(r['in_primary_background']) and r['layer'] in ('C','U'))
    check('primary_reference_U614_C22',rc==Counter(U=614,C=22))
    lib=read(old('pseudobulk_library_design'));check('library_30_unique',len(lib)==len({r['library'] for r in lib})==30)
    for r in lib:
        pop=[x for x in cells if x['patient_unit']==r['patient_unit'] and yes(x['in_primary_background']) and
             ((x['layer'] in ('A','B')) if r['arm']=='candidate' else (x['layer'] in (('C','U') if r['contrast']=='primary' else ('U',))))]
        check('library:'+r['library'],len(pop)==int(r['n_cells']) and sum(int(x['full_gene_UMI']) for x in pop)==int(r['total_UMI']))
    original=read(T/'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_all_gene_effects_v1.csv')
    family=[r for r in original if yes(r['primary_family'])]
    targets=[r for r in original if yes(r['report_flag'])]
    check('frozen_original_853_and_19',len(family)==853 and len(targets)==19)
    check('original_19_directions',sum(float(r['logFC'])>0 for r in targets)==4)
    mapping=read(T/'HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_gene_coverage_v1.csv')
    mappings={r['source_feature_id']:r for r in mapping if r['source_feature_id'] not in ('NA','')}
    check('845_of_853_mapped',sum(yes(mappings[r['feature_id']]['feature_present']) for r in family)==845)
    check('19_mapped',all(yes(mappings[r['feature_id']]['feature_present']) for r in targets))
    endpoints=[]
    for r in family:
        m=mappings[r['feature_id']]
        endpoints.append(dict(source_feature_id=r['feature_id'],source_symbol=r['submitted_symbol'],target_feature_ids=m['target_feature_ids'],mapping_status=m['mapping_status'],feature_present=m['feature_present'],frozen_logFC=r['logFC'],frozen_FDR=r['FDR'],fixed19=yes(r['report_flag']),fixed33=float(r['FDR'])<.05,expected_direction='UP' if float(r['logFC'])>0 else 'DOWN',external_effect='NOT_EXECUTED'))
    check('fixed33_preserved',sum(r['fixed33'] for r in endpoints)==33)
    csvput(T/f'{NEW}_readiness_review_checks_v1.csv',qa)
    csvput(T/f'{NEW}_patient_design_v1.csv',verified)
    csvput(T/f'{NEW}_frozen_gene_endpoints_v1.csv',endpoints)
    for name in ['PROJECT_CURRENT.md','STATUS.md']:
        p=D/(name+'.before');p.write_bytes((ROOT/name).read_bytes())
    put(D/'review_receipt.json',dict(at=datetime.now(timezone.utc).isoformat(),review='PASS_WITH_DEPTH_AND_STATE_TRANSFER_LIMITATIONS',checks=len(qa),all_pass=True,parent_manifest_sha256=sha(manifest),main=sums(main),U=sums(u),matched_seven=sums(matched)[:3],original_19=19,original_853=853,mapped=845,DE_run=False,large_original_counts_rehashed=False))
    print(json.dumps(json.loads((D/'review_receipt.json').read_text(encoding='utf-8')),ensure_ascii=False))

def seal():
    receipt=json.loads((D/'review_receipt.json').read_text(encoding='utf-8'));assert receipt['all_pass']
    book=ROOT/f'reports/tasks/{NEW}_executor_task_v1.md'
    report=ROOT/f'reports/{NEW}_readiness_acceptance_and_design_v1.md'
    refs=[old('output_manifest'),old('cell_rule_sidecar'),old('patient_comparison_readiness'),old('depth_cell_eligibility'),old('pseudobulk_library_design'),old('gene_standardization'),old('patient_thresholds'),old('input_post_integrity'),old('independent_readback_QA'),T/'HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_gene_coverage_v1.csv',T/'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_all_gene_effects_v1.csv',T/'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_S1_depth_overlap_all_gene_effects_v1.csv',T/'HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_U_primary_all_gene_effects_v1.csv',T/'HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_selection_evidence_feature_inventory_v1.csv',ROOT/'scripts/atlas/HUMAN_GSE253903_patient_function_analysis_v1.R',ROOT/'reports/tasks/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_executor_task_v1.md',ROOT/'reports/tasks/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_executor_task_v1.md',ROOT/f'reports/{OLD}_executor_evidence_v1.md',ROOT/f'reports/tasks/{OLD}_executor_task_v1.md']
    # Bind all cached entry matrices/features/metadata and the 30-library aggregate without scientific reprocessing.
    for r in read(old('output_manifest')):
        p=ROOT/r['path']
        if p.name in ('entry_full_raw_counts.npz','entry_metadata.csv','features.tsv','raw_pseudobulk_inputs.csv.gz'): refs.append(p)
    refs += [T/f'{NEW}_patient_design_v1.csv',T/f'{NEW}_frozen_gene_endpoints_v1.csv']
    refs=list(dict.fromkeys(refs))
    rows=[dict(path=relative(p),bytes=p.stat().st_size,sha256=sha(p)) for p in refs]
    csvput(T/f'{NEW}_design_inputs_v1.csv',rows)
    controls=[book,report,T/f'{NEW}_design_inputs_v1.csv',T/f'{NEW}_readiness_review_checks_v1.csv',D/'review_receipt.json',Path(__file__).resolve()]
    freeze=dict(task=NEW,status='DESIGN FROZEN / NOT STARTED / EXECUTION NOT AUTHORIZED',at=datetime.now(timezone.utc).isoformat(),taskbook_sha256=sha(book),inputs=len(rows),control_artifacts=[dict(path=relative(p),bytes=p.stat().st_size,sha256=sha(p)) for p in controls],primary_patients=8,U_patients=7,fits_planned=12,scientific_execution=False)
    put(T/f'{NEW}_design_freeze_v1.json',freeze)
    print(json.dumps(freeze,ensure_ascii=False,indent=2))

if __name__=='__main__':
    {'review':review,'seal':seal}[sys.argv[1]]()
