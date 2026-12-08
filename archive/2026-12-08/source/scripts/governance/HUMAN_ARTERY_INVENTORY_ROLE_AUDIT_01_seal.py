"""Seal metadata-audit artifacts. No expression access, no project-state mutation."""
import csv,json,hashlib
from pathlib import Path
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-ARTERY-SINGLECELL-DATASET-INVENTORY-ROLE-AUDIT-01'
NEXT='HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01'
OUT=ROOT/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1'
TAB=ROOT/'results/tables';SRC=OUT/'sources';REP=ROOT/'reports'
stamp=datetime.now(timezone.utc).isoformat()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def row(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def writecsv(p,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def load(s):
    with (TAB/f'{TASK}_{s}_v1.csv').open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def writejson(p,o):p.write_text(json.dumps(o,ensure_ascii=False,indent=2),encoding='utf8')

taskbook=REP/'tasks'/f'{NEXT}_executor_task_v1.md'
freeze=TAB/f'{NEXT}_design_freeze_v1.json'
if freeze.exists():raise SystemExit('Design already sealed; do not overwrite or silently reseal')
controls=[taskbook,REP/f'{TASK}_review_memo_v1.md',REP/f'{TASK}_GSE253903_omission_v1.md',
    TAB/f'{TASK}_master_inventory_v1.csv',TAB/f'{TASK}_frozen_19_gene_register_v1.csv',
    SRC/'GSE246315_metadata.txt',SRC/'PMC11634783.xml',
    REP/'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_integrated_report_v1.md',
    TAB/'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_gene_patient_consistency_sensitivity_summary_v1.csv']
writejson(freeze,dict(task=NEXT,created_utc=stamp,status='DESIGN_FROZEN_NOT_DISPATCHED_NOT_STARTED',
    execution_authorized=False,actual_external_validation=False,mouse_started=False,pathway_started=False,
    taskbook=row(taskbook),frozen_inputs=[row(p) for p in controls],
    boundary='New12carotidGEXonly; futureexplicitexecutionauthorizationrequired; no currentmatrixdownloadoranalysis'))

source_rows=[row(p) for p in sorted(SRC.iterdir()) if p.is_file()]
writecsv(OUT/'source_file_manifest.csv',source_rows)
qc=[]
def check(name,cond,detail=''):
    qc.append(dict(check=name,result='PASS' if cond else 'FAIL',detail=detail))
master=load('master_inventory');roles=load('roles');gsms=load('GSM_sample_patient_ledger');fam=load('series_paper_patient_map');genes=load('frozen_19_gene_register')
check('50_GEO_RNA_resource_rows',len(master)==50)
check('Unique_dataset_rows',len({r['dataset_id'] for r in master})==50)
check('One_allowed_primary_role_per_resource',all(r['primary_role'] in {'PRIMARY_DISCOVERY_ATLAS','INFERENCE_COHORT','EXTERNAL_VALIDATION_COHORT','VASCULAR_BED_COMPARISON','DESCRIPTIVE_ONLY','EXCLUDE'} for r in master))
check('50_role_rows',len(roles)==50)
check('All_main_series_in_family_paper_map',set(r['dataset_id'] for r in master)<=set(r['child'] for r in fam))
check('All50have_official_metadata_and_url',all((ROOT/r['local_evidence']).exists() and r['source_url'].startswith('https://www.ncbi.nlm.nih.gov/geo/') for r in master))
check('253903_exact12GSM',len([r for r in gsms if r['dataset_id']=='GSE253903'])==12)
check('253902_6patients12modalGSM',len([r for r in gsms if r['dataset_id']=='GSE253902'])==12)
check('Unique_dataset_GSM_keys',len({(r['dataset_id'],r['gsm']) for r in gsms})==len(gsms))
check('Frozen19reportgenes_4up15down',len(genes)==19 and sum(r['frozen_direction']=='UP' for r in genes)==4)
check('Single_unique_next_priority',[(r['dataset_id']) for r in master if r['priority']=='P1_UNIQUE_NEXT']==['GSE246315'])
check('Old7existing_resources_registered',{'GSE314596','GSE131778','GSE198750','GSE317680','GSE184073','GSE218166','GSE253903'}<=set(r['dataset_id'] for r in master))
check('ATAC_spatial_bulk_not_mainRNA',not set(r['dataset_id'] for r in master)&{'GSE175621','GSE241346','GSE277170','GSE294466','GSE316390','GSE345146','GSE286575','GSE314851','GSE315246'})
pre=json.loads((OUT/'protected_local_inputs_before_build.json').read_text(encoding='utf8'))
for r in pre['files']:
    p=ROOT/r['path'];check('Protected_input:'+r['path'],p.stat().st_size==r['bytes'] and sha(p)==r['sha256'])
for p in TAB.glob(f'{TASK}_*_v1.csv'):
    with p.open(encoding='utf-8-sig',newline='') as f:
        rr=list(csv.DictReader(f));check('CSV_readback:'+p.name,len(rr)>0 and all(None not in r for r in rr),f'{len(rr)} rows')
check('Taskbook_design_only',not json.loads(freeze.read_text(encoding='utf8'))['execution_authorized'])
check('Nexttaskbook_hash64',len(sha(taskbook))==64)
if any(q['result']=='FAIL' for q in qc):
    writecsv(TAB/f'{TASK}_delivery_QA_v1.csv',qc);raise SystemExit('Delivery QA failed; not sealed')
writecsv(TAB/f'{TASK}_delivery_QA_v1.csv',qc)
summary=json.loads((OUT/'audit_summary.json').read_text(encoding='utf8'))
summary.update(delivery_QA_pass=len(qc),delivery_QA_fail=0,next_task=NEXT,next_taskbook_sha256=sha(taskbook),
    next_task_execution_authorized=False,seal_utc=stamp)
writejson(OUT/'audit_summary.json',summary)
log=ROOT/'logs'/f'{TASK}.log'
requests=[json.loads(x) for x in (OUT/'source_requests.jsonl').read_text(encoding='utf8').splitlines()]
errors=[r for r in requests if r.get('status')=='ERROR']
log.write_text('\n'.join([
    'TASK '+TASK,'UTC_SEALED '+stamp,
    'STATUS EXECUTION_COMPLETE_SOURCE_BACKED_INVENTORY_WITH_EXPLICIT_GAPS_AWAITING_REVIEW',
    'AUTHORITY PROJECT_CURRENT.md + current user metadata-only request',
    'SOURCE_BOUNDARY Public GEO/SRA/PubMed/associated paper metadata/text only; no SSH or expression/RDS access',
    f'NETWORK_REQUESTS {len(requests)}; ERRORS_RETAINED {len(errors)}; exact records in source_requests.jsonl',
    'ENGINEERING A local GBK UnicodeEncodeError in a metadata readback was corrected by UTF-8 mode; no scientific change.',
    'SRA_JOIN exact GSM/study accession; SRA experiments never equated to patients.',
    'PAPER_IDENTIFIER_PARSER own PubmedData ArticleIdList only, not reference-list DOI/PMID.',
    'REVISION Before seal: clarified247238/294291Seq1/Seq2 tissue-piece rather than assumed technical replicates; added exact SRA joins and source-proven new resources.',
    'HISTORICAL_CAUSE Unknown original search/exclusion mechanism; coronary-vs-carotid scope difference documented.',
    'PROTECTED '+str(len(pre['files']))+' selected local controls/sidecars unchanged; no claim of new remote RDS hash check.',
    'LARGE_MATRIX_DOWNLOADS 0; SCIENTIFIC_ANALYSIS_RUNS 0; PATHWAY 0; EXTERNAL_VALIDATION 0; MOUSE 0',
    'NEXT_TASK '+NEXT+' DESIGN_ONLY_NOT_DISPATCHED_NOT_STARTED',
    'NEXT_TASKBOOK_SHA256 '+sha(taskbook),
    'DELIVERY_QA '+str(len(qc))+' PASS / 0 FAIL; clinical/input gaps remain non-PASS metadata fields.',
    'STOP AT INVENTORY_AND_ROUTE_RECOMMENDATION; no active server process was launched.'
])+'\n',encoding='utf8')

paths=list(TAB.glob(f'{TASK}_*_v1.csv'))+[freeze,taskbook,log,
    REP/f'{TASK}_review_memo_v1.md',REP/f'{TASK}_GSE253903_omission_v1.md',
    OUT/'source_file_manifest.csv',OUT/'source_requests.jsonl',OUT/'audit_summary.json',
    OUT/'parsed_geo_metadata.json',OUT/'systematic_search.json',OUT/'protected_local_inputs_before_build.json',
    ROOT/'scripts/governance/HUMAN_ARTERY_INVENTORY_ROLE_AUDIT_01_sources.py',
    ROOT/'scripts/governance/HUMAN_ARTERY_INVENTORY_ROLE_AUDIT_01_build.py',
    ROOT/'scripts/governance/HUMAN_ARTERY_INVENTORY_ROLE_AUDIT_01_curation.json',Path(__file__).resolve()]
manifest=TAB/f'{TASK}_output_manifest_v1.csv'
paths=sorted(set(p for p in paths if p!=manifest))
writecsv(manifest,[row(p) for p in paths])
with manifest.open(encoding='utf-8-sig') as f:
    receipt=list(csv.DictReader(f))
assert all(sha(ROOT/r['path'])==r['sha256'] and (ROOT/r['path']).stat().st_size==int(r['bytes']) for r in receipt)
print(json.dumps(dict(manifest_entries=len(receipt),source_files=len(source_rows),qa_pass=len(qc),qa_fail=0,taskbook_sha256=sha(taskbook),execution_authorized=False),ensure_ascii=False,indent=2))
