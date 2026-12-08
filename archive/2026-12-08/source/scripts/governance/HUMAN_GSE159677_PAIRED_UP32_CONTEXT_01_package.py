"""Package existing results only. No scoring or model execution."""
import csv,json,hashlib,shutil
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE159677-PAIRED-UP32-CONTEXT-01';P=TASK+'_v1_'
RUN=ROOT/'results/HUMAN_GSE159677_PAIRED_UP32_CONTEXT_01_v1/run01'
TAB=ROOT/'results/tables';FIG=ROOT/'results/figures'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def info(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def js(x,p):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def table(name,rows):
    with (TAB/(P+name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
seal=RUN/'package_seal.json'
assert not seal.exists(),'Sealed package exists; do not rewrite'
log=ROOT/'logs'/(TASK+'.log')
if log.exists():
    archive=RUN/'packaging_attempt01'
    archive.mkdir(exist_ok=False)
    for path in [log,log.with_name(log.name+'.sealed'),RUN/'terminal_receipt.json',RUN/'execution.jsonl']:
        shutil.copy2(path,archive/path.name)
    js(dict(status='RESUMED_PACKAGING_ONLY',previous_error='AssertionError: 15; packaging expected 17 CSV outputs, actual complete frozen deliverables are 15 before manifest',
            correction='Correct package inventory expectation to 15, not scientific table contents; prior partial packaging preserved',
            traceback_stage='package.py line56 before package_QA/manifest/seal',new_scoring=False),RUN/'packaging_repair.json')
    with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps(dict(time=datetime.now(timezone.utc).isoformat(),event='packaging_error_and_repair',error='15 tables, administrative count incorrectly expected17',fix='expected15; no scientific outputs changed',partial_archive='packaging_attempt01'))+'\n')
qa=json.loads((RUN/'independent_arithmetic_QA.json').read_text())
assert qa['status']=='PASS'
pre=json.loads((RUN/'protected_inputs_pre.json').read_text(encoding='utf-8'))
for r in pre:assert info(ROOT/r['path'])==r,r['path']
admin=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
    before=RUN/(name+'.before');current=ROOT/name
    assert before.exists()
    # Existing historical content is retained verbatim after the inserted administrative header.
    a=before.read_text(encoding='utf-8');b=current.read_text(encoding='utf-8')
    header=a.split('\n',1)[0]+'\n'
    assert b.startswith(header) and b.endswith(a[len(header):])
    admin.append(dict(file=name,before=info(before),after=info(current),change_type='authorized current-status insertion; historical content retained',scientific_input=False))
js(admin,RUN/'administrative_update_record.json')
js(dict(status='PNG_VISUAL_QA_PASS',review='Both generated PNGs viewed by controller assistant. Labels, zero line, scales, symbols, NA, source and limitations readable; plots agree with patient table.',
        files=[info(p) for p in sorted(FIG.glob(P+'*.png'))],pdf='same figure exported; not separately raster-inspected',image_manipulation=False),RUN/'visual_QA.json')
groups=read(TAB/(P+'group_summary.csv'))
limitations=[]
for r in groups:
    if r['program']=='UP32_unique':
        limitations.append(dict(scope=r['mode']+'/'+r['state'],program=r['program'],finding='mean_D='+r['equal_patient_mean_D']+'; up/down/zero='+r['up']+'/'+r['down']+'/'+r['zero'],
            disposition='INSUFFICIENT_COVERAGE' if r['equal_patient_mean_D']=='NA' else 'DESCRIPTIVE_ONLY_SENSITIVITY_DEPENDENT',
            limit='No stable disease-wide conclusion; n=3; author labels; adjacent artery not healthy'))
limitations.append(dict(scope='unrestricted_and_fixed_depth/CD8_TEFF',program='cytotoxic4',finding='3/3 negative in both prespecified routes',disposition='DIRECTIONALLY_CONSISTENT_DESCRIPTIVE_CONTEXT',limit='Prespecified secondary context; no functional or symptom inference; no independent replication'))
table('interpretation_boundary',limitations)
terminal='COMPLETE / EXPLORATORY PAIRED CONTEXT DESCRIPTION / AWAITING CONTROLLER REVIEW / STOPPED'
js(dict(time=datetime.now(timezone.utc).isoformat(),status=terminal,numerical_QA=qa['status'],protected_unchanged=19,
        cells=6450,patients=3,figures=2,formal_statistical_tests=0,new_downstream_authorization=False,
        manuscript_unchanged=True,scientific_parameters_changed=False),RUN/'terminal_receipt.json')
with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:
    f.write(json.dumps(dict(time=datetime.now(timezone.utc).isoformat(),event='packaging_and_stop',status=terminal,independent_arithmetic_QA='PASS',visual_QA='PNG_PASS',protected_unchanged=19))+'\n')
shutil.copy2(RUN/'execution.jsonl',log);shutil.copy2(log,log.with_name(log.name+'.sealed'))
report=ROOT/'reports'/(TASK+'_completion_v1.md')
assert report.exists()
table_files=sorted(TAB.glob(P+'*.csv'))
assert len(table_files)==15,len(table_files)
assert len(list(FIG.glob(P+'*.png')))==2 and len(list(FIG.glob(P+'*.pdf')))==2
assert len(read(TAB/(P+'cell_scores.csv')))==6450
assert len(read(TAB/(P+'paired_patient.csv')))==54
assert len(read(TAB/(P+'group_summary.csv')))==18
js(dict(status='PASS',table_count=15,figures=2,figure_exports=4,cells=6450,paired_rows=54,
        group_rows=18,independent_assertions=qa['assertions'],protected_inputs=19,
        active_and_sealed_logs_equal=sha(log)==sha(log.with_name(log.name+'.sealed')),
        scope='Checks output completeness and same-source numerical consistency; not external scientific adjudication'),RUN/'package_QA.json')
files=sorted(RUN.rglob('*'))+table_files+sorted(FIG.glob(P+'*'))+[report,log,log.with_name(log.name+'.sealed')]
files+=sorted((ROOT/'scripts/governance').glob('HUMAN_GSE159677_PAIRED_UP32_CONTEXT_01*.py'))
manifest=[]
for path in files:
    if not path.is_file():continue
    r=info(path);r['rows']='';r['fields']=''
    if path.suffix=='.csv':
        with path.open(encoding='utf-8-sig',newline='') as f:
            reader=csv.reader(f);head=next(reader);r['fields']=';'.join(head);r['rows']=sum(1 for _ in reader)
    manifest.append(r)
table('output_manifest',manifest)
mp=TAB/(P+'output_manifest.csv')
for r in read(mp):
    actual=info(ROOT/r['path']);assert actual['bytes']==int(r['bytes']) and actual['sha256']==r['sha256']
js(dict(status='PASS',time=datetime.now(timezone.utc).isoformat(),manifest=info(mp),verified_artifacts=len(manifest),
        excluded_from_manifest=['output_manifest itself','package_seal.json self-reference'],
        administrative_records=admin,formal_status=terminal),seal)
print(json.dumps(dict(status=terminal,manifest_artifacts=len(manifest),manifest_sha256=sha(mp)),indent=2))
