"""Read-only figure validation and next-task freeze, then manifest closeout.
Does not invoke R or perform scientific analysis. Rendering is PDF-to-PNG only.
"""
from pathlib import Path
import csv, hashlib, io, json, re, subprocess, sys
from datetime import datetime, timezone
from pypdf import PdfReader
from PIL import Image

ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01'
NEXT='HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01'
RUN=ROOT/'results/HUMAN_GSE253903_PATIENT_SYMPTOM_ASSOCIATION_01_v1/run01'
OUT=RUN/'closeout01'
TAB=ROOT/'results/tables'

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def meta(p): return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def safe(p,b):
    p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists():
        assert p.read_bytes()==b, f'Existing different bytes {p}'
    else: p.write_bytes(b)
def jwrite(p,x): safe(p,(json.dumps(x,ensure_ascii=False,indent=2)+'\n').encode('utf-8'))
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def csvwrite(p,rows):
    s=io.StringIO(newline=''); w=csv.DictWriter(s,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    safe(p,s.getvalue().encode('utf-8-sig'))

def prepare():
    figures=sorted((ROOT/'results/figures').glob(f'{TASK}_figure*.pdf'));assert len(figures)==3
    exe=Path('C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/native/poppler/Library/bin/pdftoppm.exe')
    rows=[]
    for i,p in enumerate(figures,1):
        r=PdfReader(p);assert len(r.pages)==1
        page=r.pages[0];txt=page.extract_text();assert len(txt)>150
        assert len(page.images)==0,'Rasterized image instead of vector figure'
        original=p.with_suffix('.png'); w,h=Image.open(original).size; assert min(w,h)>=1400
        stem=OUT/'pdf_render'/f'figure{i:02d}'; preview=stem.with_suffix('.png')
        stem.parent.mkdir(parents=True,exist_ok=True)
        if not preview.exists():
            argv=[str(exe),'-f','1','-singlefile','-scale-to','2200','-png',str(p),str(stem)]
            cp=subprocess.run(argv,capture_output=True,text=True,encoding='utf-8',errors='replace')
            safe(stem.with_suffix('.stdout.log'),cp.stdout.encode('utf-8'));safe(stem.with_suffix('.stderr.log'),cp.stderr.encode('utf-8'))
            jwrite(stem.with_suffix('.receipt.json'),dict(argv=argv,exit_code=cp.returncode,operation='READ_ONLY_PDF_RENDER'))
            assert cp.returncode==0
        safe(stem.with_suffix('.extracted.txt'),txt.encode('utf-8'))
        rows.append(dict(file=p.name,pages=1,embedded_raster_images=0,text_characters=len(txt),
                         PNG_width=w,PNG_height=h,pdf_sha256=sha(p),rendered=preview.relative_to(ROOT).as_posix(),
                         structural_status='PASS',visual_status='SEE_CONTROLLER_VISUAL_QA_RECORD_NOT_AUTOMATED_PASS'))
    csvwrite(TAB/f'{TASK}_figure_structural_qa_v1.csv',rows)
    original=json.loads((TAB/f'{TASK}_input_manifest_v1.json').read_text(encoding='utf-8-sig'))
    paths=[ROOT/x['path'] for x in original['scientific_inputs']]
    paths += [TAB/f'{TASK}_{x}.csv' for x in ('patient_endpoint_table_v2','next_patient_readiness_v1','next_cohort_readiness_v1','fullgene_input_readiness_v1','next_selection_evidence_inventory_v1')]
    paths += [ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_run01/remote/analysis/receipt.json',
              ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_run01/remote/finalize/receipt.json']
    taskbook=ROOT/f'reports/tasks/{NEXT}_executor_task_v1.md'
    jwrite(TAB/f'{NEXT}_design_freeze_v1.json',dict(task_id=NEXT,version='v1',freeze_date='2026-09-20',
        status='DESIGN_FROZEN_NOT_DISPATCHED_NOT_STARTED',taskbook=meta(taskbook),local_readonly_inputs=[meta(p) for p in paths],
        remote_object=dict(path='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_run01/analysis/GSE253903_CD8_core_broad_working_v1.rds',
             bytes=28932883,sha256='bf376aed6f3b805c53f1b7d45bc5926790bb7c4802c638105b445b9c658f759a',
             evidence='PRIOR_READ_SAVE_FINALIZE_RECEIPTS_LIVE_VERIFICATION_REQUIRED_BEFORE_EXECUTION'),
        counts=dict(core=2698,A=90,B=222,AB=312,C6=20,clusters=7,patients=12),
        authorization=dict(execution=False,server_connection=False,DE=False,pseudobulk=False,reselection=False,mouse=False),
        purpose='Full-gene input and exact patient/cluster reference feasibility only; no new identity or functional tests'))
    print(json.dumps(dict(stage='DELIVERY_QA_PREPARE_COMPLETE',figures=3,next_task_sha256=sha(taskbook),next_task_started=False)))

def final():
    # Hard requirements are evidence links, not synthetic scientific-positive gates.
    paths=[ROOT/f'reports/{TASK}_integrated_report_v1.md',ROOT/f'reports/{TASK}_Methods_Results_legends_zh_v1.md',
           ROOT/f'reports/tasks/{NEXT}_executor_task_v1.md',TAB/f'{NEXT}_design_freeze_v1.json',
           OUT/'controller_visual_and_correction_record_v1.md',OUT/'controller_acceptance_v1.json',
           OUT/'completion_checklist_v1.csv',RUN/'independent_review01/text_review_v1.md']
    for p in paths: assert p.exists(),p
    original=json.loads((TAB/f'{TASK}_input_manifest_v1.json').read_text(encoding='utf-8-sig'))
    post=[]
    for x in original['scientific_inputs']:
        p=ROOT/x['path']; same=p.stat().st_size==x['bytes'] and sha(p)==x['sha256'];assert same,p
        post.append(dict(**meta(p),expected_sha256=x['sha256'],pre_post_same=True))
    jwrite(OUT/'final_scientific_input_post_integrity_v1.json',post)
    for f in ('PROJECT_CURRENT.md','STATUS.md'):
        p=ROOT/f; assert 'PATIENT_SYMPTOM_COMPLETE_WITH_LIMITATIONS' in p.read_text(encoding='utf-8-sig')
    admin=[dict(file=f,before=meta(OUT/'administrative_before_closeout'/f),after=meta(ROOT/f),
                role='ADMINISTRATIVE_UPDATE_NOT_SCIENTIFIC_DRIFT') for f in ('PROJECT_CURRENT.md','STATUS.md')]
    jwrite(OUT/'administrative_update_record_v1.json',admin)
    for p in paths[:2]+[ROOT/f'reports/tasks/{NEXT}_executor_task_v1.md']:
        text=p.read_text(encoding='utf-8')
        # Local Markdown links must resolve; embedded relative image links included.
        for s in re.findall(r'\]\(([^)]+)\)',text):
            if s.startswith(('http:','https:','#')):continue
            assert (p.parent/s).resolve().exists(),f'Broken local link {p}: {s}'
    artifacts=set(paths)
    for p in RUN.rglob('*'):
        if p.is_file() and p.name!='final_output_manifest_v1.json':artifacts.add(p)
    artifacts.update((TAB).glob(f'{TASK}_*.csv'))
    artifacts.update((ROOT/'results/figures').glob(f'{TASK}_figure*'))
    artifacts.update([ROOT/f'scripts/atlas/{n}' for n in (
        'HUMAN_GSE253903_PATIENT_SYMPTOM_ASSOCIATION_01_v1.R',
        'HUMAN_GSE253903_PATIENT_SYMPTOM_ASSOCIATION_01_driver_v1.py',
        'HUMAN_GSE253903_PATIENT_SYMPTOM_closeout_v1.py',
        'HUMAN_GSE253903_PATIENT_SYMPTOM_delivery_qa_v1.py')])
    artifacts.add(ROOT/'scripts/governance/GSE253903_symptom_independent_review_v1.py')
    result=[]
    for p in sorted(artifacts):
        assert p.exists(),p
        row=meta(p)
        row['role']='CURRENT_FORMAL_DELIVERY'
        if 'visual_drafts' in p.parts or p.name.startswith('environment.'):
            row['role']='PRESERVED_PRIOR_ATTEMPT_NOT_CURRENT_RESULT'
        elif 'independent_review01' in p.parts:row['role']='INDEPENDENT_LIMITED_REVIEW'
        elif p.name.endswith('.start_snapshot') or 'administrative_before_closeout' in p.parts:
            row['role']='HISTORICAL_ADMINISTRATIVE_SNAPSHOT'
        elif p.suffix=='.csv':row['rows']=len(read(p))
        result.append(row)
    jwrite(OUT/'final_output_manifest_v1.json',dict(task=TASK,status='ACCEPT_WITH_SCIENTIFIC_LIMITATIONS',
        artifact_count=len(result),self_included=False,artifacts=result,
        scientific_identity_upgrade=False,next_task_started=False,main_statistics_rerun=False,
        preservation='Frozen inputs unchanged; old attempts retained; administrative updates separately logged'))
    print(json.dumps(dict(stage='FINAL_DELIVERY_VERIFIED',artifacts=len(result),scientific_inputs_unchanged=len(post),
        local_report_links='PASS',manifest_sha256=sha(OUT/'final_output_manifest_v1.json'))))

if __name__=='__main__':
    {'prepare':prepare,'final':final}[sys.argv[1]]()
