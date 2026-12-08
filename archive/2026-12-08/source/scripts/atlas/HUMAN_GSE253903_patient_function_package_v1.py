"""Deliver verified scientific artifacts and administrative closeout, without analysis."""
import csv,hashlib,json,shutil,sys
from pathlib import Path
from datetime import datetime,timezone
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01'
P='HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def writejson(p,x):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def copy(src,dst):
    assert not dst.exists(),f'Preserve existing delivery: {dst}'
    shutil.copy2(src,dst);assert sha(src)==sha(dst)
def inf(p):return dict(path=str(p.relative_to(ROOT)).replace('\\','/'),bytes=p.stat().st_size,sha256=sha(p))
def deliver():
    manifest=json.loads((RUN/'remote_output_manifest.json').read_text());verified=[]
    for x in manifest['artifacts']:
        p=RUN/'remote'/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'];verified.append(dict(path=x['path'],status='PASS'))
    # Verify the separate display-only stage against original transfer receipt as well.
    raw=json.loads((RUN/'ssh09_collect_figure_repair/attempt1.stdout').read_text())
    assert raw['exit.json']['exit']==0 and not raw['task_process_running']
    for x in raw['files']:
        p=RUN/'remote/figure_repair01'/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'];verified.append(dict(path='figure_repair01/'+x['path'],status='PASS'))
    checks=pd.read_csv(RUN/'independent_review/independent_QC.csv');assert checks.status.eq('PASS').all()
    formal=[]
    for p in sorted((RUN/'remote/analysis/tables').iterdir()):
        if p.is_file():
            base=p.name.removesuffix('.csv.gz').removesuffix('.csv');ext='.csv.gz' if p.name.endswith('.csv.gz') else '.csv'
            dst=ROOT/'results/tables'/f'{P}_{base}_v1{ext}';copy(p,dst);formal.append(inf(dst))
    for source,name in [(RUN/'independent_review/independent_QC.csv','independent_QC'),(RUN/'remote/M0/software_versions.csv','software_versions'),(RUN/'remote/M0/qc_checks.csv','environment_QC')]:
        dst=ROOT/'results/tables'/f'{P}_{name}_v1.csv';copy(source,dst);formal.append(inf(dst))
    for stem in ['01_patient_paired_library_QC','02_nondefinition_gene_effects','03_patient_direction_and_LOO']:
        for ext in ['png','pdf']:
            source=(RUN/'remote/figure_repair01' if stem.startswith('02') else RUN/'remote/analysis/figures')/f'{stem}.{ext}'
            dst=ROOT/'results/figures'/f'{P}_{stem}_v1.{ext}';copy(source,dst);formal.append(inf(dst))
    risk=[
        dict(layer='25_frozen_marker_inventory',independence='NONE_DEFINITION_OR_PRIOR_PROGRAM',allowed='Internal descriptive consistency only',forbidden='Identity proof or new primary-family P/FDR'),
        dict(layer='853_nondeﬁnition_test_family',independence='SAME_RNA_SELECTION_CONDITIONED',allowed='Exploratory C1 paired transcriptomic association',forbidden='Independent identity validation or proof all selection bias removed'),
        dict(layer='TRAC_CD247_outside25',independence='PRIOR_LINEAGE_INFORMATION_NOT_NEW_ORTHOGONAL_MODALITY',allowed='Relative transcript abundance only; family remains preregistered',forbidden='New independent lineage proof or lineage loss inferred from relative decrease'),
        dict(layer='S1_S2_S3',independence='REUSES_SAME_PATIENTS_NOT_EXTERNAL',allowed='Effect direction and influence description',forbidden='Independent cohort or modality replication'),
        dict(layer='C1_reference',independence='MIXED_FROZEN_STATE_NONCANDIDATE_NOT_CERTIFIED_NEGATIVE',allowed='Same patient same C1 background comparison',forbidden='Pure naive Tcm ordinary memory or Tpex negative control'),
        dict(layer='other_states',independence='DESCRIPTIVE_UNDERCOVERED_PATIENT_STRATA',allowed='Counts and fixed top10 existing expression; sparse groups NA',forbidden='Additional independent samples or confirmatory DE')]
    p=ROOT/'results/tables'/f'{P}_evidence_circularity_boundary_v1.csv';assert not p.exists();pd.DataFrame(risk).to_csv(p,index=False);formal.append(inf(p))
    qa=dict(time=datetime.now(timezone.utc).isoformat(),reviewed=['01 original PNG','02 repaired PNG','03 original PNG'],result='READABLE_STATIC_SCIENTIFIC_FIGURES',data_change=False,correction='02 top-label crop repaired; numerical data, ranking and colors unchanged',PDF='same drawing routines exported to vector PDF; no separate full PDF page-render claim',grayscale_accessibility='Paired plots use open/filled markers, heatmap has numeric values; no independent color-vision simulation performed')
    writejson(RUN/'figure_visual_review.json',qa)
    synopsis=json.loads((RUN/'independent_review/result_synopsis.json').read_text())
    decision=dict(task=P,time=datetime.now(timezone.utc).isoformat(),verdict='COMPLETE_WITH_LIMITATIONS_CONTROLLER_ACCEPTED',scope='EXPLORATORY_SELECTION_CONDITIONED_C1_PAIRED_TRANSCRIPTOMIC_DESCRIPTION',parent_acceptance='ACCEPT_WITH_REFERENCE_LIMITATIONS',taskbook_sha256='cd7d8a90648e693e7359f630e528db14ae20d4d4b5c9b535f65b6c47e2d9ac68',input_files=38,remote_analysis_M0_files_verified=122,presentation_only_files_verified=13,independent_checks=len(checks),frozen_boundaries=dict(core=2698,clusters=7,A=90,B=222,C6=20,modified=False),primary=dict(patients=7,candidates=143,references=467,family_genes=853,reported_genes=19),limitations=['low yield and 31-fold library size range','mixed C1 background, not pure naive/Tcm','same-RNA selection conditioning remains after 25-marker exclusion','LOO effect directions stable but report counts range 3-22','not all 19 genes pass S1 original FDR/effect reporting threshold','single-cohort results do not cover all312 or coronary127'],pathway=dict(eligibility='CONDITIONAL_GO_FOR_PRE_REGISTERED_EXPLORATORY_DESIGN',execution_authorized=False,started=False,requirements=['freeze resources/IDs/pathways before testing','measured/testable background must reflect 853 family features','do not restore definition markers or relax filters','audit gene-set coverage and multiplicity','inherit S1/LOO and selection-conditioned interpretation']),unapproved=['symptom association','causal inference','new identity claims','candidate reselection','Mouse','pathway execution'],result_synopsis=synopsis,scientific_completion_not_based_on_significance=True)
    d=ROOT/'results/tables'/f'{P}_controller_decision_v1.json';writejson(d,decision);formal.append(inf(d))
    log=ROOT/'logs'/f'{P}.log';assert not log.exists()
    with log.open('x',encoding='utf-8') as f:
        f.write(f'{P}\nLATEST USER AUTHORIZATION: C1 seven-patient paired analysis only. Historical taskbook NOT STARTED retained.\n')
        f.write((RUN/'execution.jsonl').read_text(encoding='utf-8'))
        for stage in ['M0','analysis','figure_repair01']:
            f.write('\nSTAGE '+stage+'\n')
            for n in ['start.json','exit.json','receipt.json','run.stdout','run.stderr']:
                f.write(n+'\n'+(RUN/'remote'/stage/n).read_text(encoding='utf-8')+'\n')
        f.write(f'Independent Python checks: {len(checks)} PASS, 0 FAIL\nRemote artifact verification: 122 analysis/M0 + 13 display-only files PASS\nCONTROLLER: COMPLETE_WITH_LIMITATIONS\nPATHWAY NOT STARTED; NO NEW STAGE AUTHORIZED\n')
    copy(log,log.with_name(log.name+'.sealed'))
    writejson(RUN/'delivery_receipt.json',dict(status='DELIVERED_WITH_LIMITATIONS',verified_remote_files=verified,formal_artifacts=formal,decision=inf(d),logs=[inf(log),inf(log.with_name(log.name+'.sealed'))]))
    print(json.dumps(dict(formal_artifacts=len(formal),remote_files=len(verified),status=decision['verdict']),indent=2))
def finalize():
    cfg=json.loads((RUN/'inputs.json').read_text());rows=[]
    for x in cfg['scientific_inputs']:
        p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'];rows.append(dict(path=x['path'],sha256=x['sha256'],post_same=True))
    admin=[]
    for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:
        copy(ROOT/n,RUN/(n+'.finish_snapshot'));admin.append(dict(path=n,start_sha256=sha(RUN/(n+'.start_snapshot')),finish_sha256=sha(ROOT/n),administrative_not_scientific=True))
    writejson(RUN/'final_local_integrity.json',dict(scientific_inputs=rows,administrative=admin))
    files=list(RUN.rglob('*'))
    files += list((ROOT/'results/tables').glob(P+'*'))+list((ROOT/'results/figures').glob(P+'*'))+list((ROOT/'reports').glob(P+'*'))+list((ROOT/'scripts/atlas').glob('HUMAN_GSE253903_patient_function*.*'))+list((ROOT/'logs').glob(P+'*'))
    files=[p for p in sorted(set(files)) if p.is_file() and '__pycache__' not in str(p)]
    mf=ROOT/'results/tables'/f'{P}_output_manifest_v1.json';assert not mf.exists()
    writejson(mf,dict(task=P,time=datetime.now(timezone.utc).isoformat(),status='COMPLETE_WITH_LIMITATIONS_CONTROLLER_ACCEPTED',pathway_started=False,artifacts=[inf(p) for p in files]))
    print(json.dumps(dict(files=len(files),manifest=inf(mf)),ensure_ascii=False,indent=2))
if __name__=='__main__':
    {'deliver':deliver,'finalize':finalize}[sys.argv[1]]()
