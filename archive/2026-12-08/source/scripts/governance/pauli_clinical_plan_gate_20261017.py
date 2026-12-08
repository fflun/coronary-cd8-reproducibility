"""Package the approved plan and audit its entry gate; no expression or clinical analysis."""
from pathlib import Path
import csv, hashlib, json, shutil
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
PLAN = ROOT / 'reports/planning/PAULI_CLINICAL_PLAN_20261017_v1'
RUN = ROOT / 'results/HUMAN_PAULI_CLINICAL_01_v1'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p, x): p.write_text(json.dumps(x, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
def rows(p): return list(csv.DictReader(p.open(encoding='utf-8-sig', newline='')))
def table(p, data):
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)

def main():
    assert not (RUN/'receipts/entry_gate.json').exists(), 'Completed gate must not be rerun'
    for p in [PLAN/'sources',PLAN/'receipts',RUN/'inputs',RUN/'receipts',RUN/'reports',RUN/'tables']:
        p.mkdir(parents=True,exist_ok=True)
    source_paths = [
      'PROJECT_CURRENT.md','STATUS.md',
      'reports/planning/PAULI_CODE_REUSE_20261017_v1/README.md',
      'reports/planning/PAULI_CODE_REUSE_20261017_v1/receipts/object_inspection.json',
      'reports/planning/PAULI_CODE_REUSE_20261017_v1/tables/plaque_patient_CD8_coverage.csv',
      'reports/planning/PAULI_CODE_REUSE_20261017_v1/tables/frozen_gene_coverage.csv',
      'reports/planning/PAULI_CODE_REUSE_20261017_v1/tables/program_coverage_summary.csv',
      'reports/HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01_PhaseA_controller_adjudication_v1.md',
      'reports/HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01_executor_evidence_v1.md',
      'reports/HUMAN-GSE247238-GSE294291-AUTHOR-CD8-ENTRY-REVIEW-01_controller_decision_v1.md',
      'reports/tasks/HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01_program_specification_v1.json',
      'results/tables/HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01_PhaseA_v1_core_proposal.csv',
      'results/tables/HUMAN-GSE247238-GSE294291-AUTHOR-CD8-ENTRY-REVIEW-01_v1_cell_evidence_ledger.csv',
      'results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_design_spec_v1.json',
      'scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py',
      'results/HUMAN_GSE314596_ADT_RNA_01_v1/config.json',
      'results/HUMAN_GSE314596_CLINICAL_01_v1/inputs/config.json',
      'scripts/HUMAN_GSE314596_ADT_RNA_01_v1/adt_bounded_prepare.R',
      'scripts/HUMAN_GSE314596_ADT_RNA_01_v1/g314596_adt_verify.py']
    before=[dict(path=s,bytes=(ROOT/s).stat().st_size,sha256=sha(ROOT/s)) for s in source_paths]
    table(PLAN/'source_manifest.csv',before)
    configs={
      'AB_original_design_spec.json':source_paths[13],
      'GSE314596_ADT_original_config.json':source_paths[15],
      'GSE314596_CLINICAL_original_config.json':source_paths[16]}
    for name,src in configs.items():
        shutil.copyfile(ROOT/src,PLAN/'sources'/name)
        assert sha(ROOT/src)==sha(PLAN/'sources'/name)
    ab=json.loads((ROOT/source_paths[13]).read_text(encoding='utf-8-sig'))
    adt=json.loads((ROOT/source_paths[15]).read_text(encoding='utf-8-sig'))
    cli=json.loads((ROOT/source_paths[16]).read_text(encoding='utf-8-sig'))
    cfg={
      'task':'HUMAN-PAULI-CLINICAL-01','execution_authorized':True,
      'scientific_execution_started':False,'entry_version':None,'entry_list':None,
      'entry_sha256':None,'entry_gate':'BLOCKED_ENTRY_VERSION_NOT_SELECTED',
      'source_object_sha256':'05518e5c01e6e5b3a04cc08005f811bc2159bc7c250c80596574b1eaddcd7d1b',
      'expression_layer':'cellbender','condition':'Plaque','unit':'patient',
      'stable':['CAR1','CAR3','CAR5','CAR6','CAR11','CAR13','CAR17'],
      'unstable':['CAR2','CAR4','CAR7','CAR8','CAR9','CAR10','CAR12','CAR14','CAR15','CAR16'],
      'AB_gene_sets':{k:ab[k] for k in ['memory8','memory4','terminal2','effector4','cytotoxic4']},
      'programs':{k:adt['discovery_programs'][k.removeprefix('D_')] for k in cli['program_features']},
      'program_reference':'all qualified Plaque CD8 within patient; average-rank midrank',
      'program_aggregation':'mean among all A+B cells per patient; absent A+B -> NA',
      'program_eligibility':'mapped >= max(3,ceil(0.8*set_size)); >=3 variable genes per patient reference',
      'proportion_family':['A_pct','B_pct'],'program_family':cli['program_features'],
      'test':{'function':'scipy.stats.mannwhitneyu','alternative':'two-sided','method':'auto','use_continuity':True,'direction':'unstable minus stable'},
      'BH':'fixed families 2 and 6; unavailable P/q output NA; internal 1 padding only for multiplicity',
      'arbitrary_cell_count_exclusion':False,'workers':1,'threads':1,
      'software_versions':'recorded by synthetic_preflight.json; not inferred from author environment'}
    assert len(cfg['stable'])==7 and len(cfg['unstable'])==10
    assert len(set(cfg['stable']+cfg['unstable']))==17
    assert len(cfg['programs'])==6 and len(cfg['proportion_family'])==2
    dump(RUN/'inputs/config.json',cfg)
    coverage=rows(ROOT/source_paths[4]); ledger=rows(ROOT/source_paths[12])
    plaque=[r for r in ledger if r['condition']=='Plaque']
    accepted=[r for r in plaque if r['broad_entry_accepted']=='True']
    assert len(ledger)==1894 and len(plaque)==798 and len(accepted)==752
    assert len({r['cell_key'] for r in plaque})==798
    patient_map=[]
    for p in cfg['stable']+cfg['unstable']:
        old=next(r for r in coverage if r['patient']==p)
        group='stable' if p in cfg['stable'] else 'unstable'
        assert old['stable_page_20261017']==group
        patient_map.append({'patient':p,'stability':group,'condition':'Plaque',
          'author_CD8_context_count':sum(r['patient']==p for r in plaque),
          'broad_entry_context_count':sum(r['patient']==p for r in accepted),
          'formal_CD8_denominator':'NA','denominator_reason':'ENTRY_VERSION_NOT_SELECTED',
          'clinical_endpoints_status':'NOT_COMPUTED'})
    table(RUN/'tables/patient_context_not_analysis.csv',patient_map)
    for src in [*PLAN.glob('*.md'),PLAN/'source_manifest.csv',*list((PLAN/'sources').glob('*.json'))]:
        shutil.copyfile(src,RUN/'inputs'/src.name)
    for name in ['PROJECT_CURRENT.md','STATUS.md']:
        shutil.copyfile(ROOT/name,RUN/'inputs'/('administrative_before_'+name))
    after=[dict(path=r['path'],before_sha256=r['sha256'],after_sha256=sha(ROOT/r['path']),unchanged=r['sha256']==sha(ROOT/r['path'])) for r in before]
    assert all(r['unchanged'] for r in after)
    table(RUN/'receipts/protected_sources_pre_post.csv',after)
    table(PLAN/'receipts/protected_sources_pre_post.csv',after)
    gate={'utc':datetime.now(timezone.utc).isoformat(),'task':cfg['task'],
      'authorization':'EXECUTION AUTHORIZED','status':'BLOCKED_ENTRY_VERSION_NOT_SELECTED',
      'denied':False,'pending':'controller identification of a single existing frozen CD8 rule/list and permitted use',
      'source_data_missing':False,'expression_read_in_this_stage':False,
      'new_AB_or_program_scores':False,'clinical_tests_run':False,
      'verified_context':{'author_CD8_Plaque':798,'broad_entry_Plaque':752,'isolated':46,'patients':17,'stable':7,'unstable':10},
      'protected_files_unchanged':len(after),
      'reason':'Existing 473 core is reviewed evidence layer, R1/R2 are adaptation layers, and 752 is author-context broad entry; no unique version selected for the approved clinical denominator. Do not choose by coverage or outcomes.'}
    dump(RUN/'receipts/entry_gate.json',gate)
    print(json.dumps(gate,ensure_ascii=False))

if __name__=='__main__': main()
