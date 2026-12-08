"""Package completed run01. No expression, re-scoring, selection, or statistical rerun.

All authored interpretation rows are Controller decisions. Original R outputs and
all frozen inputs are read-only. Existing equal-byte outputs may be reused;
different existing outputs are a hard conflict, never overwritten.
"""
from pathlib import Path
import csv, hashlib, io, json, shutil, sys
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01'
RUN = ROOT / 'results/HUMAN_GSE253903_PATIENT_SYMPTOM_ASSOCIATION_01_v1/run01'
OUT = RUN / 'closeout01'
TAB = ROOT / 'results/tables'
FIG = ROOT / 'results/figures'
AUTH = Path('C:/Users/CYZ20/.codex/attachments/b7cb865b-321c-422d-8068-e3b28958c8c3/pasted-text-1.txt')

def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda: f.read(2**20), b''): h.update(chunk)
    return h.hexdigest()

def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f))

def safe(p, data):
    p.parent.mkdir(parents=True, exist_ok=True)
    if p.exists():
        if p.read_bytes() != data: raise RuntimeError(f'Existing different output: {p}')
        return
    p.write_bytes(data)

def table(name, rows):
    s = io.StringIO(newline='')
    w = csv.DictWriter(s, fieldnames=list(rows[0]), lineterminator='\n')
    w.writeheader(); w.writerows(rows)
    p = TAB / f'{TASK}_{name}.csv'
    safe(p, s.getvalue().encode('utf-8-sig'))
    return p

def main():
    started = datetime.now(timezone.utc).isoformat()
    OUT.mkdir(parents=True, exist_ok=True)
    admin = OUT / 'administrative_before_closeout'
    # Administrative snapshots capture their actual historic/current bytes.
    for name in ('PROJECT_CURRENT.md', 'STATUS.md', 'AGENTS.md'):
        p = admin / name
        if not p.exists(): safe(p, (ROOT / name).read_bytes())
    safe(OUT / 'user_execution_authorization.txt', AUTH.read_bytes())
    manifest = json.loads((TAB / f'{TASK}_input_manifest_v1.json').read_text(encoding='utf-8-sig'))
    integrity = []
    for entry in manifest['scientific_inputs']:
        p = ROOT / entry['path']
        same = p.stat().st_size == entry['bytes'] and sha(p) == entry['sha256']
        integrity.append(dict(path=entry['path'], expected_bytes=entry['bytes'], actual_bytes=p.stat().st_size,
                              expected_sha256=entry['sha256'], actual_sha256=sha(p), unchanged=same,
                              scope='SCIENTIFIC_INPUT_NOT_ADMINISTRATIVE_NAVIGATION'))
        assert same, p
    assert len(integrity) == 18
    table('scientific_input_integrity_v1', integrity)

    patient = read(RUN / f'{TASK}_patient_endpoint_table_v1.csv')
    assert len(patient) == len({x['patient_unit_id'] for x in patient}) == 12
    assert [sum(int(x[k]) for x in patient) for k in ('N','A','B','Y','C6')] == [2698,90,222,312,20]
    assert sum(x['symptom']=='Symptomatic' for x in patient) == 6
    canonical = []
    readiness = []
    for x in patient:
        n,a,b,y,c6 = (int(x[k]) for k in ('N','A','B','Y','C6'))
        assert a+b == y and int(x['n_core']) == n
        canonical.append(dict(patient_unit_id=x['patient_unit_id'], gsm=x['gsm'], author_sample_id=x['author_sample_id'],
            symptom=x['symptom'], n_core=n,n_A=a,n_B=b,n_AB=y,n_C6=c6,p_A=x['p_A'],p_B=x['p_B'],p_AB=x['p'],
            small_denominator_sensitivity_included=x['S1_eligible'], median_nCount=x['median_nCount'],
            median_nFeature=x['median_nFeature'], symptom_definition=x['symptom_definition'],
            patient_unit_status=x['patient_unit_status'], pooling_status=x['pooling_status'],
            biological_unit='STUDY_DECLARED_ANONYMOUS_INDIVIDUAL_SUBJECT',
            interpretation='FROZEN_SOURCE_RELATIVE_RNA_PATTERN_NOT_TPEX_ABUNDANCE',
            historical_authorization_fields='Not copied as current policy; retained unchanged in original v1 table'))
        readiness.append(dict(patient_unit_id=x['patient_unit_id'],gsm=x['gsm'],symptom=x['symptom'],n_core=n,
            n_A=a,n_B=b,n_AB=y,n_C6=c6,n_non_candidate_non_C6_pool=n-y-c6,
            existing_candidate_program_median_evaluable=(y>=5),
            reference_pool_meaning='AVAILABILITY_ONLY_NOT_ACCEPTED_BIOLOGICAL_REFERENCE',
            reference_identity='NOT_YET_DISCRIMINATED_WITHIN_PATIENT_CLUSTER',
            pseudobulk_ready='NOT_AUTHORIZED_REFERENCE_AND_CELL_YIELD_DESIGN_REQUIRED',
            limitation=('2-4 candidates: sparse target capture' if y<5 else 'Frozen RNA pattern; depth/state matching still required')))
    table('patient_endpoint_table_v2', canonical)
    table('next_patient_readiness_v1', readiness)

    # Unchanged copies of the actual accepted numeric run; no recalculation.
    copied = []
    for p in sorted(RUN.glob(f'{TASK}_*.csv')):
        safe(TAB / p.name, p.read_bytes()); copied.append(TAB / p.name)
    for suffix in ('png','pdf'):
        for p in sorted(RUN.glob(f'{TASK}_figure*.{suffix}')):
            safe(FIG / p.name, p.read_bytes()); copied.append(FIG / p.name)

    audit = [
      ('score_origin','core reference gene mean/z SD; log1p(10000*count/original-library-size)','No re-normalization in symptom task','All patients use original frozen scores; absolute biological marker levels are not standardized across patients by the candidate gate','PhaseCD_method_lock_v1.md; PhaseCD_v1.py scoring block'),
      ('source_quantiles','Per-GSM Q50/Q75; linear/type-7 interpolation','Same original source core including C6 used to derive cutpoints','Relative within-source rank, not one universal absolute-expression threshold','PhaseCD_v1.py qsrc/A/B block'),
      ('A_rule','Score>=Q75 AND memory>=Q75; >=3/4 key genes detected incl TCF7 or LEF1; both GZMB/FGFBP2<=their Q50','Final C6 override remains HOLD','Higher within-source multi-marker RNA pattern; ordinary naive/Tcm/memory not excluded','Frozen method lock section A'),
      ('B_rule','Not A; score and memory>=Q50; >=2/4 key genes detected incl TCF7 or LEF1; terminal 2-gene mean-z<=Q50','Final C6 override remains HOLD','Intermediate operational RNA pattern, not an intermediate developmental lineage','Frozen method lock section B'),
      ('no_fixed_quota','No fixed cell count, target fraction or enforced top-k; several intersecting conditions','Observed patient proportions 1.25523%-24.22680%','There is observed between-patient variation, but relative-rank gates constrain its meaning','Frozen code; patient_endpoint_table_v2'),
      ('ties','Inclusive >=/<= comparisons retain all score ties; no random tie-breaking','Quantiles do not impose an exact 25% or 50% quota','Ties can cross nominal rank fractions; do not claim a hard top-quartile cell cap','PhaseCD_v1.py comparison operators'),
      ('zeros','Detection based on count>0; zero is not detected, not a protein-negative cell','Low terminal expression includes zeros when medians are zero','Dropout/depth and sparse expression can alter eligibility; no zero imputation','PhaseCD_method_lock_v1.md; original count-detection rules'),
      ('small_source','Original source quantiles retained in all sensitivity analyses','carotid_14 n_core21/n_AB2; excluded only from prespecified S1','Small source has less stable rank/detection estimates; not retroactively deleted','patient_endpoint_table_v2; sensitivity_v1'),
      ('C6_override','20 C6 remain HOLD; 2 mechanical B hits not promoted; A/B intersect C6=0','Core denominator includes C6 in primary; remove denominator only in S3','Mixed mural RNA interpretation unresolved; not relabelled/removed from core','Frozen layers; independent 173-check review'),
      ('top_cell_display','Top50 output is display-only, not candidate membership','No quota imposed by ranking export','A90+B222 is the frozen membership, not top50','PhaseCD_v1.py report export'),
      ('Tpex_score','Exploratory midrank-average ties and geometric combination; no final-positive cutoff','TCF7/PDCD1/TOX co-detection4; only2 within A/B, not a validated Tpex set','A nonzero rank score does not mean observed expression of every component or Tpex identity','PhaseCD method lock; reviewed report'),
      ('interpretation','Patient endpoint is fixed source-relative A+B/core RNA-pattern frequency','Same definition and original thresholds used for all main/sensitivity views','Cannot interpret as absolute stem-like/Tpex abundance, causal mechanism, or a direct replication of coronary127','Controller interpretation for this completed task')]
    table('candidate_definition_audit_v1',[dict(item=a,actual_rule=b,preservation=c,interpretation_limit=d,evidence=e) for a,b,c,d,e in audit])

    limits = [
      ('clinical_association','12 accepted study subjects;6+6; approximate CI is wide','No compelling association detected; not equivalence or causal protection','Exploratory association only','NON_BLOCKING'),
      ('relative_candidate_definition','Within-source ranks plus detection and multi-marker conditions','Not absolute Tpex or stem-like abundance; not comparable directly to coronary127','Keep original operational nomenclature','NON_BLOCKING'),
      ('depth','Patient p_AB vs median depth/features descriptive rho0.6853; prior cell score-depth rho0.3554','Neither adjusted nor causal; these correlations use different grains','Depth/state matching needed before later function inference','NON_BLOCKING'),
      ('source_state_structure','C2/C3/C4 source concentration85.64/66.01/74.27%;C1 mixed','Cannot assign pure naive/Tcm or disease-specific lineage from a cluster','Separate established cluster descriptions from future reference validity','NON_BLOCKING'),
      ('clinical_missingness','Processing/event date/subtype/medication/stenosis all12 missing','Age/sex observed but no multivariable adjustment authorized/performed','Keep NA; cannot claim adjusted or independent clinical effect','NON_BLOCKING'),
      ('sampling','core21-561/patient; candidate2-71; LOO effect -5.8954 to -1.3011pp','Direction consistent; magnitude depends partly on carotid15/6','Do not call fully robust or remove influential patients','NON_BLOCKING'),
      ('C6','20 mixed RNA cells remain core; no candidate overlap','Removing denominator changes delta by+0.0480pp but does not resolve mixed biology','Keep C6 HOLD and do not use as clean reference','NON_BLOCKING'),
      ('extended','Common-cell old score agreement is internal same-data consistency','312/4088 is NOT a legitimate candidate sensitivity proportion','Do not replace main denominator','NON_BLOCKING'),
      ('gene_data','Remote full-gene object supported by prior receipts; local complete tar hash verified','Current RDS server existence/hash not rechecked in this small-table task','Next task must read-only verify input;95-gene table is insufficient','NEXT_TASK_INPUT_GATE'),
      ('reference_identity','C1 is mixed; C/U are not certified biological negative controls','Ordinary memory/naive/activation identity not yet separated for functional comparison','Next task tests reference feasibility without redefining candidate','NEXT_TASK_DESIGN_GATE')]
    table('interpretation_limitations_v1',[dict(issue=a,evidence=b,prohibited_inference=c,handling=d,status=e) for a,b,c,d,e in limits])

    cohorts = [
      ('GSE253903','12 accepted study-declared anonymous subjects','6 symptomatic/6 asymptomatic carotid plaques','2698 CD8;312 frozen A/B','Full-gene36601x2698 remote object prior verified; local tar available','Internal within-patient functional follow-up; no new replication claim','Need read-only whole-gene check and non-overlapping matched reference; clinical covariates incomplete'),
      ('GSE314596','26 working units; accepted clinical-ID bridge0','HF/Disease/Stent not accepted as expression-linked patient condition','13330 CD8;121 of historical127','Existing frozen coronary expression inputs; no reads this task','Within-working-unit supportive function only after separate design','Not26 verified donors; formal disease/healthy replication unavailable'),
      ('GSE198750','5 CA libraries mapped to3 patient IDs','Nondiseased arteries in end-stage-HF transplant patients, not healthy volunteers','2281 CD8;5 historical candidates','Existing counts/object route; no live refresh this task','Donor-level descriptive direction may support; limited candidate yield','No internal diseased-vs-nondiseased arterial comparator; candidate definition differs'),
      ('GSE131778','8 libraries mapped to4 donor-name groups rca1-rca4','Atherosclerosis study; no accepted internal control contrast','282 CD8;0 historical candidates','Existing counts/object route','Background CD8 description, not current candidate replication','Donor grouping is published naming evidence, not new clinical linkage; no target-yield support'),
      ('GSE317680','13 samples/9 Pt; CD8 in7 Pt;P4 paired Ctl/Athero','Ctl/Athero/CAV kept separate','48 CD8;0 historical candidates','Existing counts/object route','Source/donor description only for this rare candidate question','Athero/CAV only2 CD8 donors each; no automatic disease model'),
      ('GSE184073','2 CD45+ pools:4 SAP subjects/3 ACS subjects','SAP versus ACS at pool level only','382 clean singlet CD8;1 historical candidate','Existing counts/object route','Pooled descriptive boundary/support only','Cannot reconstruct individuals or pseudoreplicate cells; no whole-tissue composition'),
      ('GSE218166','External mapping/sensitivity role only','Not licensed as pooled discovery disease cohort','0 in frozen coronary CD8 discovery universe','Existing mapping outputs only','Sensitivity context, not new discovery/replication source','No expansion or re-mapping authorized')]
    table('next_cohort_readiness_v1',[dict(dataset=a,unit=b,condition=c,current_yield=d,expression=e,allowed_future_role=f,gap=g) for a,b,c,d,e,f,g in cohorts])

    table('fullgene_input_readiness_v1',[
      dict(input='Submitted GEO raw tar',path='C:/Users/CYZ20/Downloads/GSE253903_RAW.tar',size=415416320,
           sha256='688d00054b572a9cb65c4ba80227c99bea01e7dd5238e695804d44f613bc31ec',
           evidence_level='LOCAL_FILE_HASH_VERIFIED_THIS_CLOSEOUT_TURN',
           matrix='12 submitted integer-count matrices;36601 genes;55716 submitted cells',
           limitation='Submitted raw count matrices; not a claim of unfiltered-droplet matrices',
           next_action='Prefer existing core RDS; no re-download/re-QC'),
      dict(input='Frozen core broad object',path='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_run01/analysis/GSE253903_CD8_core_broad_working_v1.rds',size=28932883,
           sha256='bf376aed6f3b805c53f1b7d45bc5926790bb7c4802c638105b445b9c658f759a',
           evidence_level='PRIOR_ACTUAL_READ_SAVE_FINALIZE_RECEIPTS_NOT_LIVE_REMOTE_CHECK_THIS_TURN',
           matrix='RNA counts and data36601x2698; prior integer/feature/barcode closure',
           limitation='Availability/current bytes must be verified before next expression task',
           next_action='Read-only hash/key/layer check once after environment preflight'),
      dict(input='Existing95-gene panel/25-program markers',path='Existing frozen Phase B/CD tables',size='NA',sha256='See parent manifests',
           evidence_level='USED_ONLY_AS_EXISTING_DESCRIPTIVE_SIDECAR',matrix='Not full transcriptome',
           limitation='Must not substitute for full-gene DE or pseudobulk input',next_action='No new pathway/DE execution in this task')])

    # Frozen selected-marker inventory for future circularity checks: not a new score.
    programs = {
      'memory_preserving':['TCF7','LEF1','CCR7','SELL','IL7R','LTB','MAL','BCL2'],
      'effector_memory':['GZMK','CCL5','NKG7','GZMH'],
      'cytotoxic':['PRF1','GZMB','FGFBP2','GNLY'],
      'exhaustion_context':['PDCD1','TIGIT','TOX','ENTPD1','LAG3','HAVCR2'],
      'cycling':['MKI67','TOP2A','STMN1']}
    genes=sorted(set(g for gs in programs.values() for g in gs)); assert len(genes)==25
    table('next_selection_evidence_inventory_v1',[dict(gene=g,original_programs=';'.join(k for k,v in programs.items() if g in v),
        independent_identity_evidence=False,
        allowed_use='Selection-associated/internal consistency or already-described axis; not independent target validation',
        next_action='Track overlap explicitly before defining new functional programs; no current re-scoring') for g in genes])

    # Recheck raw source only if it remains present; no matrix extraction.
    raw=Path('C:/Users/CYZ20/Downloads/GSE253903_RAW.tar')
    assert raw.stat().st_size==415416320 and sha(raw)=='688d00054b572a9cb65c4ba80227c99bea01e7dd5238e695804d44f613bc31ec'
    end=dict(task=TASK,stage='DELIVERY_PACKAGING_ONLY',started_utc=started,finished_utc=datetime.now(timezone.utc).isoformat(),
             frozen_scientific_inputs=18,all_match=True,patient_rows=12,n_core=2698,n_AB=312,
             independent_review='173/173; separate Python stdlib path; evidence retained in run01/independent_review01',
             numeric_analysis_rerun=False,RDS_read=False,SSH=False,new_stage_execution=False,
             packaging_script_sha256=sha(Path(__file__)),exit_code=0)
    # This receipt records an actual completed process, so it is versioned per attempt.
    p=OUT / 'packaging_receipt_v1.json'
    if p.exists(): p=OUT / f'packaging_receipt_{datetime.now(timezone.utc).strftime("%H%M%S")}.json'
    safe(p,(json.dumps(end,ensure_ascii=False,indent=2)+'\n').encode('utf-8'))
    print(json.dumps(end,ensure_ascii=False))

if __name__=='__main__': main()
