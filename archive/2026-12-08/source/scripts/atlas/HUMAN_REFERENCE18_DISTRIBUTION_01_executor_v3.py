"""Frozen local-only descriptive overlay; no expression, network, or identity edits."""
import argparse
import csv
import ctypes
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import traceback
from collections import Counter, defaultdict
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
PARENT = ROOT / 'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01'
RUN = PARENT / 'resume02'
AUTH = 'results/tables/HUMAN-REFERENCE18-DISTRIBUTION-01_authorization_freeze_v1.json'
AUTH_SHA = '352c1e38e79eca7e06d7ee1e3000c2ee022d25a89c39064ead5cc4df07d2f454'
PREFIX = 'results/tables/atlas_CD8_metadata_gate01_reviewed_v1_'
PRED = 'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv'
IDS = 'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01/cell_coverage_trace.csv'
ACCEPT = 'reports/CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md'
QC = []


def now():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def record(path):
    p = ROOT / path
    return dict(relative_path=str(p.relative_to(ROOT)).replace('\\', '/'), bytes=p.stat().st_size, sha256=digest(p))


def savej(name, obj):
    p = RUN / name
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open('x', encoding='utf-8') as f:
        json.dump(obj, f, ensure_ascii=False, indent=2)
        f.write('\n')


def table(name, rows, fields=None):
    p = RUN / 'tables' / name
    rows = list(rows)
    fields = fields or list(dict.fromkeys(k for r in rows for k in r))
    assert fields, name
    with p.open('x', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for row in rows:
            w.writerow({k: 'NA' if v is None else v for k, v in row.items()})


def readcsv(rel):
    p = ROOT / rel
    with (RUN / 'logs/reads.jsonl').open('a', encoding='utf-8') as log:
        log.write(json.dumps(dict(time=now(), operation='CSV_METADATA_READ', **record(rel)), ensure_ascii=False) + '\n')
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def check(name, ok, detail=''):
    QC.append(dict(check=name, status='PASS' if ok else 'FAIL', detail=str(detail)))
    assert ok, f'{name}: {detail}'


def index(rows, keys):
    out = {}
    for r in rows:
        k = tuple(r[x] for x in keys)
        assert all(k) and k not in out, (keys, k)
        out[k] = r
    return out


def norm(v):
    if v in ('', 'NA'):
        return '<MISSING>'
    if v.lower() in ('true', 'false'):
        return v.lower()
    return v


def ratio(n, d):
    return n / d if d else None


def counts(cells):
    n = len(cells)
    t = sum(c['author_label'] == 'CD8.TPEX' for c in cells)
    return dict(n_CD8=n, n_reference_label18=t, label_CD8_proportion=ratio(t, n),
                label_contribution_to_18=t / 18, label_positive=t > 0,
                denominator_status='ZERO_CD8_NOT_EVALUABLE' if not n else ('OBSERVED_ZERO_LABEL_NOT_BIOLOGICAL_ABSENCE' if not t else 'OBSERVED_NONZERO'),
                n_frozen_candidate127=sum(c['legacy_membership'] == 'candidate127' for c in cells),
                n_frozen_supporting473=sum(c['legacy_membership'] == 'supporting473' for c in cells))


def peakrss():
    class PM(ctypes.Structure):
        _fields_ = [('cb', ctypes.c_ulong), ('PageFaultCount', ctypes.c_ulong)] + [(k, ctypes.c_size_t) for k in ['PeakWorkingSetSize', 'WorkingSetSize', 'QuotaPeakPagedPoolUsage', 'QuotaPagedPoolUsage', 'QuotaPeakNonPagedPoolUsage', 'QuotaNonPagedPoolUsage', 'PagefileUsage', 'PeakPagefileUsage']]
    p = PM()
    p.cb = ctypes.sizeof(p)
    k = ctypes.WinDLL('kernel32')
    k.GetCurrentProcess.restype = ctypes.c_void_p
    a = ctypes.WinDLL('psapi')
    a.GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.POINTER(PM), ctypes.c_ulong]
    assert a.GetProcessMemoryInfo(k.GetCurrentProcess(), ctypes.byref(p), p.cb)
    return p.PeakWorkingSetSize


def batch_relation(m, s, bi):
    """Authorized exact primary key plus bounded known-version alias check."""
    key = (m['dataset'],m['sample_batch'])
    if key in bi:
        assert bi[key]['sample_id'] == s['sample_id'], ('cross_sample_batch_STOP',key)
        assert bi[key] == s
        return 'EXACT'
    aliases = {'GSE131778_1':'GSM3819856','GSE131778_2':'GSM3819857',
               'GSE131778_3':'GSM3819858','GSE131778_4':'GSM3819859',
               'GSE131778_5':'GSM3819860','GSE131778_6':'GSM3819861',
               'GSE131778_7':'GSM3819862'}
    assert m['dataset']=='GSE131778' and aliases.get(m['sample_batch'])==s['sample_id'], ('unknown_batch_alias_STOP',key)
    return 'KNOWN_VERSION_ALIAS'


def analyze():
    start = time.perf_counter()
    assert json.loads((RUN / 'logs/M0_receipt.json').read_text(encoding='utf-8'))['status']=='PASS'
    assert args.preflight_chunk and args.preflight_exit==0
    savej('logs/preflight_actual_exit.json',dict(exit_code=args.preflight_exit,tool_chunk=args.preflight_chunk,time=now()))
    savej('logs/analysis_start.json',dict(time=now(),pid=os.getpid(),script=record(__file__),phase='LOCAL_METADATA_DISTRIBUTION',SSH=0,RDS_reads=0))
    for r in json.loads((RUN / 'logs/input_pre.json').read_text(encoding='utf-8')):
        check('preanalysis_unchanged:' + r['relative_path'], record(r['relative_path']) == r)
    # Parse only metadata; no expression sidecar or protein value input is opened.
    freeze = readcsv('results/tables/atlas_CD8_metadata_gate01_orchestrator_freeze_v1.csv')[0]
    manifest = readcsv(PREFIX + 'manifest.csv')
    check('freeze_to_manifest', freeze['source_manifest_sha256'] == digest(ROOT / (PREFIX + 'manifest.csv')))
    for suffix in ['cell_metadata','sample_manifest','donor_manifest','condition_dictionary','analysis_eligibility']:
        rel = PREFIX + suffix + '.csv'
        m = next(r for r in manifest if r['file'] == Path(rel).name)
        check('manifest_to_file:' + suffix, m['sha256'] == digest(ROOT / rel) and int(m['bytes']) == (ROOT / rel).stat().st_size)
    pred = readcsv(PRED)
    meta = readcsv(PREFIX + 'cell_metadata.csv')
    samples = readcsv(PREFIX + 'sample_manifest.csv')
    donors = readcsv(PREFIX + 'donor_manifest.csv')
    condition = readcsv(PREFIX + 'condition_dictionary.csv')
    eligibility = readcsv(PREFIX + 'analysis_eligibility.csv')
    ids = readcsv(IDS)
    historical = readcsv('results/tables/atlas_CD8_B0_distribution01_sample_coverage.csv')
    historical_donor = readcsv('results/tables/atlas_CD8_B0_distribution01_donor_pool_coverage.csv')
    pi, mi = index(pred,['barcode']), index(meta,['barcode'])
    si = index(samples, ['dataset','sample_id'])
    bi = index(samples, ['dataset','sample_batch'])
    di = index(donors, ['dataset','manifest_key'])
    ci = index(ids, ['barcode'])
    check('barcodes_zero_loss_zero_gain', len(pi) == len(mi) == 16323 and pi.keys() == mi.keys())
    target = [p for p in pred if p['author_label'] == 'CD8.TPEX']
    check('18_exact_ids', len(target) == 18 and {p['barcode'] for p in target} == {r['barcode'] for r in ids} and {r['cell_label'] for r in ids} == {f'C{i:02d}' for i in range(1,19)})
    check('11_clusters', len({p['cluster'] for p in pred}) == 11)
    roles = Counter(p['legacy_membership'] for p in pred)
    check('127_473_roles', roles == Counter(candidate127=127, supporting473=473, neither=15723), roles)
    check('18_all_neither', all(p['legacy_membership'] == 'neither' for p in target))
    # Distinguish export rendering differences from populated scientific conflicts.
    common = sorted(set(pred[0]) & set(meta[0]))
    diffs, comparison, overlay = [], [], []
    by_sample = defaultdict(list)
    for p in pred:
        m = mi[(p['barcode'],)]
        check_role = 'candidate127' if m['in_candidate127'] == 'TRUE' else ('supporting473' if m['in_supporting473'] == 'TRUE' else 'neither')
        assert p['legacy_membership'] == check_role
        key = (m['dataset'], m['sample_id'])
        assert key in si, ('unresolved_sample_key_STOP', key)
        s = si[key]
        batch_status = batch_relation(m, s, bi)
        for field in ['donor_id','donor_status','donor_evidence','condition_analysis','condition_raw','tissue_site','assay_type','enrichment_status']:
            assert norm(m[field]) == norm(s[field]), ('cell_sample_conflict',p['barcode'],field,m[field],s[field])
        for field in common:
            if p[field] != m[field]:
                diffs.append(dict(barcode=p['barcode'], field=field, prediction_value=p[field], reviewed_value=m[field], difference_type=field_class(field,p,m), authority='reviewed_v1 clinical metadata; prediction unchanged'))
        dkey = (s['dataset'], s['donor_id'] or s['working_unit_id'])
        assert dkey in di
        d = di[dkey]
        assert s['sample_id'] in d['sample_ids'].split(';')
        o = {**{'prediction_'+k:v for k,v in p.items()}, **{'reviewed_'+k:v for k,v in m.items()},
             'barcode':p['barcode'], 'cell_label':ci.get((p['barcode'],),{}).get('cell_label',''), 'source_unit_key':'::'.join(key),
             'source_sample_batch':s['sample_batch'], 'sample_batch_relation':batch_status, 'unit_type':d['row_type'], 'donor_or_pool_key':'::'.join(dkey),
             'donor_id':s['donor_id'], 'pool_id':d['manifest_key'] if d['row_type']=='pooled_condition_unit' else '',
             'n_known_individual_donors_in_pool':d['n_known_individual_donors_in_pool'],
             'source_evidence':PREFIX+'cell_metadata.csv;'+PREFIX+'sample_manifest.csv;'+PREFIX+'donor_manifest.csv',
             'technical_scrublet_fields_usage':'NOT_USED_IN_DISTRIBUTION', 'mapping_rule':'exact barcode then dataset+sample_id; independent sample_batch audit with seven authorized GSE131778 version aliases; known batch cannot point to different sample; no barcode parsing'}
        overlay.append(o)
        by_sample[key].append(p)
    for field in common:
        dr = [r for r in diffs if r['field']==field]
        comparison.append(dict(field=field,n_compared=16323,n_exact_equal=16323-len(dr),n_rendering_only=sum(r['difference_type']=='RENDERING_ONLY' for r in dr),n_partial_score_export_not_used=sum(r['difference_type']=='PARTIAL_SCORE_EXPORT_NOT_USED_IN_DISTRIBUTION' for r in dr),n_legacy_missing_as_false_not_used=sum(r['difference_type']=='LEGACY_MISSING_AS_FALSE_NOT_USED_IN_DISTRIBUTION' for r in dr),n_scientific_conflicts=sum(r['difference_type']=='UNEXPECTED_CONFLICT_STOP' for r in dr)))
    table('field_level_differences.csv', diffs, ['barcode','field','prediction_value','reviewed_value','difference_type','authority'])
    table('field_comparison_summary.csv', comparison)
    check('no_unknown_field_conflicts', not any(r['n_scientific_conflicts'] for r in comparison))
    check('partial_score_export_exact_13171',sum(r['n_partial_score_export_not_used'] for r in comparison)==13171)
    check('legacy_missing_false_exact_2993',sum(r['n_legacy_missing_as_false_not_used'] for r in comparison)==2993)
    check('sample_skeleton_54', len(si)==54)
    check('all_sample_keys_closed', set(by_sample) <= set(si))
    table('cell_source_overlay.csv', overlay)
    table('sample_batch_alias_audit.csv',[dict(barcode=o['barcode'],dataset=o['reviewed_dataset'],sample_id=o['reviewed_sample_id'],reviewed_sample_batch=o['reviewed_sample_batch'],source_sample_batch=o['source_sample_batch'],relation=o['sample_batch_relation']) for o in overlay if o['sample_batch_relation']!='EXACT'],['barcode','dataset','sample_id','reviewed_sample_batch','source_sample_batch','relation'])
    check('known_alias_scope_exact_282', sum(o['sample_batch_relation']=='KNOWN_VERSION_ALIAS' for o in overlay)==282)
    hidx = index(historical,['dataset','sample_id'])
    sample_out = []
    for s in samples:
        key = s['dataset'],s['sample_id']
        c = counts(by_sample[key])
        assert c['n_CD8']==int(s['n_cd8']) and c['n_frozen_candidate127']==int(s['n_candidate127'])
        if key in hidx:
            assert c['n_CD8']==int(hidx[key]['total_CD8'])
        else:
            assert c['n_CD8']==0
        d = di[(s['dataset'],s['donor_id'] or s['working_unit_id'])]
        sample_out.append({**s, **c, 'source_unit_key':'::'.join(key), 'unit_type':d['row_type'], 'pool_id':d['manifest_key'] if d['row_type']=='pooled_condition_unit' else '', 'n_known_individual_donors_in_pool':d['n_known_individual_donors_in_pool'], 'technical_scrublet_fields_usage':'NOT_USED_IN_DISTRIBUTION', 'treatment_value':'UNKNOWN', 'treatment_evidence':'NOT_AVAILABLE_IN_FROZEN_METADATA; Stent is not complete treatment history', 'historical_B0_denominator_check':'MATCH' if key in hidx else 'ZERO_CD8_SKELETON_ONLY'})
    table('sample_distribution.csv', sample_out)
    check('sample_totals', sum(r['n_CD8'] for r in sample_out)==16323 and sum(r['n_reference_label18'] for r in sample_out)==18)
    donor_out, donor_condition_out = [], []
    for d in donors:
        ss = [si[(d['dataset'],s)] for s in d['sample_ids'].split(';')]
        cells = [p for s in ss for p in by_sample[(s['dataset'],s['sample_id'])]]
        c = counts(cells)
        assert c['n_CD8']==int(d['n_cd8']) and c['n_frozen_candidate127']==int(d['n_candidate127'])
        donor_out.append({**d, **c, 'aggregation_level':'donor_pool_working_disjoint', 'unit_key':d['dataset']+'::'+d['manifest_key'], 'n_positive_CD8_samples':sum(len(by_sample[(s['dataset'],s['sample_id'])])>0 for s in ss), 'ratio_method':'sum label counts / sum CD8 counts; not mean sample proportions'})
        if d['row_type']=='verified_donor':
            for cond in sorted({s['condition_analysis'] for s in ss}):
                sc = [s for s in ss if s['condition_analysis']==cond]
                dc = [p for s in sc for p in by_sample[(s['dataset'],s['sample_id'])]]
                donor_condition_out.append(dict(dataset=d['dataset'],donor_id=d['donor_id'],donor_evidence=d['donor_evidence'],condition_analysis=cond,aggregation_level='donor_x_condition_SEPARATE_NOT_ADDITIVE_TO_DONOR_TOTAL',sample_ids=';'.join(s['sample_id'] for s in sc),**counts(dc)))
    table('donor_pool_distribution.csv', donor_out)
    table('donor_condition_distribution.csv', donor_condition_out)
    check('donor_pool_disjoint_totals', sum(r['n_CD8'] for r in donor_out)==16323 and sum(r['n_reference_label18'] for r in donor_out)==18)
    old_di = index(historical_donor,['dataset','record_key'])
    check('B0_donor_counts', all(int(old_di[(r['dataset'],r['manifest_key'])]['n_CD8'])==r['n_CD8'] for r in donor_out))
    check('P4_one_donor_two_conditions', sum(r['dataset']=='GSE317680' and r['donor_id']=='P4' for r in donor_out)==1 and {r['condition_analysis'] for r in donor_condition_out if r['dataset']=='GSE317680' and r['donor_id']=='P4'}=={'Ctl','Athero'})
    dataset_out, condition_out = [], []
    for ds in sorted({s['dataset'] for s in samples}):
        ss = [r for r in sample_out if r['dataset']==ds]
        dd = [r for r in donor_out if r['dataset']==ds]
        dataset_out.append(dict(dataset=ds, **counts([p for p in pred if p['dataset']==ds]), n_manifest_samples=len(ss),n_CD8_positive_samples=sum(r['n_CD8']>0 for r in ss),n_label_positive_samples=sum(r['label_positive'] for r in ss),n_authority_donor_groups=sum(r['row_type']=='verified_donor' for r in dd),n_CD8_positive_donor_groups=sum(r['row_type']=='verified_donor' and r['n_CD8']>0 for r in dd),n_label_positive_donor_groups=sum(r['row_type']=='verified_donor' and r['label_positive'] for r in dd),n_pools=sum(r['row_type']=='pooled_condition_unit' for r in dd),n_working_units=sum(r['row_type']=='working_sample_unit_not_verified_donor' for r in dd), donor_count_semantics='Evidence grade preserved; rca groups naming/design-derived, GSE314596 not donors'))
        for cond in sorted({s['condition_analysis'] for s in ss}):
            sc = [s for s in ss if s['condition_analysis']==cond]
            cs = [p for s in sc for p in by_sample[(ds,s['sample_id'])]]
            condition_out.append(dict(dataset=ds,condition_analysis=cond,**counts(cs),n_manifest_samples=len(sc),n_CD8_positive_samples=sum(s['n_CD8']>0 for s in sc),n_label_positive_samples=sum(s['label_positive'] for s in sc),n_authority_donor_groups=len({s['donor_id'] for s in sc if s['donor_id']}),n_CD8_positive_donor_groups=len({s['donor_id'] for s in sc if s['donor_id'] and s['n_CD8']>0}),donor_ids=';'.join(sorted({s['donor_id'] for s in sc if s['donor_id']})),n_pools=len({s['pool_id'] for s in sc if s['pool_id']}),known_pool_donors_metadata_only=';'.join(sorted({s['n_known_individual_donors_in_pool'] for s in sc if s['pool_id']})),assay_types=';'.join(sorted({s['assay_type'] for s in sc})),tissue_sites=';'.join(sorted({s['tissue_site'] for s in sc})),enrichment=';'.join(sorted({s['enrichment_status'] for s in sc})),treatment='UNKNOWN',disease_inference_authorized=False,pseudobulk_authorized=False,source=PREFIX+'sample_manifest.csv;'+ACCEPT))
    table('dataset_distribution.csv', dataset_out)
    table('condition_and_independent_unit_coverage.csv', condition_out)
    concentration = []
    for level, rows, keyfield in [('sample',sample_out,'source_unit_key'),('donor_pool_working',donor_out,'unit_key'),('dataset',dataset_out,'dataset')]:
        for scope in ['ALL']+sorted({r['dataset'] for r in rows}):
            rr = [r for r in rows if scope=='ALL' or r['dataset']==scope]
            valid = [r for r in rr if r['n_CD8']>0]
            ordered = sorted(valid,key=lambda r:(-r['n_reference_label18'],r[keyfield]))
            n = sum(r['n_reference_label18'] for r in rr)
            largest = ordered[0]['n_reference_label18'] if ordered else 0
            top3 = sum(r['n_reference_label18'] for r in ordered[:3])
            concentration.append(dict(level=level,scope=scope,n_skeleton_units=len(rr),n_valid_CD8_units=len(valid),n_label_positive_units=sum(r['n_reference_label18']>0 for r in rr),n_labels_scope=n,max_unit_key=ordered[0][keyfield] if largest else 'NA_NO_POSITIVE_UNIT',max_unit_n=largest,max_unit_contribution_to_18=largest/18,max_unit_contribution_within_scope=ratio(largest,n),top3_keys=';'.join(r[keyfield] for r in ordered[:3] if r['n_reference_label18']>0),top3_n=top3,top3_contribution_to_18=top3/18,top3_contribution_within_scope=ratio(top3,n),independent_replicate_claim=False))
    table('concentration_and_coverage.csv',concentration)
    so = {(s['dataset'],s['sample_id']):s for s in sample_out}
    provenance=[]
    for p in sorted(target,key=lambda p:ci[(p['barcode'],)]['cell_label']):
        m=mi[(p['barcode'],)]
        s=so[(m['dataset'],m['sample_id'])]
        semantics = {'GSE198750':'End-stage heart-failure transplant patient; sampled coronary tissue non-diseased, NOT healthy donor', 'GSE314596':'HF/Disease/Stent raw only; donor/clinical condition not validated', 'GSE317680':'Ctl/Athero/CAV distinct; P4 paired nonlesional control not automatically healthy', 'GSE131778':'Study-level atherosclerotic transplant-recipient RCA; no internal control', 'GSE184073':'SAP/ACS enriched pooled plaques; no individual donor assignment'}[p['dataset']]
        provenance.append(dict(cell_label=ci[(p['barcode'],)]['cell_label'],barcode=p['barcode'],author_label=p['author_label'],author_confidence=p['author_confidence'],confidence_semantics='author nearest-neighbor support; NOT calibrated identity probability',cluster=p['cluster'],legacy_membership=p['legacy_membership'], **{k:s[k] for k in ['dataset','sample_id','sample_batch','working_unit_id','source_unit_key','unit_type','donor_id','donor_status','donor_evidence','pool_id','n_known_individual_donors_in_pool','tissue_site','condition_raw','condition_analysis','disease_family','assay_type','enrichment_status','treatment_value','treatment_evidence']},clinical_semantics=semantics,source_key=s['dataset']+'+'+s['sample_id'],evidence_files=PREFIX+'cell_metadata.csv;'+PREFIX+'sample_manifest.csv;'+PREFIX+'donor_manifest.csv;'+ACCEPT,evidence_fields='exact barcode; dataset/sample_id/sample_batch; donor_id/status/evidence; condition_raw/analysis; tissue_site; assay_type; enrichment_status',conflicts='NONE_POPULATED_SCIENTIFIC; rendering differences separate',gaps='Treatment UNKNOWN; '+('donor/condition/site unresolved' if p['dataset']=='GSE314596' else 'no treatment history in frozen tables'),**{k:s[k] for k in ['n_CD8','n_reference_label18','label_CD8_proportion']}))
    table('reference18_provenance.csv',provenance)
    feasibility=[]
    routes=[('GSE131778','within-study disease contrast','NOT_ESTIMABLE_UNDER_CURRENT_STRUCTURE','All retained groups Atherosclerosis; no internal control, 4 named/design donor groups including zero-CD8 rca4','Separate authorized matched comparator design; treatment/context harmonization'),('GSE198750','within-study disease contrast','NOT_ESTIMABLE_UNDER_CURRENT_STRUCTURE','Only Non_diseased_reference arteries from 3 heart-failure patients; repeated CA libraries are not extra donors','A valid diseased tissue comparator and treatment/context linkage under separate design'),('GSE184073','SAP vs ACS','NOT_ESTIMABLE_UNDER_CURRENT_STRUCTURE','One CD45+ pooled library per condition; 4/3 donors not individually observable; library/pool and condition confounded','Independent biological pools or verified individual cell-to-donor mapping; not unpooling by inference'),('GSE314596','within-study disease contrast','UNDETERMINED_METADATA_GAP','26 sampleIDs not verified donors; frozen condition UNKNOWN; HF/Stent cannot define contrast','Validated sample-to-patient and tissue lesion/clinical condition table with treatment provenance'),('GSE317680','Ctl vs Athero, distinct from CAV','POTENTIALLY_COMPARABLE_REQUIRES_SEPARATE_DESIGN','Within-study condition labels and Pt linkage exist; P4 is paired; actual CD8-positive Athero only P4, so population effect precision/estimability is severely restricted','Separate donor/pair-aware estimand and adequacy design; zero-CD8 V3 is not an observed proportion; treatment covariates'),('GSE317680','Ctl vs CAV, distinct from Athero','POTENTIALLY_COMPARABLE_REQUIRES_SEPARATE_DESIGN','Within-study Pt/conditions available but CAV and Ctl donor/context/tissue imbalance and sparse CD8; no claim of sufficient power','Separate design addressing donor structure, transplantation/clinical context, treatment and sampling site'),('GSE317680','Athero vs CAV','DESCRIPTIVE_ONLY','Distinct conditions retained; current CD8-positive Athero one donor, CAV two; cells cannot replace independent donors','Independent donor coverage and predefined design required, no cell-level tests'),('GSE131778;GSE198750','cross-study Atherosclerosis vs Non_diseased_reference','NOT_ESTIMABLE_UNDER_CURRENT_STRUCTURE','Condition coincides with dataset; different source/platform/tissue sampling; non-diseased tissue is not healthy patient','A design with condition overlap across studies plus harmonized clinical and sampling metadata'),('ALL','combined disease comparison','NOT_ESTIMABLE_UNDER_CURRENT_STRUCTURE','No common validated clinical estimand across UNKNOWN, Ctl, Athero, CAV, SAP/ACS pools and non-diseased reference; enrichment/platform/unit confounding','Separately authorized study-specific contrast design; no automatic pooling')]
    for ds,route,status,reason,gap in routes:
        coverage=[r for r in condition_out if ds=='ALL' or r['dataset'] in ds.split(';')]
        feasibility.append(dict(dataset_scope=ds,route=route,feasibility_class=status,reason=reason,group_coverage_json=json.dumps(coverage,ensure_ascii=False),single_study=ds!='ALL' and ';' not in ds,treatment='UNKNOWN_NOT_UNTREATED',disease_significance_authorized=False,pseudobulk_authorized=False,minimal_missing_material=gap,evidence=ACCEPT+' sections 4-5; '+PREFIX+'condition_dictionary.csv; tables/condition_and_independent_unit_coverage.csv',proposed_only=True))
    table('disease_comparison_feasibility.csv',feasibility)
    table('minimal_metadata_gaps.csv',[{k:r[k] for k in ['dataset_scope','route','feasibility_class','minimal_missing_material','evidence']} for r in feasibility])
    table('source_evidence_registry.csv',[
        dict(source=PRED,fields='barcode/author_label/author_confidence/cluster/legacy_membership',priority='Sole frozen label/denominator',use='No confidence filter;18 all neither',limit='TIL reference-dependent label, not confirmed identity'),
        dict(source=PREFIX+'cell_metadata.csv',fields='barcode and reviewed clinical fields',priority='Exact cell metadata overlay',use='No old field rewrite; missing working_unit not missing sample',limit='UNKNOWN remains UNKNOWN'),
        dict(source=PREFIX+'sample_manifest.csv',fields='dataset+sample_id/sample_batch; donor/condition/site/assay/enrichment',priority='Full sample skeleton',use='54 rows including zero-CD8',limit='No treatment history columns; Stent not complete treatment'),
        dict(source=PREFIX+'donor_manifest.csv',fields='manifest_key,row_type,donor_evidence,sample_ids,n_known_individual_donors_in_pool',priority='Authorized unit relationship',use='Pool not split; P4 not doubled',limit='rca naming/design grade; GSE314596 unresolved'),
        dict(source=ACCEPT,fields='sections 3-5',priority='Formal freeze supersedes historical PROVISIONAL manifest status and withdrawn clinical fingerprint',use='Study/patient versus tissue semantics from accepted local evidence; no new web verification',limit='No clinical inference authorization'),
        dict(source=PREFIX+'condition_dictionary.csv;'+PREFIX+'analysis_eligibility.csv',fields='condition rules and eligible',priority='Frozen interpretation restrictions',use='No merged Ctl/Athero/CAV, no disease tests',limit='Metadata descriptive permission not scientific efficacy'),
        dict(source=IDS,fields='cell_label/barcode only used',priority='C01-C18 ID provenance',use='Exact ID join; no protein values read',limit='Prior assay coverage not denominator'),
        dict(source='results/tables/atlas_CD8_B0_distribution01_sample_coverage.csv;results/tables/atlas_CD8_B0_distribution01_donor_pool_coverage.csv',fields='dataset/sample_id or record_key; total_CD8/n_CD8',priority='Historical count crosscheck only',use='Not reuse 127 numerator/matching; older sample_batch not authoritative current sample key',limit='No old technical metrics analyzed')])
    table('denominator_definitions.csv',[
        dict(metric='label_CD8_proportion',numerator='exact author_label CD8.TPEX in unit',denominator='all frozen CD8 in same unit including127/473',zero='0/n positive is observed zero; 0/0=NA'),
        dict(metric='label_contribution_to_18',numerator='unit label count',denominator='18 frozen reference labels',zero='Zero contribution does not mean biological absence'),
        dict(metric='donor_fraction',numerator='sum labels across donor libraries',denominator='sum CD8 across donor libraries',zero='Do not average library fractions; zero CD8 donor NA'),
        dict(metric='P4',numerator='P4 total OR donor-condition totals',denominator='corresponding P4 CD8',zero='Two independent reporting granularities, never sum both'),
        dict(metric='known_pool_donors',numerator='not a cell-derived numerator',denominator='not independent cell-to-donor replicates',zero='4/3 are metadata only'),
        dict(metric='scope',numerator='18 reference labels NOT new candidate',denominator='16323 fixed CD8 NOT whole-tissue cells/ADT subset/neither-only',zero='No abundance disease inference')])
    for rows in [sample_out,donor_out,dataset_out,condition_out,donor_condition_out]:
        check('valid_numerator_denominator_'+str(len(rows)),all(0<=r['n_reference_label18']<=r['n_CD8'] and ((r['label_CD8_proportion'] is None)==(r['n_CD8']==0)) for r in rows))
    check('pool_counts_not_individuals', sum(r['row_type']=='pooled_condition_unit' for r in donor_out)==2 and not any(r['donor_id'] for r in donor_out if r['row_type']=='pooled_condition_unit'))
    check('GSE314596_donor_unknown', not any(r['donor_id'] for r in sample_out if r['dataset']=='GSE314596'))
    check('all_disease_pseudobulk_false', all(r['eligible']=='FALSE' for r in eligibility if r['analysis_type'] in ['disease_inference','pseudobulk']))
    post=[]
    for r in json.loads((RUN / 'logs/input_pre.json').read_text(encoding='utf-8')):
        p=record(r['relative_path'])
        check('post_unchanged:'+r['relative_path'], p==r)
        post.append(p)
    savej('logs/input_post.json',post)
    supplement_pre=json.loads((RUN/'logs/supplement_input_pre.json').read_text(encoding='utf-8'))
    supplement_post=[record(r['relative_path']) for r in supplement_pre]
    check('resume_inputs_pre_post_identical', supplement_pre==supplement_post)
    savej('logs/supplement_input_post.json',supplement_post)
    table('qc_checks.csv',QC)
    peak=peakrss()
    assert peak<=2*1024**3
    savej('logs/resource_receipt.json',dict(pid=os.getpid(),workers=1,threads=1,peak_RSS_bytes=peak,memory_limit_bytes=2*1024**3,elapsed_seconds=time.perf_counter()-start,SSH=0,RDS_reads=0,expression_reads=0,protein_values_read=0))
    overall=next(r for r in concentration if r['level']=='sample' and r['scope']=='ALL')
    lines=['# HUMAN-REFERENCE18-DISTRIBUTION-01 执行证据报告','', '计算已完成；最终退出与交付状态见 logs/actual_exit.json 和 delivery_status.json。执行者不替代统筹验收。','', '## 核心结果','', '本轮只读本地冻结参考标签与 reviewed-v1 metadata；16323 CD8、127/473及18全neither保持。18是reference-CD8.TPEX工作标签，不是确认身份或新candidate。','', '| Dataset | 全CD8 | 参考标签n | 标签/CD8 | 阳性sample / 有CD8 sample |','|---|---:|---:|---:|---:|']
    lines += [f"| {r['dataset']} | {r['n_CD8']} | {r['n_reference_label18']} | {r['label_CD8_proportion']:.6%} | {r['n_label_positive_samples']}/{r['n_CD8_positive_samples']} |" for r in dataset_out]
    lines += ['',f"54个manifest样本全部保留；有CD8样本{overall['n_valid_CD8_units']}个，标签阳性{overall['n_label_positive_units']}个。最大单位{overall['max_unit_key']}贡献{overall['max_unit_n']}/18（{overall['max_unit_contribution_to_18']:.2%}），top3贡献{overall['top3_n']}/18（{overall['top3_contribution_to_18']:.2%}）。这是标签贡献，不是unit内比例，也不是独立复现数。",'','18细胞精确来源：','']
    lines += [f"- {r['cell_label']}：{r['dataset']} / {r['sample_id']}；donor={r['donor_id'] or 'UNKNOWN'}；condition={r['condition_analysis']}；本sample {r['n_reference_label18']}/{r['n_CD8']}。" for r in provenance]
    lines += ['', '## 可比较与不可比较的边界','', '可直接描述完整分母的样本/数据集/已授权donor与pool分布。GSE314596占12/18，但sampleID不等于donor；GSE198750的5个标签按patient聚合，非病变冠脉并非健康供体。GSE317680保留Ctl/Athero/CAV与P4配对，donor总量和donor×condition分别输出，不能相加。', '', 'GSE317680存在同研究临床对照结构，因此部分路线标为可能进入单独设计，而非当前统计充分或获得疾病分析授权。实际CD8覆盖、零CD8供体及配对不平衡列在condition表；Athero现有CD8仅P4，不支持把细胞当人群重复。GSE131778与GSE198750内部各单一条件，跨研究疾病/参考差异与dataset完全混杂；SAP/ACS各一个混池不可作个体供体比较；GSE314596临床映射尚缺。具体逐路线分类与最少缺口见feasibility表。', '', '治疗资料在本轮权威metadata不可得，统一UNKNOWN，不把Stent或空值解释为完整治疗史/未治疗。没有重新查询外部资料。0标签为观察零，0-CD8为NA；稀少不证明生物学不存在。', '', '## QC / 问题 / 交付','', f"16323条barcode一对一闭合；54样本骨架、44个donor/pool/working记录保留，层级计数和历史B0分母一致。字段差异逐条保留；除已核技术缺失模式外，临床/主键字段无新冲突。Scrublet存在13171条PARTIAL_SCORE_EXPORT及2993条LEGACY_MISSING_AS_FALSE，明确NOT_USED_IN_DISTRIBUTION；不能称全部技术字段一致或将不可用FALSE当测得阴性。不回写或补齐原表。{sum(1 for p in pred if norm(p['working_unit_id'])=='<MISSING>')}条旧working_unit缺失不等于来源不明。", '', '使用数据质量技能的定向检查保护了主键、零分母和层级聚合；未额外生成图或统计检验。18项输入（17项freeze内加authorization文件）pre/post保全。代码、toy/start/reads/resource/actual-exit、QC、required与output manifests共同组成包。全部CSV在tables，日志在logs；没有SSH/RDS/表达或蛋白数值读取、P值、重标注、阈值调整、Mouse或下游动作。', '', 'Changes from plan：科学规则无变更。原v1真实exit1（14f6e9）及v2真实exit1（59a870）保留。完整链核查后统筹resume02授权v3仅修七个别名/两类已核technical缺失及交付接口，技术链不用于分析；独立resume02保存正式输出，父级失败审计非本次权威分布结果。完整接口预检通过后只恢复未执行的计数与报告。STATUS未改。', '', '建议下一步指令：请统筹者验收本分布证据包与疾病可行性分类；本执行者停止，不启动后续比较。','']
    with (RUN/'executor_evidence_report_zh.md').open('x',encoding='utf-8') as f:
        f.write('\n'.join(lines))
    savej('logs/analysis_return.json',dict(time=now(),status='ANALYSIS_RETURNED_PENDING_ACTUAL_PROCESS_EXIT',dataset_results=dataset_out,concentration=overall,QC_failures=0))
    print(json.dumps(dict(stage='ANALYSIS_RETURN',datasets=dataset_out,concentration=overall,QC=len(QC),peak_RSS_bytes=peak),ensure_ascii=False),flush=True)



RESUME_AUTH='reports/tasks/HUMAN-REFERENCE18-DISTRIBUTION-01_chain_review_resume02_v1.md'
RESUME_SHA='9325d8a4aa16a9e2773892a05af6cad70066ecdb1fabbc9f4eabf33bdd6329a4'


def field_class(field,p,m):
    a,b=p[field],m[field]
    if a==b: return 'EXACT'
    if norm(a)==norm(b): return 'RENDERING_ONLY'
    if (field=='scrublet_score' and p['dataset']==m['dataset']=='GSE314596'
        and b=='' and norm(a)!='<MISSING>'
        and norm(m['scrublet_high_gt_0_2'])=='false'
        and norm(p['scrublet_score_available'])==norm(m['scrublet_score_available'])=='true'):
        if float(a)<=0.2:
            return 'PARTIAL_SCORE_EXPORT_NOT_USED_IN_DISTRIBUTION'
    if (field=='scrublet_high_gt_0_2'
        and norm(p['scrublet_score_available'])==norm(m['scrublet_score_available'])=='false'
        and norm(a)=='<MISSING>' and norm(b)=='false'):
        return 'LEGACY_MISSING_AS_FALSE_NOT_USED_IN_DISTRIBUTION'
    return 'UNEXPECTED_CONFLICT_STOP'


def verify_required(base, required):
    assert len(required)==len(set(required))
    for rel in required:
        p=base/rel
        assert p.is_file(), ('missing_required',rel)
        assert p.resolve().is_relative_to(base.resolve()), ('outside_root',rel)
    return True


def preflight():
    global RUN
    assert not RUN.exists(), 'No overwrite/retry'
    (RUN/'logs').mkdir(parents=True)
    (RUN/'tables').mkdir()
    savej('logs/start_receipt.json',dict(time=now(),pid=os.getpid(),python=sys.version,script=record(__file__),stage='RESUME02_INTERFACE_PREFLIGHT',workers=1,threads=1,memory_limit_bytes=2*1024**3,SSH=0,RDS_reads=0))
    check('resume_authorization_hash',digest(ROOT/RESUME_AUTH)==RESUME_SHA)
    check('authorization_hash',digest(ROOT/AUTH)==AUTH_SHA)
    freeze=json.loads((ROOT/AUTH).read_text(encoding='utf-8-sig'))
    pre=[]
    for r in freeze['inputs']:
        got=record(r['relative_path'])
        check('frozen_input:'+r['relative_path'],got['sha256']==r['sha256'] and got['bytes']==r['bytes'])
        pre.append(got)
    pre.append(record(AUTH))
    savej('logs/input_pre.json',pre)
    supplement=[RESUME_AUTH,'reports/tasks/HUMAN-REFERENCE18-DISTRIBUTION-01_key_interface_resume_v1.md',
                'scripts/atlas/HUMAN_REFERENCE18_DISTRIBUTION_01_executor_v1.py',
                'scripts/atlas/HUMAN_REFERENCE18_DISTRIBUTION_01_executor_v2.py',
                'scripts/atlas/HUMAN_REFERENCE18_DISTRIBUTION_01_executor_v3.py',
                'scripts/governance/HUMAN_REFERENCE18_DISTRIBUTION_01_controller_chain_check_v1.py',
                'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/controller_review_v1/controller_chain_check_v1.json',
                'scripts/atlas/12_cd8_metadata_gate01_r1.py']
    savej('logs/supplement_input_pre.json',[record(p) for p in supplement])
    parent_files=[p for p in PARENT.rglob('*') if p.is_file() and not p.is_relative_to(RUN)]
    savej('logs/parent_failure_evidence_pre.json',[record(p) for p in sorted(parent_files)])
    original=json.loads((PARENT/'logs/M0_receipt.json').read_text(encoding='utf-8'))
    check('original_M0_reused',original['status']=='PASS')
    # Scoped semantic fixtures, no expression or study-state computation.
    for i,gsm in enumerate(['GSM3819856','GSM3819857','GSM3819858','GSM3819859','GSM3819860','GSM3819861','GSM3819862'],1):
        sm=dict(dataset='GSE131778',sample_id=gsm,sample_batch='GSE131778_'+gsm)
        cm=dict(sm,sample_batch='GSE131778_'+str(i))
        check('fixture_alias_'+str(i),batch_relation(cm,sm,{(sm['dataset'],sm['sample_batch']):sm})=='KNOWN_VERSION_ALIAS')
    bad=False
    try: batch_relation(cm,sm,{(cm['dataset'],cm['sample_batch']):dict(sm,sample_id='OTHER')})
    except AssertionError: bad=True
    check('fixture_cross_sample_reject',bad)
    pp=dict(dataset='GSE314596',scrublet_score='0.1',scrublet_score_available='True',scrublet_high_gt_0_2='False')
    mm=dict(pp,scrublet_score='',scrublet_score_available='TRUE',scrublet_high_gt_0_2='FALSE')
    check('fixture_partial_export',field_class('scrublet_score',pp,mm)=='PARTIAL_SCORE_EXPORT_NOT_USED_IN_DISTRIBUTION')
    check('fixture_unknown_score_reject',field_class('scrublet_score',dict(pp,scrublet_score='0.3'),mm)=='UNEXPECTED_CONFLICT_STOP')
    check('fixture_unknown_clinical_reject',field_class('condition_analysis',dict(pp,condition_analysis='A'),dict(mm,condition_analysis='B'))=='UNEXPECTED_CONFLICT_STOP')
    check('fixture_missing_high',field_class('scrublet_high_gt_0_2',dict(pp,scrublet_score_available='False',scrublet_high_gt_0_2='NA'),dict(mm,scrublet_score_available='FALSE'))=='LEGACY_MISSING_AS_FALSE_NOT_USED_IN_DISTRIBUTION')
    toy_counts=counts([dict(author_label='CD8.TPEX',legacy_membership='neither'),dict(author_label='CD8.CM',legacy_membership='candidate127')])
    check('fixture_count_membership_and_denominator',toy_counts['n_CD8']==2 and toy_counts['n_reference_label18']==1 and toy_counts['label_CD8_proportion']==0.5 and toy_counts['n_frozen_candidate127']==1)
    # Actual metadata interface audit, not distribution calculation.
    pp=readcsv(PRED); mm=readcsv(PREFIX+'cell_metadata.csv')
    ss=readcsv(PREFIX+'sample_manifest.csv'); dd=readcsv(PREFIX+'donor_manifest.csv')
    mi=index(mm,['barcode']); si=index(ss,['dataset','sample_id']); bi=index(ss,['dataset','sample_batch']); di=index(dd,['dataset','manifest_key'])
    check('54_44_interfaces',len(si)==54 and len(di)==44)
    check('16323_exact_closure',len(pp)==len(mi)==16323 and {p['barcode'] for p in pp}=={m['barcode'] for m in mm})
    categories=Counter()
    both_scores=0
    for p in pp:
        m=mi[(p['barcode'],)]
        sm=si[(m['dataset'],m['sample_id'])]
        batch_relation(m,sm,bi)
        dm=di[(sm['dataset'],sm['donor_id'] or sm['working_unit_id'])]
        assert sm['sample_id'] in dm['sample_ids'].split(';')
        for field in set(p)&set(m):
            categories[(field,field_class(field,p,m))]+=1
        if norm(p['scrublet_score'])!='<MISSING>' and norm(m['scrublet_score'])!='<MISSING>':
            assert float(p['scrublet_score'])==float(m['scrublet_score'])
            both_scores+=1
    check('159_double_present_scores_equal',both_scores==159)
    check('known_missingness_pattern_counts',categories[('scrublet_score','PARTIAL_SCORE_EXPORT_NOT_USED_IN_DISTRIBUTION')]==13171 and categories[('scrublet_high_gt_0_2','LEGACY_MISSING_AS_FALSE_NOT_USED_IN_DISTRIBUTION')]==2993)
    check('no_unexpected_field_patterns',not any(n for (f,k),n in categories.items() if k=='UNEXPECTED_CONFLICT_STOP'))
    # Exercise actual exclusive writers in an explicitly synthetic subdirectory.
    main_run=RUN
    RUN=main_run/'interface_fixture'
    (RUN/'tables').mkdir(parents=True); (RUN/'logs').mkdir()
    table('toy.csv',[dict(n=0,d=0,proportion=ratio(0,0)),dict(n=0,d=2,proportion=ratio(0,2))])
    with (RUN/'tables/toy.csv').open(encoding='utf-8-sig',newline='') as f:
        toy=list(csv.DictReader(f))
    check('writer_NA_and_zero',toy[0]['proportion']=='NA' and float(toy[1]['proportion'])==0)
    collision=False
    try: table('toy.csv',[dict(n=2)])
    except FileExistsError: collision=True
    check('exclusive_writer_rejects_existing',collision)
    missing=False
    try: verify_required(RUN,['DOES_NOT_EXIST'])
    except AssertionError: missing=True
    check('required_missing_prevents_completion',missing)
    savej('logs/synthetic_exit.json',dict(synthetic=True,exit_code=0,not_real_analysis=True))
    verify_required(RUN,['tables/toy.csv','logs/synthetic_exit.json'])
    savej('fixture_manifest.json',[dict(relative_path=p.relative_to(RUN).as_posix(),bytes=p.stat().st_size,sha256=digest(p)) for p in RUN.rglob('*') if p.is_file()])
    RUN=main_run
    # Static writer/consumer inventory before the only authorized real invocation.
    import ast
    tree=ast.parse(Path(__file__).read_text(encoding='utf-8'))
    inventory=[]
    for node in ast.walk(tree):
        if isinstance(node,ast.FunctionDef) and node.name in ['analyze','finalize']:
            for call in ast.walk(node):
                if isinstance(call,ast.Call) and isinstance(call.func,ast.Name) and call.func.id in ['table','savej'] and call.args and isinstance(call.args[0],ast.Constant):
                    rel=('tables/' if call.func.id=='table' else '')+call.args[0].value
                    check('writer_target_absent:'+rel,not (RUN/rel).exists())
                    inventory.append(dict(function=node.name,line=call.lineno,relative_path=rel,root='resume02',exists_before=False))
    table('preflight_writer_consumer_inventory.csv',inventory)
    check('preflight_memory_within_2GiB',peakrss()<=2*1024**3)
    savej('logs/M0_receipt.json',dict(time=now(),status='PASS',original_M0_reused=True,checks=QC,shared_field_categories=[dict(field=f,category=c,n=n) for (f,c),n in categories.items()],peak_RSS_bytes=peakrss()))
    print(json.dumps(dict(stage='RESUME02_INTERFACE_PREFLIGHT',status='PASS',checks=len(QC),RSS=peakrss()),ensure_ascii=False),flush=True)


def finalize(chunk, code):
    assert code==0 and chunk
    result=json.loads((RUN/'logs/analysis_return.json').read_text(encoding='utf-8'))
    assert result['QC_failures']==0
    required=['tables/'+n for n in ['reference18_provenance.csv','cell_source_overlay.csv','field_level_differences.csv','field_comparison_summary.csv','sample_distribution.csv','dataset_distribution.csv','donor_pool_distribution.csv','donor_condition_distribution.csv','condition_and_independent_unit_coverage.csv','concentration_and_coverage.csv','disease_comparison_feasibility.csv','minimal_metadata_gaps.csv','source_evidence_registry.csv','denominator_definitions.csv','qc_checks.csv','sample_batch_alias_audit.csv','preflight_writer_consumer_inventory.csv']]+['executor_evidence_report_zh.md']+['logs/'+n for n in ['start_receipt.json','M0_receipt.json','input_pre.json','input_post.json','supplement_input_pre.json','supplement_input_post.json','parent_failure_evidence_pre.json','analysis_start.json','reads.jsonl','resource_receipt.json','analysis_return.json','preflight_actual_exit.json']]
    verify_required(RUN,required)
    for name in ['input_pre.json','supplement_input_pre.json','parent_failure_evidence_pre.json']:
        initial=json.loads((RUN/'logs'/name).read_text(encoding='utf-8'))
        assert [record(r['relative_path']) for r in initial]==initial, name
    savej('logs/actual_exit.json',dict(observed_time=now(),exit_code=code,tool_chunk_id=chunk,phase='resume02_analyze',parent_v1_exit=1,parent_v1_chunk='14f6e9',parent_v2_exit=1,parent_v2_chunk='59a870',log_root=str(RUN/'logs'),log_note='Native stdout/stderr retained in sibling resume02 invocation logs, included by final collection'))
    savej('delivery_status.json',dict(status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',task='HUMAN-REFERENCE18-DISTRIBUTION-01',scientific_verdict='NOT_EXECUTOR_AUTHORITY',technical_scrublet_fields_usage='NOT_USED_IN_DISTRIBUTION',downstream_started=False,SSH=0,RDS_reads=0))
    required+=['logs/actual_exit.json','delivery_status.json']
    savej('required_artifact_manifest.json',[dict(relative_path=p,present=True,bytes=(RUN/p).stat().st_size,sha256=digest(RUN/p)) for p in required])
    files=sorted(p for p in RUN.rglob('*') if p.is_file())
    scripts=sorted((ROOT/'scripts/atlas').glob('HUMAN_REFERENCE18_DISTRIBUTION_01_*.py'))
    savej('output_manifest.json',dict(self_excluded=True,files=[dict(relative_path=p.relative_to(RUN).as_posix(),bytes=p.stat().st_size,sha256=digest(p)) for p in files],scripts=[record(p) for p in scripts],parent_failure_evidence=[record(PARENT/'return_output_manifest.json'),record(PARENT/'fullchain_audit01/manifest.json')],supplement_inputs=json.loads((RUN/'logs/supplement_input_pre.json').read_text(encoding='utf-8'))))
    print(json.dumps(dict(status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',files=len(files),required=len(required),manifest_sha256=digest(RUN/'output_manifest.json')),ensure_ascii=False))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('stage',choices=['preflight','analyze','finalize'])
    ap.add_argument('--chunk')
    ap.add_argument('--preflight-chunk')
    ap.add_argument('--preflight-exit',type=int)
    ap.add_argument('--exit-code',type=int)
    args=ap.parse_args()
    try:
        if args.stage=='preflight': preflight()
        elif args.stage=='analyze': analyze()
        else: finalize(args.chunk,args.exit_code)
    except Exception:
        if RUN.exists():
            p=RUN/'logs'/('error_'+args.stage+'_'+datetime.now().strftime('%Y%m%dT%H%M%S')+'.log')
            with p.open('x',encoding='utf-8') as f: f.write(traceback.format_exc())
        raise
