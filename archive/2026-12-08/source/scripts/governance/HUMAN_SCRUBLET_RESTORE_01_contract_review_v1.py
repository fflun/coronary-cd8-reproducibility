"""Controller full-chain contract check. Reads saved tables only; no effects/RDS/SSH."""
from pathlib import Path
import csv, json, hashlib, collections

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'reports/reviews/HUMAN-SCRUBLET-RESTORE-01_contract_checks_v1.json'
PARENT = ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables'
VIEW = 'GSE314596_scrublet_le_0_2'
checks = []

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def jread(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def rows(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def check(ok, name):
    checks.append({'check': name, 'pass': bool(ok)})
    if not ok:
        raise AssertionError(name)

def files_match(records, label):
    for rec in records:
        p = ROOT / rec['path']
        check(p.suffix.lower() != '.rds', label + ': no object read')
        check(p.is_file() and p.stat().st_size == rec['bytes'] and sha(p) == rec['sha256'], label + ': ' + rec['path'])

def main():
    check(not OUT.exists(), 'new review output only')
    freeze = jread(ROOT/'results/tables/HUMAN-SCRUBLET-RESTORE-01_task_freeze_v1.json')
    check(len(freeze['inputs']) == 87, '87 frozen input records')
    files_match(freeze['inputs'], 'frozen live')
    manifest = jread(ROOT/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run01/logs/output_manifest.json')
    artifacts = manifest['required_artifacts']
    check(len(artifacts) == 10 and len({r['path'] for r in artifacts}) == 10, '10 unique RETURN artifacts')
    files_match(artifacts, 'RETURN package')
    code = (ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_science_v2.R').read_text(encoding='utf-8-sig')
    check('semantic[[kk]]<-effect_rows(ti,rr,allfeatures,base)' in code, 'F1 primary and cluster use allfeatures')
    check('effect_rows(ti,rr,newfeatures,data.table(u,contrast=con,view=view))' in code, 'F1 fixed views use newfeatures')
    task = (ROOT/'reports/tasks/HUMAN-CD8-BIOLOGY-01_executor_task_v1.md').read_text(encoding='utf-8-sig')
    check('新增轴只做有限固定敏感性' in task and '全部旧12program的primary和旧敏感性结果优先引用，不重复B1' in task, 'original scientific task restricts new fixed sensitivities')
    effects = rows(PARENT/'all_unit_effects.csv')
    keys = ['view','contrast','dataset','unit_id','unit_level','feature']
    keyset = {tuple(r[k] for k in keys) for r in effects}
    check(len(effects) == len(keyset) == 14773, '14773 unique existing effect keys')
    feature_set = set(rows(PARENT/'new_axis_cell_scores.csv')[0]) - {'barcode','dataset','unit_id','primary','candidate_full127','supporting473'}
    feature_set |= {'depth_nCount','depth_nFeature'}
    check(len(feature_set) == 13, '11 saved new features plus 2 frozen depth fields')
    feature_scope = []
    for (view, contrast), rr in sorted(group(effects, ('view','contrast')).items()):
        feats = sorted({r['feature'] for r in rr})
        units = {(r['dataset'], r['unit_id'], r['unit_level']) for r in rr}
        expected_n = 25 if contrast != 'B1_fixed_1to5' and view in ('primary','same_cluster') else 13
        check(len(feats) == expected_n, f'feature dispatch {view}/{contrast}={expected_n}')
        if expected_n == 13:
            check(set(feats) == feature_set, f'exact newfeatures {view}/{contrast}')
        feature_scope.append({'view':view,'contrast':contrast,'rows':len(rr),'units':len(units),'features':feats})
    affected = [r for r in effects if r['view'] == VIEW]
    check(len(affected) == 2249, 'fixed Scrublet view 2249 existing keys')
    check(all(r['applicable'] == ('TRUE' if r['dataset']=='GSE314596' else 'FALSE') for r in affected), 'dataset applicability matches original scope')
    check(all(r['effect'] in ('NA','') for r in affected), 'old Scrublet view has no computed effect')
    changing = [r for r in affected if r['dataset']=='GSE314596']
    check(len(changing)==1287, '1287 applicable keys may change; other 962 remain NA')
    role = rows(PARENT/'reference_role_prelock.csv')
    bybar = {r['barcode']:r for r in role}
    check(len(bybar)==len(role)==16323, 'role one cell one row')
    targets = {r['barcode'] for r in role if r['candidate_full127']=='TRUE'}
    support = {r['barcode'] for r in role if r['supporting473']=='TRUE'}
    primary = {r['barcode'] for r in role if r['primary']=='TRUE'}
    pairs = rows(PARENT/'frozen_matching_trace.csv')
    refs = {r['barcode'] for r in pairs}
    check((len(targets),len(support),len(primary),len(refs))==(127,473,126,630) and not targets&support and not refs&(targets|support), 'membership and references unchanged')
    check(len({bybar[b]['stratum_id'] for b in primary})==60, '60 strata')
    check(set(collections.Counter(r['pairing_candidate_barcode'] for r in pairs).values())=={5}, 'fixed 1to5 preserved')
    check(all(bybar[r['barcode']]['stratum_id']==bybar[r['pairing_candidate_barcode']]['stratum_id'] for r in pairs), 'no cross-stratum references')
    check(sum(r['eligible']=='TRUE' for r in role)==15723, 'F1 original eligible pool 15723')
    check(not any(r['eligible']=='TRUE' and (r['candidate_full127']=='TRUE' or r['supporting473']=='TRUE') for r in role), 'F1 excludes 127 and 473')
    for file, expected, key in [('new_axis_cell_scores',16323,['barcode']),('cohort_direction_summary',1530,['view','contrast','dataset','feature']),('claim_evidence_table',234,['dataset','contrast','feature'])]:
        rr=rows(PARENT/(file+'.csv'))
        check(len(rr)==expected and len({tuple(r[k] for k in key) for r in rr})==expected, f'{file} schema and keys')
    summaries=rows(PARENT/'cohort_direction_summary.csv')
    check(len([r for r in summaries if r['view']==VIEW])==234, '234 existing Scrublet summary keys; no fabricated absent F0 cohorts')
    check(len([r for r in summaries if r['view']==VIEW and r['dataset']=='GSE314596'])==52, 'only 52 applicable summary keys')
    claim=rows(PARENT/'claim_evidence_table.csv')
    check(all(r['identity_upgrade']=='FALSE' and r['disease_inference']=='FALSE' and r['independent_evidence']=='FALSE' for r in claim), 'scientific claim limits remain closed')
    inventory={p.stem: {'rows': len(rows(p)), 'columns': list(rows(p)[0]) if rows(p) else []} for p in PARENT.glob('*.csv') if p.stem in ['stratum_function_effects','unit_function_effects','semantic_comparator_effects','same_cluster_sensitivity','leave_one_unit_out','fixed_robustness','depth_and_concentration_context','donor_condition_function_description','sensitivity_applicability_prelock','feature_information','contrast_definition_dependency']}
    check(len(inventory)==11, 'all downstream dependency table schemas available')
    result={'status':'CONTRACT_ERROR_CONFIRMED_MINIMAL_CLARIFICATION_REQUIRED', 'scope':'CONTROLLER_SAVED_TABLE_CONTRACT_REVIEW_NO_NEW_EFFECTS', 'checks':checks, 'feature_scope':feature_scope, 'scrublet_features':sorted(feature_set), 'existing_all_unit_key_fields':keys, 'existing_all_unit_keys':len(keyset),'scrublet_existing_keys':len(affected),'scrublet_applicable_existing_keys':len(changing),'scrublet_not_applicable_keys':len(affected)-len(changing),'downstream_inventory':inventory,'RDS_reads':0,'SSH_calls':0,'new_effects_computed':False,'frozen_inputs_modified':False}
    # Read-only preservation recheck includes STATUS, source, code and all old scientific tables.
    for r in freeze['inputs']:
        check(sha(ROOT/r['path'])==r['sha256'], 'post unchanged '+r['path'])
    with OUT.open('x',encoding='utf-8') as f:
        json.dump(result,f,ensure_ascii=False,indent=2)
    print(json.dumps({'checks':len(checks),'all_pass':all(r['pass'] for r in checks),'output':str(OUT),'sha256':sha(OUT),'view_rows':len(affected),'applicable_rows':len(changing)},ensure_ascii=False))

def group(rr, keys):
    result=collections.defaultdict(list)
    for r in rr:
        result[tuple(r[k] for k in keys)].append(r)
    return result

if __name__=='__main__':
    main()
