"""Controller local closeout checks. Existing synthetic tables/metadata only; no RDS/main."""
from pathlib import Path
import csv, json, hashlib, sys, copy
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_preflight01'
NEW = ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_closeout01'
OUT = ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_closeout_controller_review01'

def sha(p):
    p = Path(p)
    assert p.suffix.lower() != '.rds', 'Controller does not read/hash RDS'
    return hashlib.sha256(p.read_bytes()).hexdigest()

def readj(p): return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def rows(p):
    with Path(p).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def main():
    assert NEW.is_dir(), 'Wait for executor evidence package'
    assert not OUT.exists(), 'Preserve prior Controller result'
    checks = []
    def ck(name, ok, evidence):
        checks.append(dict(check=name, passed=bool(ok), evidence=evidence))
    frozen = readj(ROOT / 'results/tables/HUMAN-CD8-BIOLOGY-01-E2E-IR1-CLOSEOUT-01_task_freeze_v1.json')
    bad = [x['path'] for x in frozen['inputs'] if not (ROOT / x['path']).is_file() or
           (ROOT / x['path']).stat().st_size != x['bytes'] or sha(ROOT / x['path']) != x['sha256']]
    ck('87 frozen inputs currently preserved', len(frozen['inputs']) == 87 and not bad, bad)
    original = readj(OLD / 'logs/output_manifest.json')
    bad = [x['path'] for x in original if (ROOT / x['path']).stat().st_size != x['bytes'] or sha(ROOT / x['path']) != x['sha256']]
    ck('Original 74 artifacts preserved', len(original) == 74 and not bad, bad)
    tests = rows(OLD / 'tables/synthetic_tests.csv')
    ck('Original 25 numerical records retained, not rerun', len(tests) == 25 and all(x['passed']=='TRUE' for x in tests), len(tests))
    for name, n in [('packaging_tests.json', 14), ('implementation_manifest_guard_tests.json', 2)]:
        z = readj(OLD / 'logs' / name)
        ck('Original '+name, len(z)==n and all(x['passed'] for x in z), n)
    sys.path.insert(0, str(ROOT / 'scripts/atlas'))
    import HUMAN_CD8_BIOLOGY_01_e2e_closeout_delivery_v1 as delivery
    from HUMAN_CD8_BIOLOGY_01_e2e_runtime_v1 import collect_identity
    process = collect_identity(OLD / 'packaging_tests/success_process')
    qa = readj(OLD / 'logs/figure_QA_bound.json')
    iq = readj(OLD / 'logs/interpretation_review_bound.json')
    manifest = readj(OLD / 'packaging_tests/success_manifest.json')
    def package_case(name, m, q=qa, i=iq, expected=False):
        result = delivery.evaluate(OLD, 'synthetic', process, q, i, m)
        ck(name, result['evidence_package_complete'] is expected, result)
    package_case('Existing complete synthetic package still passes', manifest, expected=True)
    package_case('Original empty-manifest counterexample rejected', [])
    package_case('Original missing-required-hash counterexample rejected', [x for x in manifest if x['path']!='tables/new_axis_cell_scores.csv'])
    package_case('Duplicate manifest item rejected', manifest+[copy.deepcopy(manifest[0])])
    alias=copy.deepcopy(manifest[0]);alias['path']='./'+alias['path'].replace('/', '\\')
    package_case('Normalized duplicate rejected', manifest+[alias])
    bad=copy.deepcopy(manifest);bad[0]['path']='../outside.csv';package_case('Outside-root path rejected', bad)
    bad=copy.deepcopy(manifest);bad[0]['bytes']+=1;package_case('Wrong bytes rejected', bad)
    bad=copy.deepcopy(manifest);bad[0]['sha256']='0'*64;package_case('Wrong hash rejected', bad)
    q=copy.deepcopy(qa);q['file_hashes']=q['file_hashes'][:1];package_case('Only one of three figure bindings rejected', manifest, q=q)
    q=copy.deepcopy(qa);q['file_hashes'][0]['sha256']='0'*64;package_case('Stale figure QA rejected', manifest,q=q)
    i=copy.deepcopy(iq);i['file_hashes']=i['file_hashes'][:1];package_case('Unbound interpretation claim table rejected',manifest,i=i)
    package_case('Empty interpretation QA rejected', manifest, i=dict(pass_check=True,file_hashes=[]))
    expected=readj(ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1/run02/local_pre.json')
    receipt=[dict(x,post_sha256=x['sha256']) for x in expected]
    def integrity_case(name, function, args, expected_pass):
        try: function(*args); passed=True; detail='PURE METADATA VALIDATION; NOT REAL EXECUTION'
        except Exception as e: passed=False;detail=type(e).__name__+': '+str(e)
        ck(name, passed is expected_pass, detail)
    integrity_case('Frozen49 metadata receipt complete contract', delivery.input_integrity, (receipt, expected), True)
    integrity_case('Empty input receipt rejected', delivery.input_integrity, ([],expected), False)
    integrity_case('Self-consistent subset cannot replace frozen49',delivery.input_integrity,(receipt[:1],expected),False)
    missing=copy.deepcopy(receipt);del missing[0]['post_sha256']
    integrity_case('Missing integrity field rejected',delivery.input_integrity,(missing,expected),False)
    rds=dict(path='/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds',sha256='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634',bytes=212601105)
    metadata=[dict(path=rds['path'],pre_sha256=rds['sha256'],post_sha256=rds['sha256'],RDS_saved=False)]
    integrity_case('Single exact RDS metadata receipt only',delivery.rds_integrity,(metadata,rds),True)
    integrity_case('Empty RDS receipt rejected',delivery.rds_integrity,([],rds),False)
    integrity_case('Duplicate RDS receipt rejected',delivery.rds_integrity,(metadata+metadata,rds),False)
    integrity_case('RDS access explicitly forbidden in package hashing',delivery.hash_file,(rds['path'],),False)
    ck('Synthetic package cannot complete real mode',not delivery.evaluate(OLD,'real',process,qa,iq,manifest)['evidence_package_complete'],'No real input or object read')
    old=rows(OLD / 'tables/cohort_direction_summary.csv')
    candidates=[]
    for p in (NEW/'tables').glob('*summary*.csv'):
        z=rows(p)
        if len(z)==len(old) and set(z[0])==set(old[0]):candidates.append((p,z))
    assert len(candidates)==1, f'Unique updated summary required: {[str(x[0]) for x in candidates]}'
    p,new=candidates[0]
    keys=('view','contrast','dataset','feature')
    six=('nominal_candidates','nominal_references','measured_candidates','measured_references','contributing_candidates','contributing_references')
    def key(r):return tuple(r[k] for k in keys)
    def equal(a,b):
        if a==b:return True
        if a in ('','NA') or b in ('','NA'):return a in ('','NA') and b in ('','NA')
        try:return float(a)==float(b)
        except ValueError:return False
    ix={key(r):r for r in new}
    ck('798 summary keys exactly preserved',len(ix)==798 and set(ix)=={key(r) for r in old},str(p.relative_to(ROOT)))
    na=0;app=0;changed_other=[];bad_na=[];bad_app=[]
    for r in old:
        z=ix[key(r)]
        if any(not equal(r[c],z[c]) for c in r if c not in six):changed_other.append(key(r))
        if r['applicable']=='FALSE':
            na+=1
            if any(z[c] not in ('','NA') for c in six):bad_na.append(key(r))
        else:
            app+=1
            if any(not equal(r[c],z[c]) for c in six):bad_app.append(key(r))
    ck('338 inapplicable rows all six counts NA',na==338 and not bad_na,bad_na)
    ck('460 applicable rows counts, including genuine zero, unchanged',app==460 and not bad_app,bad_app)
    ck('All other summary fields unchanged',not changed_other,changed_other)
    oldcore=(ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_core_v1.R').read_text(encoding='utf-8')
    newcore=(ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_closeout_core_v1.R').read_text(encoding='utf-8')
    for source in ('n_candidate','n_reference','n_candidate_measured','n_reference_measured','n_candidate_contributing','n_reference_contributing'):
        token=f'sum(x${source},na.rm=TRUE)'
        # Only within direction_summary; preserve identical expressions in other functions.
        a=oldcore.index('direction_summary <- function');b=oldcore.index('make_claims <- function')
        oldcore=oldcore[:a]+oldcore[a:b].replace(token,f'if(all(x$applicable)) {token} else NA_real_')+oldcore[b:]
    ck('Core diff restricted to six approved summary expressions',oldcore==newcore,'No threshold, membership, score or effect changes')
    OUT.mkdir()
    result=dict(scope='CONTROLLER LOCAL ENGINEERING ONLY',RDS_reads=0,server_connections=0,science_runs=0,checks=checks,passed=sum(x['passed'] for x in checks),failed=sum(not x['passed'] for x in checks),STATUS_pre_acceptance_sha256=sha(ROOT/'STATUS.md'))
    (OUT/'controller_checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False,indent=2))
    if result['failed']:sys.exit(1)

if __name__=='__main__':main()
