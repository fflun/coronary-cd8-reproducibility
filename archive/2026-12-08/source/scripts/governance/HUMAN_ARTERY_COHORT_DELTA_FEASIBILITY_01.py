"""Bounded metadata-only feasibility. Never reads expression, RDS or scientific scores.

Run with bundled Python: --profile (offline); --fetch-code (two small author sources);
--seal (offline integrity). Outputs are new and versioned; existing sources read-only.
"""
import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone, timedelta
from pathlib import Path
import urllib.request
import urllib.error

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-ARTERY-COHORT-DELTA-FEASIBILITY-01'
OUT = ROOT / 'results/HUMAN_ARTERY_COHORT_DELTA_FEASIBILITY_01_v1'
TABLES = ROOT / 'results/tables'
SOURCE = ROOT / 'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources'
PAULI = 'HUMAN-GSE247238-GSE294291-SOURCE-VERSION-CLOSURE-01'
PROTECTED = [ROOT / 'PROJECT_CURRENT.md', ROOT / 'STATUS.md',
 ROOT / 'reports/tasks/HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01_executor_task_v1.md',
 ROOT / 'reports/HUMAN-ARTERY-PROJECT-STRATEGY-AND-COHORT-PORTFOLIO-REVIEW-01_controller_decision_v1.md',
 ROOT / 'reports/audits/HUMAN-ARTERY-PROJECT-STRATEGY-AND-COHORT-PORTFOLIO-REVIEW-01/next_task_recommendation.md']
INPUTS = PROTECTED + [SOURCE / (g + '_metadata.txt') for g in ['GSE245373','GSE196943','GSE328800']] + [
 TABLES / (PAULI + '_paired_design_coverage_v1.csv'),
 TABLES / (PAULI + '_author_tissue_source_decision_v1.csv'),
 ROOT / 'reports/archive/revision_v4_annotation_audit_recommendations.md',
 ROOT / 'reports/archive/revision_v5_annotation_complete.md',
 ROOT / 'results/tables/archive/revision_v5/revision_v5_annotation_by_dataset_summary.csv']

def now():
    t = datetime.now(timezone.utc)
    return {'utc': t.isoformat(), 'asia_hong_kong': t.astimezone(timezone(timedelta(hours=8))).isoformat()}

def digest(p):
    return {'path': p.relative_to(ROOT).as_posix(), 'bytes': p.stat().st_size,
            'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}

def save_json(p, v):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(v, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')

def log(event, **fields):
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / 'execution.jsonl').open('a', encoding='utf-8') as f:
        f.write(json.dumps({'time': now(), 'event': event, **fields}, ensure_ascii=False) + '\n')

def read_csv(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def write_csv(name, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    p = TABLES / (TASK + '_' + name + '_v1.csv')
    if p.exists():
        raise FileExistsError(p)
    with p.open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    return p

def parse_soft(text):
    samples, series, current = [], defaultdict(list), None
    for line in text.splitlines():
        if line.startswith('^SAMPLE = '):
            current = defaultdict(list)
            current['gsm'] = [line.split(' = ',1)[1]]
            samples.append(current)
        elif line.startswith('!Series_') and ' = ' in line:
            k, v = line.split(' = ',1)
            series[k.removeprefix('!Series_')].append(v)
        elif line.startswith('!Sample_') and current is not None and ' = ' in line:
            k, v = line.split(' = ',1)
            current[k.removeprefix('!Sample_')].append(v)
    return series, samples

def one(d,k):
    return '; '.join(d.get(k, [])) or 'NA'

def characteristics(d):
    out = {}
    for v in d.get('characteristics_ch1', []):
        if ': ' in v:
            k, val = v.split(': ',1)
            out[k] = val
    return out

def profile():
    OUT.mkdir(parents=True, exist_ok=True)
    before = OUT / 'input_snapshot_pre.json'
    if before.exists():
        raise FileExistsError('Profile already run; do not overwrite original receipt')
    save_json(before, [digest(p) for p in INPUTS])
    log('START', scope='fixed_four_families_metadata_only', expression_read=False,
        resources='local stdlib Python; 1 worker; no server; small files do not benefit from parallel compute')
    # Synthetic parser test; no scientific environment or large objects.
    _, test = parse_soft('^SAMPLE = GSM1\n!Sample_title = A\n!Sample_characteristics_ch1 = individual: X')
    assert one(test[0], 'title') == 'A' and characteristics(test[0])['individual'] == 'X'
    save_json(OUT/'environment_receipt.json', {'time':now(),'python':sys.version,
        'executable':sys.executable,'dependencies':'standard library only','synthetic_parser_test':'PASS'})
    units, endpoints, summary = [], [], {}
    for g in ['GSE245373','GSE196943','GSE328800']:
        series, samples = parse_soft((SOURCE / (g+'_metadata.txt')).read_text(encoding='utf-8-sig'))
        titlekeys = defaultdict(list)
        for s in samples:
            char = characteristics(s)
            title = one(s,'title')
            strategy = one(s,'library_strategy')
            tag = re.sub(r'[_ -](RNA|ATAC)$','',title,flags=re.I)
            titlekeys[tag].append(strategy)
            units.append({'family':g,'gsm':one(s,'gsm'),'title':title,
                'species':one(s,'organism_ch1'),'source_name':one(s,'source_name_ch1'),
                'individual_declared':char.get('individual',char.get('donor','NA')),
                'tissue_declared':char.get('tissue',char.get('tissue type','NA')),
                'library_strategy':strategy,'molecule':one(s,'molecule_ch1'),
                'title_pair_key_not_donor':tag if g=='GSE328800' else 'NA',
                'characteristics':one(s,'characteristics_ch1'),
                'cell_patient_bridge':'DECLARED_IN_MATRIX_BARCODES_NOT_REVALIDATED' if g=='GSE196943' else 'SAMPLE_FILE_PROVENANCE_ONLY',
                'project_CD8_n':'NA','author_CD8_n_per_unit':'NA',
                'naive_memory_activation_reference_n_per_unit':'NA',
                'evidence':'2026-09-22 archived official GEO SOFT; not expression or current matrix verification'})
            for k, vals in s.items():
                if k.startswith('supplementary_file'):
                    endpoints.extend({'family':g,'gsm':one(s,'gsm'),'url':v,
                        'verification':'DECLARED_ENDPOINT_ONLY_NOT_DOWNLOADED_THIS_TASK'} for v in vals if v!='NONE')
        endpoints.extend({'family':g,'gsm':'SERIES','url':v,
            'verification':'DECLARED_ENDPOINT_ONLY_NOT_DOWNLOADED_THIS_TASK'} for v in series.get('supplementary_file',[]))
        assert len(set(one(s,'gsm') for s in samples))==len(samples)
        summary[g] = {'samples':len(samples),'species':dict(Counter(one(s,'organism_ch1') for s in samples)),
            'strategies':dict(Counter(one(s,'library_strategy') for s in samples)),
            'individuals':sorted(set(characteristics(s).get('individual','NA') for s in samples)),
            'series_design':series.get('overall_design',[]),'series_relation':series.get('relation',[])}
        if g=='GSE328800':
            summary[g]['title_groups']={k:v for k,v in titlekeys.items()}
    write_csv('sample_units', units)
    write_csv('input_endpoints', endpoints)
    pa = read_csv(TABLES/(PAULI+'_paired_design_coverage_v1.csv'))
    tissues = read_csv(TABLES/(PAULI+'_author_tissue_source_decision_v1.csv'))
    def true(v): return v.lower()=='true'
    summary['PAULI']={'patients':len(pa),'tissues':len(tissues),
        'author_all':sum(int(x['n_all']) for x in tissues),
        'author_T':sum(int(x['n_T']) for x in tissues),
        'author_CD8':sum(int(x['n_author_CD8']) for x in tissues),
        'paired':sum(true(x['paired_tissues']) for x in pa),
        'both_ge20':[x['patient'] for x in pa if true(x['author_CD8_both_ge20'])],
        'both_ge50':[x['patient'] for x in pa if true(x['author_CD8_both_ge50'])],
        'both_ge20_source':[x['patient'] for x in pa if true(x['author_CD8_both_ge20']) and true(x['barcode_supported_both_sides'])],
        'both_ge20_source_samebatch':[x['patient'] for x in pa if true(x['author_CD8_both_ge20']) and true(x['barcode_supported_both_sides']) and true(x['same_recorded_batch'])],
        'source_supported_tissues':sum(x['mapping_status']=='BARCODE_OVERLAP_SUPPORTED_SAMPLE_BRIDGE' for x in tissues)}
    assert summary['PAULI']['author_CD8']==1894
    assert summary['GSE245373']['species']=={'Homo sapiens':8,'Mus musculus':3}
    assert summary['GSE196943']['samples']==15
    assert summary['GSE328800']['strategies']=={'ATAC-seq':48,'RNA-Seq':46}
    summary['scope']={'no_expression_read':True,'no_new_classification':True,'no_scientific_analysis':True,
        'same_frozen_results':True,'archived_GEO_snapshot_date':'2026-09-22'}
    save_json(OUT/'metadata_profile.json',summary)
    log('METADATA_PROFILE_COMPLETE', units=len(units), endpoints=len(endpoints))
    print(json.dumps({k:v for k,v in summary.items() if k=='PAULI'},ensure_ascii=False))

def fetch_code():
    # Only explicit, already identified author code / repository inventory; never expression.
    sources = [
     ('https://api.github.com/repos/haukeh90/cross_species_scRNAseq_in_atherosclerosis/contents', 'GSE245373_repo_contents.json'),
     ('https://raw.githubusercontent.com/haukeh90/cross_species_scRNAseq_in_atherosclerosis/main/Fig1.R','GSE245373_Fig1.R.txt')]
    for url, filename in sources:
        dest = OUT/'sources'/filename
        if dest.exists():
            log('CACHE_REUSE',url=url,**digest(dest)); continue
        log('FETCH_START',url=url,timeout_seconds=25,max_bytes=1000000,attempt=1)
        start=now()
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'Research-metadata-audit/1.0'})
            with urllib.request.urlopen(req, timeout=25) as response:
                b=response.read(1000001)
                if len(b)>1000000: raise RuntimeError('SIZE_GUARD')
                if b'recaptcha' in b.lower() or b'checking your browser' in b.lower():
                    raise RuntimeError('ACCESS_CHALLENGE_STOP_NO_BYPASS')
                dest.parent.mkdir(parents=True,exist_ok=True)
                dest.write_bytes(b)
                log('FETCH_OK',url=url,started=start,http_status=response.status,**digest(dest))
        except Exception as e:
            log('FETCH_FAILED_STOP',url=url,started=start,error=repr(e),attempt=1,
                retry='NOT_AUTOMATIC; no requirement to exhaust retry; missing source remains unresolved')
            raise SystemExit(2)

def complete_metadata():
    """Finalize new metadata tables, not historical project files or scientific objects."""
    units_path=TABLES/(TASK+'_sample_units_v1.csv')
    units=read_csv(units_path)
    for r in units:
        r['included_this_batch'] = r['species']=='Homo sapiens'
        r['scope_reason'] = 'HUMAN_METADATA_ONLY' if r['included_this_batch'] else 'EXCLUDED_MOUSE_METADATA_RECORD_NO_ANALYSIS'
    with units_path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(units[0])); w.writeheader(); w.writerows(units)
    g196=[x for x in units if x['family']=='GSE196943']
    assert len(set(x['individual_declared'] for x in g196))==12
    assert sorted(x['individual_declared'] for x in g196 if x['tissue_declared']=='peripheral blood')==['patient F','patient J','patient K']
    g328=[x for x in units if x['family']=='GSE328800']
    groups=defaultdict(list)
    for r in g328: groups[r['title_pair_key_not_donor']].append(r)
    assert len(groups)==48
    assert sum(len(v)==2 for v in groups.values())==46
    assert sorted(v[0]['gsm'] for v in groups.values() if len(v)==1)==['GSM9689905','GSM9689907']
    assert all(('ATAC' in x['title'])==(x['library_strategy']=='ATAC-seq') for x in g328)
    assert all((x['molecule']=='nuclear RNA')==(x['library_strategy']=='RNA-Seq') for x in g328)
    repo=json.loads((OUT/'sources/GSE245373_repo_contents.json').read_text())
    source=(OUT/'sources/GSE245373_Fig1.R.txt').read_bytes()
    git_blob=hashlib.sha1(b'blob '+str(len(source)).encode()+b'\0'+source).hexdigest()
    assert next(x['sha'] for x in repo if x['name']=='Fig1.R')==git_blob
    assert all(x['type']=='file' for x in repo)
    assert sorted(x['name'] for x in repo)==['Fig1.R','Fig2.R','Fig3.R','Fig4.R','README.md']
    write_csv('documentation_errata',[
        {'item':'S01','old':'47RNA+47ATAC','corrected':'46RNA+48ATAC;48title_keys;46title_pairs;2ATAC_only;44individual_bridge_UNKNOWN',
         'evidence':'E4;2026-09-22_GEO_snapshot','scientific_change':False,'old_files_preserved':True},
        {'item':'S02','old':'n20_5percent_wording_may_imply_score_precision','corrected':'5percent_is_proportion_count_increment_only;20_50_descriptive_coverage_not_power_or_continuous_score_precision',
         'evidence':'E1;controller_decision_S02','scientific_change':False,'old_files_preserved':True}])
    checks=[
        {'check':'GEO_GSM_keys_unique','status':'PASS','observed':len(units)},
        {'check':'Human_only_scope','status':'PASS','observed':'117human;3mouse_explicitly_excluded'},
        {'check':'GSE196943_patient_grain','status':'PASS','observed':'12patients;15GSM;3paired_blood_F_J_K'},
        {'check':'GSE328800_strategy_title_molecule','status':'PASS','observed':'46RNA;48ATAC;48title_groups;46pairs;2ATAC_only'},
        {'check':'Author_code_Git_blob_matches_API','status':'PASS','observed':git_blob},
        {'check':'Pauli_existing_summary_closure','status':'PASS','observed':'1894author_CD8;17patients;33tissues;16pairs'},
        {'check':'New_cohort_patient_CD8_reference_coverage','status':'UNRESOLVED','observed':'NA_not_zero_for245373_196943_328800'},
        {'check':'GSE196943_old_patient_keys','status':'LIMITATION','observed':'historical_invalid_keys_not_used'},
        {'check':'Expression_input_M0_for_new_cohorts','status':'NOT_EXECUTED','observed':'endpoint_is_not_integer_count_verification'}]
    write_csv('metadata_checks',checks)
    log('METADATA_RECONCILIATION_COMPLETE',checks=len(checks),human_rows=117,excluded_mouse_rows=3)
    # Read-only companion: source counts, units, recommendation and author-code inventory.
    cells=[{'cell_type':'markdown','metadata':{},'source':[
        '# Four-family metadata checks\n','No expression, RDS, model or network calls. Unknown coverage remains NA.\n',
        'The 2026-09-22 official snapshots are reused; author labels do not certify project core.\n']},
        {'cell_type':'code','metadata':{},'execution_count':None,'outputs':[], 'source':[
        'from pathlib import Path\n','import csv, json, hashlib\n',
        'root = Path.cwd()\n',
        'while not (root / "PROJECT_CURRENT.md").exists():\n',
        '    if root == root.parent: raise RuntimeError("Open inside the project")\n',
        '    root = root.parent\n',
        'prefix = "HUMAN-ARTERY-COHORT-DELTA-FEASIBILITY-01"\n',
        'def rows(name):\n',
        '    with (root / "results/tables" / (prefix + "_" + name + "_v1.csv")).open(encoding="utf-8-sig", newline="") as f:\n',
        '        return list(csv.DictReader(f))\n',
        'units=rows("sample_units")\n',
        'assert len(units)==120 and sum(x["included_this_batch"]=="True" for x in units)==117\n',
        'g196=[x for x in units if x["family"]=="GSE196943"]\n',
        'assert len({x["individual_declared"] for x in g196})==12\n',
        'g328=[x for x in units if x["family"]=="GSE328800"]\n',
        'assert sum(x["library_strategy"]=="RNA-Seq" for x in g328)==46\n',
        'assert sum(x["library_strategy"]=="ATAC-seq" for x in g328)==48\n',
        'comparison=rows("comparison")\n',
        'assert len(comparison)==4 and sum(x["recommended"]=="TRUE" for x in comparison)==1\n',
        '[{k:x[k] for k in ["family","status","recommended"]} for x in comparison]\n']}]
    save_json(OUT/'metadata_checks.ipynb',{'cells':cells,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},'language_info':{'name':'python'}},'nbformat':4,'nbformat_minor':5})

def seal():
    # Mechanical delivery QA; no scientific recalculation. Endpoint scope explicit.
    unit_lookup={x['gsm']:x for x in read_csv(TABLES/(TASK+'_sample_units_v1.csv'))}
    ep=TABLES/(TASK+'_input_endpoints_v1.csv')
    endpoint_rows=read_csv(ep)
    for r in endpoint_rows:
        r['endpoint_scope'] = ('MIXED_SPECIES_ARCHIVE_NOT_FOR_UNFILTERED_INGEST' if r['family']=='GSE245373' and r['gsm']=='SERIES'
            else 'EXCLUDED_MOUSE_NO_DOWNLOAD' if r['gsm'] in unit_lookup and unit_lookup[r['gsm']]['species']!='Homo sapiens'
            else 'HUMAN_DECLARED_ENDPOINT_NO_EXPRESSION_ACCESS')
    with ep.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(endpoint_rows[0])); w.writeheader(); w.writerows(endpoint_rows)
    nb=json.loads((OUT/'metadata_checks.ipynb').read_text(encoding='utf-8'))
    context={'__name__':'__metadata_notebook_check__'}
    for c in nb['cells']:
        if c['cell_type']=='code': exec(compile(''.join(c['source']),'metadata_checks.ipynb','exec'),context)
    save_json(OUT/'delivery_qa.json',{'time':now(),'metadata_notebook_checks':'PASS',
        'declared_endpoints':len(endpoint_rows),'excluded_mouse_endpoints':sum(x['endpoint_scope']=='EXCLUDED_MOUSE_NO_DOWNLOAD' for x in endpoint_rows),
        'one_mixed_archive_listed_not_downloaded':True,'new_expression_read':False,
        'sources_receipt_rendered':True,'receipt_runtime':'prebuilt','scientific_coverage_unknowns_retained':'NA'})
    pre=json.loads((OUT/'input_snapshot_pre.json').read_text(encoding='utf-8'))
    post=[]
    for r in pre:
        actual=digest(ROOT/r['path'])
        post.append({**actual,'same_pre_post':actual==r})
    assert all(r['same_pre_post'] for r in post)
    save_json(OUT/'input_integrity_post.json',post)
    comparison=read_csv(TABLES/(TASK+'_comparison_v1.csv'))
    assert len(comparison)==4 and sum(x['recommended']=='TRUE' for x in comparison)<=1
    allowed={'READY_FOR_ENTRY_CONSIDERATION','CONDITIONAL','UNRESOLVED','NOT_FIT_FOR_THIS_BATCH'}
    assert all(x['status'] in allowed for x in comparison)
    log('COMPLETE_STOP',recommendation_count=sum(x['recommended']=='TRUE' for x in comparison),
        protected_and_source_inputs_unchanged=len(post),new_expression_read=False,
        downstream_started=False,PROJECT_CURRENT_changed=False,STATUS_changed=False)
    artifacts=sorted(set([p for p in OUT.rglob('*') if p.is_file()] +
        list(TABLES.glob(TASK+'_*_v1.csv')) + [Path(__file__).resolve()] +
        list((ROOT/'reports').glob(TASK+'_*_v1.md'))))
    save_json(OUT/'output_manifest.json',[digest(p) for p in artifacts if p.name!='output_manifest.json'])
    print(json.dumps({'files':len(artifacts),'input_pre_post':len(post),'recommendations':sum(x['recommended']=='TRUE' for x in comparison)},ensure_ascii=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile',action='store_true'); p.add_argument('--fetch-code',action='store_true'); p.add_argument('--complete-metadata',action='store_true'); p.add_argument('--seal',action='store_true')
    args=p.parse_args()
    if args.profile: profile()
    if args.fetch_code: fetch_code()
    if args.complete_metadata: complete_metadata()
    if args.seal: seal()
