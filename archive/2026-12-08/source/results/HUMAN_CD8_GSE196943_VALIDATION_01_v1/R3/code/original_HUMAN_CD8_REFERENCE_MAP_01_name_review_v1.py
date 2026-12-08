"""Controller independent name/feature audit; no expression or scientific rerun."""
from pathlib import Path
import csv, json, hashlib, datetime
ROOT = Path(__file__).resolve().parents[2]
run = ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
catalog = ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/interface_revision02/staging/remote/I1/bundle/RNA_feature_catalog.csv'
original = [r['gene'] for r in rows(catalog)]
audit = rows(run/'preflight/gene_name_adaptation_lock.csv')
feature = rows(run/'preflight/full_feature_names_lock.csv')
raw = (run/'sources/hgnc_complete_set.json').read_bytes()
records = json.loads(raw)['response']['docs']
approved = [r for r in records if r.get('status') == 'Approved']
idmap = {r['hgnc_id']:r for r in approved}
checks = []
def check(name, ok, detail): checks.append({'check':name,'pass':bool(ok),'detail':detail})
check('34_unique_missing_symbols',len(audit)==34 and len({r['reference_symbol'] for r in audit})==34 and not ({r['reference_symbol'] for r in audit}&set(original)),34)
changes = {r['original_feature']:r['adapted_feature'] for r in feature if r['original_feature'] != r['adapted_feature']}
for row in audit:
    doc = idmap[row['HGNC_ID']]
    acceptable = {doc['symbol'],*doc.get('prev_symbol',[]),*doc.get('alias_symbol',[])}
    possible = set(original)&acceptable
    unique = {g for g in possible if sum(g in {d['symbol'],*d.get('prev_symbol',[]),*d.get('alias_symbol',[])} for d in approved)==1}
    should_rename = len(possible)==1 and unique==possible
    check('official_route_'+row['reference_symbol'],row['source_sha256']==hashlib.sha256(raw).hexdigest() and row['reference_symbol'] in acceptable and (row['action']=='RENAME_SAME_GENE')==should_rename and (not should_rename or changes.get(next(iter(possible)))==row['reference_symbol']),{'matches':sorted(possible),'rename':should_rename})
check('complete_feature_order_and_unique',len(feature)==13777 and [r['original_feature'] for r in feature]==original and len({r['adapted_feature'] for r in feature})==13777,len(changes))
check('no_unlisted_adaptation',changes=={r['source_symbol']:r['reference_symbol'] for r in audit if r['action']=='RENAME_SAME_GENE'},changes)
for f in ['main.R','rotations.R']:
    cached = ROOT/f'reports/sources/HUMAN-TPEX-METHOD-COMPARISON-01_v1/carmonalab_ProjecTILs__R__{f}'
    downloaded = run/f'sources/ProjecTILs_source/ProjecTILs-1159e1778820180fd0233bbfc0d7f296e35bd25f/R/{f}'
    check('author_source_'+f,cached.read_text(encoding='utf-8')==downloaded.read_text(encoding='utf-8'),'text including line endings normalized by read_text; binary hash in original source manifests')
result={'task':'HUMAN-CD8-REFERENCE-MAP-01','scope':'Controller M0 name/source review only',
        'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'checks':checks,
        'safe_name_adaptations':len(changes),'unadapted':34-len(changes),
        'expression_read':False,'mapping_rerun':False,
        'result':'PASS' if all(x['pass'] for x in checks) else 'NEEDS REVIEW'}
out=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_name_review_v1.json'
with out.open('x',encoding='utf-8') as f: json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False))
assert all(x['pass'] for x in checks)
