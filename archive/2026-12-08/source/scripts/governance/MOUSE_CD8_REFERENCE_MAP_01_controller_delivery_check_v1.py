"""Controller: fixed delivery hashes, joins and descriptive denominators only."""
from pathlib import Path
import csv, json, hashlib, math, statistics
from collections import Counter, defaultdict
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01'
D=RUN/'delivery'; R=RUN/'remote'; checks=[]
def h(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def ck(name,ok,detail=None): checks.append(dict(check=name,status='PASS' if ok else 'FAIL',detail=detail))
def eq(a,b):
    if a.lower()==b.lower(): return True
    try: return math.isclose(float(a),float(b),rel_tol=0,abs_tol=1e-12)
    except ValueError: return False
mp=RUN/'output_manifest.json'; m=json.loads(mp.read_text(encoding='utf-8-sig'))
ck('bound_final_manifest',h(mp)=='3ca0d830dce48d1c2aa21893909ff5e3b56040b05ead22ec3cfaa211ec107c0b')
listed=m['files']+m['scripts']
ck('134_unique_manifest_records',len(listed)==134 and len({r['path'] for r in listed})==134)
ck('134_size_hash',all((ROOT/r['path']).is_file() and (ROOT/r['path']).stat().st_size==r['bytes'] and h(ROOT/r['path'])==r['sha256'] for r in listed))
cov=json.loads((D/'required_artifact_checks.json').read_text())
ck('required_in_final_manifest',all(r in m['files'] for r in cov['files']))
files={r['path'] for r in m['files']}
ck('delivery_inventory_coverage',all(p.relative_to(ROOT).as_posix() in files or p.name in ['output_manifest.csv','output_manifest.sha256'] for p in D.rglob('*') if p.is_file()))
core=read(R/'tables/per_cell_core.csv'); out=read(D/'tables/per_cell_reference_map.csv')
keys=[r['cell_key'] for r in core]; om={r['cell_key']:r for r in out}
ck('key_source_order',len(out)==len(om)==1757 and [r['cell_key'] for r in out]==keys)
ck('unchanged_core',all(eq(r[c],om[r['cell_key']][c]) for r in core for c in r))
for name,prefix in [('original_partition_embedding.csv','original'),('layer_membership_v1.csv','layer'),('CD8_boundary_shadow.csv','gdt'),('cell_program_scores.csv','program'),('thresholds_and_working_flags.csv','flags')]:
    src=read(R/'input'/name)
    ck('full_keyed_'+prefix,all(eq(r[c],om[r['cell_key']][prefix+'_'+c]) for r in src for c in r if c!='cell_key'))
units=read(R/'input/MA_U1_v1_biological_membership.csv'); um={(r['cohort_id'],r['registered_unit_id']):r for r in units}
ck('unit_metadata_preserved',all(eq(r['unitmeta_'+c],v) for r in out for c,v in um[(r['original_cohort'],r['original_registered_unit'])].items()))
group_fn={'original_cluster':lambda r:r['original_cluster'],'cohort':lambda r:r['original_cohort'],'unit':lambda r:r['original_cohort']+'::'+r['original_registered_unit'],'gamma_delta_review':lambda r:r['layer_lineage_review'],'old13joint':lambda r:r['refmap01_in_original13joint']}
for name,fun in group_fn.items():
    groups=defaultdict(list)
    for r in out: groups[fun(r)].append(r)
    table=read(D/f'tables/reference_label_counts_by_{name}.csv')
    ok=len(table)==len(groups)*10 and len({(r['group'],r['author_label']) for r in table})==len(table)
    for r in table:
        g=groups[r['group']]; n=sum(x['refmap01_author_label']==r['author_label'] for x in g); assigned=sum(x['refmap01_author_label']!='NA' for x in g)
        ok &= int(r['n'])==n and int(r['total_cells'])==len(g) and int(r['assigned_cells'])==assigned and eq(r['fraction_total'],str(n/len(g)))
        ok &= r['fraction_assigned']=='NA' if r['author_label']=='NA' or not assigned else eq(r['fraction_assigned'],str(n/assigned))
    ck('full_denominators_'+name,ok)
hs=read(R/'input/targeted_70_9_13_shadow.csv'); ht=read(D/'tables/historical_70_9_13_mapping.csv'); htmap={(r['set_name'],r['cell_key']):r for r in ht}
ck('historical92_unique',len(ht)==len(htmap)==len(hs)==92)
ck('historical_original_fields',all(eq(r[c],htmap[(r['set_name'],r['cell_key'])][c]) for r in hs for c in r))
ck('outside9_not_added',all(r['refmap01_scope']=='OUTSIDE_FROZEN_QUERY / NOT_MAPPED' and r['refmap01_author_label']=='NOT_MAPPED' and r['refmap01_author_confidence']=='NA' for r in ht if r['set_name']=='original9') and sum(r['refmap01_in_original9'].lower()=='true' for r in out)==0)
programs=read(D/'tables/existing_program_descriptive_concordance.csv'); p_ok=True
for r in programs:
    subset=[x for x in out if x['refmap01_author_label']==r['author_label'] and (r['cohort']=='ALL_DESCRIPTIVE' or x['original_cohort']==r['cohort'])]
    values=[]
    for x in subset:
        try: v=float(x[r['existing_program']])
        except ValueError: continue
        if math.isfinite(v): values.append(v)
    p_ok &= int(r['n_cells'])==len(subset) and int(r['n_evaluable'])==len(values)
    p_ok &= (eq(r['median'],str(statistics.median(values))) and eq(r['mean'],str(statistics.mean(values)))) if values else (r['median']==r['mean']=='NA' and r['status']=='NOT_EVALUABLE')
ck('all_existing_program_summaries',p_ok,len(programs))
for f in (D/'mapping').glob('*'):
    ck('unchanged_raw_export_'+f.name,h(f)==h(R/'mapping'/f.name))
ck('all7_figures_bound',len(list((D/'figures').glob('*.png')))==7 and all(p.relative_to(ROOT).as_posix() in files for p in (D/'figures').glob('*.png')))
branch=read(D/'tables/projection_receipt.csv')[0]
log=(R/'logs/run.log').read_text()+(R/'logs/stderr.log').read_text()
ck('STACAS_branch_and_no_orthology',branch['mode']=='STACAS_alignment' and 'Aligning query to reference map for batch-correction' in log and 'Trying direct projection' not in log and 'Transforming expression matrix into space of orthologs' not in log)
ck('742_800_feature_ratio',int(branch['feature_covered'])==742 and int(branch['reference_integrated_VF'])==800 and eq(branch['ratio'],str(742/800)))
ck('science_1_each_exit0',json.loads((R/'logs/process_exit.json').read_text())['exit_code']==0 and all(json.loads((R/'logs/compute_result.json').read_text())[key]==1 for key in ['source_query_reads','projection_calls','classification_calls']))
receipt={'status':'PASS_WITH_SCOPE_LIMITATIONS' if all(c['status']=='PASS' for c in checks) else 'REVIEW_REQUIRED','checks':checks,'manifest_sha256':h(mp),'scientific_scope':'Reference-dependent working classification only; no new identity freeze','visual_QA':'Controller actually viewed all 7 indexed PNGs; readable; minor black-on-dark heatmap contrast noted, non-blocking. No color-vision simulation.','RDS_verification_scope':'Remote hash/read/exit receipts and audited code; Controller no new SSH/RDS read','cluster_sizes':dict(Counter(r['original_cluster'] for r in out)),'cohort_sizes':dict(Counter(r['original_cohort'] for r in out))}
dest=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/controller_review_v1/delivery_check_v1.json'
if dest.exists():raise FileExistsError(dest)
dest.write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'status':receipt['status'],'checks':len(checks),'failures':[c for c in checks if c['status']=='FAIL'],'cluster_sizes':receipt['cluster_sizes'],'cohort_sizes':receipt['cohort_sizes']},ensure_ascii=False))
