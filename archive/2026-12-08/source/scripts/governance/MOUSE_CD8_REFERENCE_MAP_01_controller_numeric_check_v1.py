"""Read-only arithmetic audit of exported capture, not a new mapping run."""
import csv, hashlib, json, math
from pathlib import Path
from collections import Counter, defaultdict

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01'
REMOTE = RUN / 'remote'
OUT = ROOT / 'results/MOUSE_CD8_REFERENCE_MAP_01_v1/controller_review_v1'
checks = []
errors = []
def check(name, ok, detail=None):
    checks.append(dict(check=name, status='PASS' if ok else 'FAIL', detail=detail))
def rows(name):
    with (REMOTE / name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))
def keyed(rs, key):
    d = {r[key]: r for r in rs}
    check('unique_' + key + '_' + str(len(rs)), len(d) == len(rs))
    return d
def close(a,b):
    a,b=float(a),float(b)
    errors.append(abs(a-b))
    return math.isfinite(a) and math.isfinite(b) and abs(a-b)<=1e-12

core = rows('tables/per_cell_core.csv')
keys = [r['cell_key'] for r in core]
check('1757_unique_source_order',len(core)==1757 and len(set(keys))==1757 and keys==[r['cell_key'] for r in rows('input/original_partition_embedding.csv')])
refs = rows('mapping/reference_index_labels.csv')
check('reference_16803_unique',len(refs)==16803 and len({r['reference_key'] for r in refs})==16803)
levels = json.loads((REMOTE/'mapping/support_semantics.json').read_text())['levels']
check('reference_factor_order',levels==['CD8_Tex','CD8_Tpex','CD8_EffectorMemory','CD8_EarlyActiv','CD8_NaiveLike','CD4_NaiveLike','Tfh','Th1','Treg'])
ref_by_index = {int(r['reference_index']):r for r in refs}
dn=rows('mapping/direct_reference_neighbors_long.csv')
qn=rows('mapping/query_neighbors_long.csv')
check('both_neighbor_row_counts',len(dn)==len(qn)==8785)
direct=defaultdict(list); neighbors=defaultdict(list)
for r in dn: direct[r['cell_key']].append(r)
for r in qn: neighbors[r['cell_key']].append(r)
check('neighbor_key_closure',set(direct)==set(neighbors)==set(keys))
check('neighbor_ranks',all(sorted(int(r['rank']) for r in ds)==[1,2,3,4,5] for ds in list(direct.values())+list(neighbors.values())))
check('reference_index_key_label_agreement',all(ref_by_index[int(r['reference_index'])]['reference_key']==r['reference_key'] and ref_by_index[int(r['reference_index'])]['reference_label']==r['reference_label'] for r in dn))
check('query_index_key_self_agreement',all(keys[int(r['neighbor_query_index'])-1]==r['neighbor_query_key'] and (r['self_match']=='TRUE')==(r['cell_key']==r['neighbor_query_key']) for r in qn))
check('neighbor_finite_nonnegative_distance',all(math.isfinite(float(r['distance'])) and float(r['distance'])>=0 for r in dn+qn))
ext={key:{lab:sum(r['reference_label']==lab for r in ds)/5 for lab in levels} for key,ds in direct.items()}
weights=[.9**r for r in range(5)]; total_weight=sum(weights)
check('rank_weights',all(close(r['rank_weight'],weights[int(r['rank'])-1]) and close(r['normalized_weight'],weights[int(r['rank'])-1]/total_weight) for r in qn))
comb={key:{lab:sum(ext[r['neighbor_query_key']][lab]*weights[int(r['rank'])-1] for r in ds)/total_weight for lab in levels} for key,ds in neighbors.items()}
for name,calc in [('external',ext),('combined',comb)]:
    rr=rows('mapping/'+name+'_label_support_long.csv')
    check(name+'_support_complete_unique',len(rr)==15813 and len({(r['cell_key'],r['reference_label']) for r in rr})==15813 and set((r['cell_key'],r['reference_label']) for r in rr)==set((k,l) for k in keys for l in levels))
    check(name+'_support_reconstruction',all(close(r['support'],calc[r['cell_key']][r['reference_label']]) for r in rr))
    check(name+'_column_sum_one',all(close(sum(v.values()),1) for v in calc.values()))
contrib=rows('mapping/propagation_contributions_long.csv')
check('contributions_79065_unique',len(contrib)==79065 and len({(r['cell_key'],r['query_neighbor_rank'],r['reference_label']) for r in contrib})==79065)
neighbor_lookup={(r['cell_key'],r['rank']):r['neighbor_query_key'] for r in qn}
check('contribution_rows',all(r['neighbor_query_key']==neighbor_lookup[(r['cell_key'],r['query_neighbor_rank'])] and close(r['external_support'],ext[r['neighbor_query_key']][r['reference_label']]) and close(r['contribution'],ext[r['neighbor_query_key']][r['reference_label']]*weights[int(r['query_neighbor_rank'])-1]/total_weight) for r in contrib))
for col in ['refmap01_author_label','refmap01_raw_top1','refmap01_top2','refmap01_tie']:
    ok=True
    for r in core:
        v=comb[r['cell_key']]; order=sorted(levels,key=lambda l:(-v[l],levels.index(l))); top,second=order[:2]
        val={'refmap01_author_label':top if v[top]>=.2 else 'NA','refmap01_raw_top1':top,'refmap01_top2':second,'refmap01_tie':str(sum(x==v[top] for x in v.values())>1).upper()}[col]
        ok &= r[col]==val
    check(col+'_reconstructed',ok)
check('confidence_and_margin_reconstructed',all(close(r['refmap01_raw_support'],max(comb[r['cell_key']].values())) and close(r['refmap01_margin'],comb[r['cell_key']][r['refmap01_raw_top1']]-comb[r['cell_key']][r['refmap01_top2']]) and (r['refmap01_author_confidence']=='NA' if max(comb[r['cell_key']].values())<.2 else close(r['refmap01_author_confidence'],max(comb[r['cell_key']].values()))) for r in core))
check('ood_not_calibrated',all(r['refmap01_OOD_status']=='NOT_CALIBRATED' for r in core))
layer=keyed(rows('input/layer_membership_v1.csv'),'cell_key')
boundary=keyed(rows('input/CD8_boundary_shadow.csv'),'cell_key')
truth=lambda x:str(x).lower()=='true'
summary={'labels':dict(Counter(r['refmap01_author_label'] for r in core)), 'old_joint_labels':dict(Counter(r['refmap01_author_label'] for r in core if truth(layer[r['cell_key']]['old_joint_unchanged']))), 'review_labels':dict(Counter(r['refmap01_author_label'] for r in core if truth(boundary[r['cell_key']]['upstream_gdt_conflict']))), 'Tpex_working_cells':[{**r,'frozen_overlay':layer[r['cell_key']]} for r in core if r['refmap01_author_label']=='CD8_Tpex'], 'self_neighbor_edges':sum(r['self_match']=='TRUE' for r in qn),'tie_cells':sum(r['refmap01_tie']=='TRUE' for r in core)}
check('frozen_315_15_13', [sum(truth(r[col]) for r in layer.values()) for col in ['L2_memory_preserving_exploratory','L3_memory_checkpoint_context','old_joint_unchanged']]==[315,15,13])
check('frozen_review95',sum(truth(r['upstream_gdt_conflict']) for r in boundary.values())==95)
input_integrity=[]
for r in json.loads((RUN/'input_freeze_pre.json').read_text(encoding='utf-8-sig')):
    p=Path(r['path']); current={'path':str(p),'exists':p.exists()}
    if p.exists(): current.update(bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
    current['same']=current.get('bytes')==r['bytes'] and current.get('sha256')==r['sha256']; input_integrity.append(current)
check('recorded_local_inputs_unchanged',all(r['same'] for r in input_integrity))
manifest=json.loads((RUN/'remote_compute_manifest.json').read_text())
reconciled=[]
for r in manifest:
    p=REMOTE/r['path']
    if r['path'].endswith('.rds'): continue
    reconciled.append(p.exists() and p.stat().st_size==r['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256'])
check('non_RDS_remote_compute_artifacts',all(reconciled),len(reconciled))
result={'status':'PASS_EXPORTED_NUMERICS_ONLY' if all(c['status']=='PASS' for c in checks) else 'REVIEW_REQUIRED','scope':'Existing exported capture arithmetic only; no RDS or SSH; M4 final delivery and visual QA separately reviewed','max_abs_reconstruction_error':max(errors),'checks':checks,'summary':summary,'input_integrity':input_integrity}
OUT.mkdir(parents=True,exist_ok=True)
dest=OUT/'numeric_check_v1.json'
if dest.exists(): raise FileExistsError(dest)
dest.write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'status':result['status'],'n_checks':len(checks),'failures':[c for c in checks if c['status']=='FAIL'],'max_abs_error':max(errors),'summary':summary,'receipt':str(dest)},ensure_ascii=False,indent=2))
