"""Read-only review of delivered sidecars; no source matrix or RDS access."""
import csv, gzip, hashlib, json, math, statistics
from pathlib import Path
from collections import defaultdict, Counter
root=Path.cwd()
p=root/'results/MA_L1_v1/run02'
def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(path):return hashlib.file_digest(path.open('rb'),'sha256').hexdigest()
checks={}
mf=rows(p/'MA_L1_v1_delivery_manifest.csv')
checks['manifest_26_all_local_hash_bytes']=len(mf)==26 and all(Path(r['local_path']).stat().st_size==int(r['bytes']) and sha(Path(r['local_path']))==r['sha256'] for r in mf)
post=rows(p/'MA_L1_v1_input_pre_post.csv')
checks['recorded_23_input_pre_post']=len(post)==23 and all(r['pre_sha256']==r['post_sha256'] for r in post)
cross=rows(p/'MA_L1_v1_barcode_crosswalk.csv'); by={r['cell_key']:r for r in cross}
parent={r['cell_key']:r for r in rows(root/'results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv')}
checks['7861_unique_crosswalk']=len(cross)==len(by)==7861
fields=['source_barcode','dataset','accession','biological_unit','working_lineage','T_status','CD8_status']
checks['crosswalk_matches_parent']=all(k in parent and all(r[f]==parent[k][f] for f in fields) for k,r in by.items())
checks['T2079_CD8607_nested']=sum(r['T_status']=='KEEP' for r in cross)==2079 and sum(r['CD8_status']=='KEEP' for r in cross)==607 and all(r['T_status']=='KEEP' for r in cross if r['CD8_status']=='KEEP')
white={(r['library'],r['feature_id']) for r in rows(root/'results/tables/MA-L1_authorized_lineage_features_v1.csv')}
with gzip.open(p/'MA_L1_v1_authorized_raw_lineage_counts.csv.gz','rt') as f:raw=list(csv.DictReader(f))
keys={(r['cell_key'],r['feature_id']) for r in raw}
vals=defaultdict(list); medvals=defaultdict(list); missing=[]
for r in raw:
    k=r['cell_key']; pair=(r['library'],r['feature_id'])
    assert k in by and by[k]['library']==r['library']
    if r['measurement_status']=='NOT_MEASURED':
        missing.append(r); assert pair==('F7','TCRgd') and r['raw_count']=='NA'
    else:
        assert pair in white
        v=float(r['raw_count']);assert math.isfinite(v) and v>=0 and v.is_integer()
        assert r['measurement_status']==('MEASURED_ZERO_TECHNICAL' if v==0 else 'MEASURED_RAW_COUNT')
        vals[pair].append(v)
        if by[k]['working_lineage']=='Conventional_CD8':medvals[pair].append(v)
checks['raw_slots_62888_unique']=len(raw)==len(keys)==62888
checks['measured60470_missing2418']=sum(map(len,vals.values()))==60470 and len(missing)==2418 and set(vals)==white
def quantile(v,q):
    a=sorted(v);x=(len(a)-1)*q;i=int(x);return a[i]+(a[min(i+1,len(a)-1)]-a[i])*(x-i)
summary=rows(p/'MA_L1_v1_signal_summary.csv'); discrepancies=[]
for r in summary:
    v=vals[(r['library'],r['feature'])];positive=[x for x in v if x>0]
    expected={'n_measured':len(v),'zero_n':v.count(0),'zero_fraction':v.count(0)/len(v),'positive_n':len(positive),'dynamic_range':max(v)-min(v)}
    for pre,a in [('all',v),('positive',positive)]:
        for q in [0,.25,.5,.75,.9,.95,.99,1]:expected[pre+'_q'+str(q)]=quantile(a,q)
    for k,e in expected.items():
        if not math.isclose(float(r[k]),e,rel_tol=1e-10,abs_tol=1e-10):discrepancies.append([r['library'],r['feature'],k])
checks['23_summary_pairs_exact']=len(summary)==23 and not discrepancies
checks['all_23_dynamic_range_nonzero']=all(max(v)>min(v) for v in vals.values())
checks['QC_no_false']=all(r['passed']=='True' for r in rows(p/'MA_L1_v1_qc_checks.csv'))
out={'checks':checks,'summary_discrepancies':discrepancies,'CD8_medians':{lib:{f:statistics.median(medvals[(lib,f)]) for f in ['CD3','CD8a']} for lib in ['G3','G4','F7']},'limitations':'Source matrices/RDS not reopened; pre/post rows are executor snapshots; sidecar verification only.'}
print(json.dumps(out,indent=2));assert all(checks.values())
