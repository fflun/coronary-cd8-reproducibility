"""Read-only sidecar/source-metadata acceptance checks; no expression analysis."""
import csv,gzip,hashlib,json
from pathlib import Path
from collections import Counter,defaultdict
R=Path.cwd();P=R/'results/MA_U1_v1/run01';K='MA_U1_v1_'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
c={};m=rows(P/(K+'output_manifest.csv'))
c['43_artifact_hash_bytes']=len(m)==43 and all(Path(r['absolute_path']).stat().st_size==int(r['bytes']) and sha(Path(r['absolute_path']))==r['sha256'] for r in m)
pre=rows(P/(K+'input_pre_post.csv'))
c['25_records_23_unique_unchanged']=len(pre)==25 and len({r['path'] for r in pre})==23 and all(r['pre_sha256']==r['post_sha256'] for r in pre)
c['current_nonledger_inputs_unchanged']=all(r['post_sha256']==sha(Path(r['path'])) for r in pre if Path(r['path']).name!='STATUS.md')
units=rows(P/(K+'comparability_units.csv'));u={r['unit_id']:r for r in units}
reg=rows(R/'results/A1_TR1_IR2_v2_run03/tables/unit_registry_freeze.csv')
c['29_exact_keys']=len(units)==len(u)==29 and set(u)=={r['biological_unit'] for r in reg}
ct=defaultdict(lambda:[0,0,0])
for r in rows(R/'results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv'):
    a=ct[r['biological_unit']];a[0]+=1;a[1]+=r['T_status']=='KEEP';a[2]+=r['CD8_status']=='KEEP'
den=rows(P/(K+'unit_denominators.csv'))
c['denominator29_exact_parent']=len(den)==29 and all([int(r[f]) for f in ['n_QC','n_T_KEEP','n_CD8_KEEP']]==ct[r['unit_id']] for r in den)
c['15593_5059_1757']=list(map(sum,zip(*ct.values())))==[15593,5059,1757]
prov=rows(P/(K+'field_provenance.csv'));up=[r for r in prov if r['entity_type']=='unit'];keys={(r['entity_id'],r['field']) for r in up}
c['1943_unit_field_provenance']=len(up)==len(keys)==1943 and keys=={(r['unit_id'],f) for r in units for f in r} and all(r['value']==u[r['entity_id']][r['field']] for r in up)
src=rows(P/(K+'source_manifest.csv'))
c['source_manifest_hash_bytes']=all(Path(r['path']).stat().st_size==int(r['bytes']) and sha(Path(r['path']))==r['sha256'] for r in src)
mapping=rows(P/(K+'source_mapping.csv'))
c['42_mappings_29_registered']=len(mapping)==42 and {r['registered_unit_id'] for r in mapping}==set(u)
cont=rows(P/(K+'comparability_contrasts.csv'));dist=Counter(r['disposition'] for r in cont)
c['10_contrast_4_2_4_0']=len(cont)==10 and dist==Counter({'DESCRIPTIVE_ONLY':4,'UNKNOWN_PENDING_SOURCE':2,'NON_ESTIMABLE':4})
roles=rows(P/(K+'allowed_roles.csv'))
c['no_inference_authorized']=all(r['formal_condition_analysis']=='NOT_AUTHORIZED' and r['independent_state_replication']=='NOT_CERTIFIED' for r in roles)
c['Wang_tissue_counts']=sum(int(r['n_CD8_KEEP']) for r in units if r['cohort_id']=='Wang2023' and r['plaque_ATLO_other']=='ATLO')==430 and sum(int(r['n_CD8_KEEP']) for r in units if r['cohort_id']=='Wang2023' and r['plaque_ATLO_other']=='PLAQUE')==136
c['pool_2_not_independent_mouse']=all(r['pool_size']=='2' and r['pool_independence']=='UNKNOWN' for r in units if r['cohort_id'] in ['Lavillegrand2024','Slenders2022'])
for name,fragments in [('GSE251907',['duplicate lanes','Hashtag 11 to 13: 3 pools of 2 aortas','GSM7989838','GSM7989841']),('GSE182950',['n=5 pools','~50% of the total cells represent leukocytes','for 13 weeks']),('GSE149069',['CD45+ viability-dye-negative','10 individual aortas were pooled for one GEM preparation'])]:
    with gzip.open(P/'source_cache'/(name+'_family.soft.gz'),'rt',encoding='utf-8') as f:s=f.read()
    c[name+'_key_source_anchors']=all(x in s for x in fragments)
out={'checks':c,'contrast_counts':dict(dist),'source_checks':'Cached official metadata; not fresh remote verification. Membership CSV counts only, no RDS or expression.','official_sample_alias_caveat':[r['official_sample_id'] for r in mapping if r['cohort_id']=='Slenders2022']}
print(json.dumps(out,indent=2));assert all(c.values())
