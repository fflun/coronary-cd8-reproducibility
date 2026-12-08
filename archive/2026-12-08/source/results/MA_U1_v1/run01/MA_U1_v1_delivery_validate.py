"""Output QA and categorical namespace evidence; no expression reads."""
import csv,hashlib,json,shutil
from collections import Counter,defaultdict
from pathlib import Path
R=Path(__file__).resolve().parents[2];O=R/'results/MA_U1_v1/run01';P='MA_U1_v1_';D=R/'results/A1_TR1_IR2_v2_run03/delivery_review'
def read(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,data):
    with open(O/(P+name),'x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
tests=[]
def check(k,b):
    tests.append(dict(check=k,passed=bool(b)))
    assert b,k
u=read(O/(P+'comparability_units.csv'));keys={x['unit_id'] for x in u};d=read(O/(P+'unit_denominators.csv'));p=read(O/(P+'field_provenance.csv'))
check('unique29unit',len(u)==len(keys)==29)
check('counts15593/5059/1757',[sum(int(x[k]) for x in d) for k in ['n_QC','n_T_KEEP','n_CD8_KEEP']]==[15593,5059,1757])
check('no unlabelled blanks in units',all(v!='' for x in u for v in x.values()))
pv={(x['entity_id'],x['field']):x for x in p if x['entity_type']=='unit'}
check('all unit fields have unique provenance',len(pv)==len(u)*len(u[0]))
check('provenance values equal artifact',all(pv[(x['unit_id'],k)]['value']==v for x in u for k,v in x.items()))
check('source files exact hashes',all(hashlib.sha256(Path(x['source_path']).read_bytes()).hexdigest()==x['source_sha256'] for x in p))
meta=read(D/'existing_source_metadata.csv');groups=defaultdict(list)
for x in meta:groups[(x['cohort_id'],x['biological_unit'],x['orig.ident'])].append(x)
namespace=[]
for (co,unit,lib),g in sorted(groups.items()):
    r=dict(cohort_id=co,registered_unit_id=unit,source_library_namespace=lib,observed_cells=len(g),evidence_status='OBSERVED_SOURCE',independence_inference='NONE')
    for k in ['batch','platform','enrichment','tissue','tissue_compartment','hto_tag','hash.ID','condition_strata']:r[k]='|'.join(sorted({x[k] for x in g if x[k]})) or 'UNKNOWN'
    r['source_path']=str(D/'existing_source_metadata.csv');r['locator']='biological_unit='+unit+'; orig.ident='+lib;namespace.append(r)
write('observed_namespace_details.csv',namespace)
check('observed namespace cells closure',sum(x['observed_cells'] for x in namespace)==15593)
check('observed namespace keys29',{x['registered_unit_id'] for x in namespace}==keys)
check('Wang ATLO430 plaque136',sum(int(x['n_CD8_KEEP']) for x in u if x['cohort_id']=='Wang2023' and x['plaque_ATLO_other']=='ATLO')==430 and sum(int(x['n_CD8_KEEP']) for x in u if x['cohort_id']=='Wang2023' and x['plaque_ATLO_other']=='PLAQUE')==136)
c=read(O/(P+'comparability_contrasts.csv'))
check('contrast dispositions allowed',all(x['disposition'] in ['DESIGN_ESTIMABLE_PENDING_POWER','DESCRIPTIVE_ONLY','NON_ESTIMABLE','UNKNOWN_PENDING_SOURCE'] for x in c))
check('no analysis authorization',all(x['proposed_method'].startswith('NONE_AUTHORIZED') for x in c))
check('frozen inputs unchanged',all(x['unchanged']=='True' for x in read(O/(P+'input_pre_post.csv'))))
write('delivery_qc.csv',tests)
print(json.dumps(dict(passed=len(tests),provenance_unit_fields=len(pv),namespace_rows=len(namespace),independent_units_not_inferred=True),indent=2))
