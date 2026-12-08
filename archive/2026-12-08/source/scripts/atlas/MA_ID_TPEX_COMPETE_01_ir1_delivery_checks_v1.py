"""Read-only bounded checks of sealed run02; never imports its executor."""
import csv,json,hashlib,math,statistics
from pathlib import Path
from collections import defaultdict
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/MA_ID_TPEX_COMPETE_01_v1/run02'
T=RUN/'tables'
checks=[]
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def ck(name,value):
    checks.append(dict(check=name,passed=bool(value)))
def num(v):return None if v in ('NA','') else float(v)
def equal(a,b):return a is None and b is None or a is not None and b is not None and math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-12)
def main():
    for r in read(T/'output_manifest.csv'):
        p=Path(r['path']);ck('hash '+r['path'],p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'])
    cells=read(T/'cell_role_partition_prelock.csv');cm={r['cell_key']:r for r in cells}
    ck('1757 unique',len(cm)==len(cells)==1757)
    membership=read(T/'comparison_membership.csv');sets=defaultdict(lambda:defaultdict(set))
    idfields=['cohort','unit','tissue','library','mode','contrast']
    for r in membership:
        c=cm[r['cell_key']];k=tuple(r[x] for x in idfields);sets[k][r['role']].add(r['cell_key'])
        ck('member scope '+r['cell_key']+r['contrast'],c['cohort']==r['cohort'] and c['registered_unit']==r['unit'] and c['tissue']==r['tissue'] and c['entry_review_hold']=='False' and (r['mode']!='LIBRARY' or c['library']==r['library']))
        if r['role']=='reference':ck('ref not L2 '+r['cell_key'],c['in_L2']=='False' and c['view_'+r['reference']]=='True')
    for k,v in sets.items():ck('disjoint '+str(k),not(v['target']&v['reference']))
    # Check one prespecified-by-file-order measured stratum for each cohort/kind/feature/metric.
    source={r['cell_key']:r for r in read(ROOT/'results/MA_S1_v1/run01/tables/cell_program_scores.csv')}
    shadow={r['cell_key']:r for r in read(ROOT/'results/MA_GDT_ALIAS_TR1_v1/run02/tables/CD8_boundary_shadow.csv')}
    allowed={'Cd44','Cd69','Nr4a1','Ifng','Bcl2','Il7r','Id2','Eomes'}
    genes={}
    with (ROOT/'results/MA_S1_v1/run01/tables/cell_marker_evidence.csv').open(encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):
            if r['gene'] in allowed:genes[(r['cell_key'],r['gene'])]=r
    seen=set();sample_count=0
    contrasts=read(T/'unit_competing_state_contrasts.csv')
    for r in contrasts:
        samplekey=(r['cohort'],r['kind'],r['feature'],r['metric'])
        if r['mode']!='UNIT' or r['cluster']!='ALL' or samplekey in seen or num(r['median_difference']) is None:continue
        seen.add(samplekey);sample_count+=1;k=tuple(r[x] for x in idfields)
        for member_role in ['target','reference']:
            vals=[]
            for cell in sets[k][member_role]:
                if r['kind']=='gene':raw=genes[(cell,r['feature'])];v=num(raw[r['metric']]) if raw['measured'].upper()=='TRUE' else None
                elif r['kind']=='depth':v=num(source[cell][r['feature']])
                elif r['feature']=='gdT_boundary':v=num(shadow[cell]['gdT_score_corrected']) if int(shadow[cell]['features_present'])==3 else None
                else:v=num(source[cell][r['feature']+'_score'])
                if v is not None:vals.append(v)
            expected=statistics.median(vals) if vals else None
            ck('median '+str(samplekey)+member_role,equal(expected,num(r[member_role+'_median'])))
            quartiles=statistics.quantiles(vals,n=4,method='inclusive') if len(vals)>1 else [vals[0]]*3 if vals else [None]*3
            ck('IQR '+str(samplekey)+member_role,equal(quartiles[2]-quartiles[0] if vals else None,num(r[member_role+'_IQR'])))
    ck('all9 classes',len({r['contrast'] for r in contrasts})==9)
    ck('exact160380 rows',len(contrasts)==160380)
    ck('missing counterpart remains NA',all(r['median_difference']=='NA' for r in contrasts if int(r['n_target'])==0 or int(r['n_reference'])==0))
    for r in read(T/'input_pre_post.csv')+read(T/'run01_preservation_pre_post.csv'):
        ck('current unchanged '+r['path'],sha(Path(r['path']))==r['sha256_pre']==r['sha256_post'])
    payload=dict(check_count=len(checks),passed=all(r['passed'] for r in checks),failures=[r for r in checks if not r['passed']],numeric_strata_checked=sample_count,scope='Read-only output verification; not independent biological evidence',checks=checks)
    out=RUN/'logs/delivery_checks.json'
    with out.open('x',encoding='utf-8') as f:json.dump(payload,f,indent=2)
    manifest=RUN/'logs/delivery_checks_manifest.json'
    with manifest.open('x',encoding='utf-8') as f:json.dump([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in [Path(__file__).resolve(),out,RUN/'logs/seal.json',T/'output_manifest.csv']],f,indent=2)
    print(json.dumps({k:v for k,v in payload.items() if k!='checks'}))
    if not payload['passed']:raise SystemExit('RETURN: delivery check conflict; no retry')
if __name__=='__main__':main()
