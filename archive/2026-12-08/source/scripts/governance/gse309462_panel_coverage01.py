"""Frozen panel-only independent provisional coverage, not final annotation."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[key]='1'
from pathlib import Path
import csv, gzip, hashlib, io, itertools, json, sys, tarfile, datetime, platform
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from gse309462_minimal_coverage01 import ROOT,OUT,SRC,files,sha,stamp,save,log
DESIGN=ROOT/'reports/tasks/HUMAN-GSE309462-MINIMAL-CD8-COVERAGE-01_design_v1.md'
GROUPS={
 'T':'CD3D CD3E CD3G TRAC TRBC1 TRBC2'.split(),
 'Taux':'CD2 CD7 LCK LAT'.split(), 'CD':'CD8A CD8B CD4'.split(),
 'AB':'TRAC TRBC1 TRBC2'.split(), 'GD':'TRDC TRGC1 TRGC2'.split(),
 'NK':'NKG7 KLRD1 FCGR3A TYROBP'.split(),
 'MYELOID':'LST1 LYZ CD68 S100A8 S100A9 FCER1G'.split(),
 'B':'MS4A1 CD79A CD79B'.split(), 'EC':'PECAM1 VWF KDR'.split(),
 'MURAL':'ACTA2 RGS5 MYH11'.split(),
 'MEMORY':'TCF7 LEF1 CCR7 SELL IL7R LTB MAL BCL2'.split(),
 'MEM_ANCHOR':'TCF7 LEF1 CCR7 SELL IL7R MAL'.split(),
 'CYTO':'PRF1 GZMB FGFBP2 GNLY'.split(), 'AUX':'GZMK CCL5 GZMH'.split()}
PANEL=sorted(set(sum(GROUPS.values(),[])))
assert not any(x.startswith('HLA') or x in ('CD74','PDCD1','TOX','HAVCR2','LAG3') for x in PANEL)
def writecsv(p,rows):
    with p.open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
def classify(d):
    # d: panel counts for a cell. Missing features must not be substituted by zero.
    if any(g not in d for g in PANEL): return {'entry':'NA_FEATURE_MISSING','state':'NA_FEATURE_MISSING'}
    def n(gs): return sum(d[g]>0 for g in gs)
    def s(gs): return sum(d[g] for g in gs)
    # Fixed 10k scaling supplied; comparisons within the same cell only.
    den=d['_total']; scale=10000/max(den,1)
    def score(gs): return float(np.mean(np.log1p([d[g]*scale for g in gs])))
    T=GROUPS['T']; AB=GROUPS['AB']; gd=GROUPS['GD']
    t=n(T)>=2 and s(T)>=3 and n(AB)>=1
    bs=t and d['CD8B']>0
    ao=t and not bs and d['CD8A']>0 and n(T)>=3 and s(T)>=5
    potential=bs or ao
    coherent=[]; weak=[]
    for k in ('MYELOID','B','EC','MURAL'):
        gs=GROUPS[k]
        hit=n(gs)>=3 and s(gs)>=5 and score(gs)>=score(T)
        if hit: coherent.append(k)
        elif n(gs)>0: weak.append(k)
    gd_hit=d['TRDC']>0 and (d['TRGC1']>0 or d['TRGC2']>0) and s(gd)>=3 and score(gd)>=score(AB)
    if gd_hit: coherent.append('GD')
    elif n(gd)>0: weak.append('GD')
    cd4_ambiguity=ao and d['CD4']>=2 and d['CD4']>d['CD8A']
    entry='CD8B_SUPPORTED' if bs else 'CD8A_ONLY_COMPATIBLE' if ao else 'T_OTHER_OR_UNRESOLVED' if t else 'NO_SUFFICIENT_T_COMBINATION'
    if potential and coherent: entry='COHERENT_LINEAGE_CONFLICT_HOLD'
    elif cd4_ambiguity: entry='CD4_CD8A_AMBIGUITY_HOLD'
    memory=n(GROUPS['MEMORY'])>=2 and n(GROUPS['MEM_ANCHOR'])>=1
    cyto=(d['PRF1']>0 or d['GZMB']>0) and (d['FGFBP2']>0 or d['GNLY']>0)
    state='MIXED' if memory and cyto else 'MEMORY_ONLY' if memory else 'CYTOTOXIC_ONLY' if cyto else 'STATE_UNRESOLVED'
    return dict(entry=entry,state=state,T_supported=t,T_detected=n(T),T_UMI=s(T),CD8_preboundary=potential,
                memory_detected=n(GROUPS['MEMORY']),cytotoxic_detected=n(GROUPS['CYTO']),
                coherent_conflicts=';'.join(coherent) or 'NONE',weak_codetection=';'.join(weak) or 'NONE',
                CD4_detected=d['CD4']>0,NK_detected=n(GROUPS['NK']))
def fixture(gs):
    d={g:0 for g in PANEL}; d.update(gs); d['_total']=1000; return classify(d)
def preflight():
    tests=[]
    def test(name,ok): assert ok,name; tests.append(dict(test=name,pass_=bool(ok)))
    t={'CD3D':2,'CD3E':2,'TRAC':2,'CD8B':1}
    test('memory',fixture({**t,'IL7R':1,'LTB':1})['state']=='MEMORY_ONLY')
    test('cytotoxic',fixture({**t,'PRF1':1,'GNLY':1})['state']=='CYTOTOXIC_ONLY')
    test('mixed_not_two_groups',fixture({**t,'PRF1':1,'GNLY':1,'IL7R':1,'LTB':1})['state']=='MIXED')
    test('weak_myeloid_retained',fixture({**t,'LYZ':1,'LST1':1})['entry']=='CD8B_SUPPORTED')
    test('coherent_myeloid_hold',fixture({**t,'LYZ':20,'LST1':20,'CD68':20})['entry']=='COHERENT_LINEAGE_CONFLICT_HOLD')
    test('NK_is_not_exclusion',fixture({**t,'NKG7':30,'KLRD1':20,'TYROBP':20})['entry']=='CD8B_SUPPORTED')
    test('single_CD8_not_T',fixture({'CD8A':20})['entry']=='NO_SUFFICIENT_T_COMBINATION')
    test('CD8A_only_separate',fixture({'CD3D':2,'CD3E':2,'TRAC':2,'CD8A':1})['entry']=='CD8A_ONLY_COMPATIBLE')
    test('GD_hold',fixture({**t,'TRDC':20,'TRGC1':20})['entry']=='COHERENT_LINEAGE_CONFLICT_HOLD')
    test('missing_feature_NA',classify({})['entry']=='NA_FEATURE_MISSING')
    test('single_CD4_not_exclusion',fixture({**t,'CD4':2})['entry']=='CD8B_SUPPORTED')
    test('CD4_dominant_A_hold',fixture({'CD3D':2,'CD3E':2,'TRAC':2,'CD8A':1,'CD4':3})['entry']=='CD4_CD8A_AMBIGUITY_HOLD')
    # independent numpy accumulation toy
    trip=np.array([[0,0,2],[1,0,3],[0,1,1]],dtype=np.int64)
    test('total_UMI_accumulation',np.bincount(trip[:,1],weights=trip[:,2]).tolist()==[5,1])
    test('detected_gene_accumulation',np.bincount(trip[:,1]).tolist()==[2,1])
    save('panel_preflight.json',dict(time_utc=stamp(),tests=tests,python=sys.version,numpy=np.__version__,expression_read=False))
    save('scientific_freeze.json',dict(time_utc=stamp(),design_sha256=sha(DESIGN),script_sha256=sha(Path(__file__)),groups=GROUPS,
        symptom_fields_used_in_classification=False,HLA_outcome_used=False,workers=2,internal_threads=1,memory_GB=2))
    protected=[ROOT/'STATUS.md',ROOT/'reports/HUMAN-GSE309462-CLINICAL-CD8-METADATA-READINESS-01_completion_v1.md',ROOT/'reports/HUMAN-GSE309462-AUTHOR-ANNOTATION-SEARCH-02_completion_v1.md']
    save('protected_before.json',[dict(path=str(p.relative_to(ROOT)),sha256=sha(p)) for p in protected])
    log(dict(stage='panel_preflight',status='PASS',checks=len(tests),genes=len(PANEL)))
def process(number):
    sample=f'Sample{number}'; name,size=files()[number-1]; path=SRC/name
    target=OUT/'patients'/sample; target.mkdir(parents=True,exist_ok=True)
    assert not (target/'complete.json').exists(),'Completed samples must not rerun'
    assert path.stat().st_size==size
    with tarfile.open(path,'r:gz') as tar:
        members=[m for m in tar.getmembers() if m.isfile()]
        names=[m.name for m in members]
        required=[]
        for basename in ('barcodes.tsv.gz','features.tsv.gz','matrix.mtx.gz'):
            matches=[s for s in names if s.startswith(sample+'/') and s.split('/')[-1]==basename]
            assert len(matches)==1,('Expected one count-triplet member',basename,matches)
            required.append(matches[0])
        duplicate_archives=[]
        for zipped in [s for s in names if s.endswith('/filtered_feature_bc_matrix.zip')]:
            import zipfile
            with zipfile.ZipFile(io.BytesIO(tar.extractfile(zipped).read())) as z:
                zfiles=[i for i in z.infolist() if not i.is_dir()]
                assert sorted(i.filename for i in zfiles)==sorted(s.split('/')[-1] for s in required)
                for i in zfiles:
                    original=next(s for s in required if s.split('/')[-1]==i.filename)
                    assert hashlib.sha256(z.read(i)).hexdigest()==hashlib.sha256(tar.extractfile(original).read()).hexdigest()
            duplicate_archives.append(zipped)
        data_names=[s for s in names if s!=f'{sample}/.DS_Store' and s not in duplicate_archives]
        assert sorted(data_names)==sorted(required),('Unexpected members; inspect metadata first',names)
        features=[x.split('\t') for x in gzip.decompress(tar.extractfile(required[1]).read()).decode().splitlines()]
        barcodes=gzip.decompress(tar.extractfile(required[0]).read()).decode().splitlines()
        assert len(barcodes)==len(set(barcodes)) and all(barcodes)
        assert len({f[0] for f in features})==len(features),'Duplicate feature IDs'
        route={}; audits=[]
        for g in PANEL:
            idx=[i for i,f in enumerate(features) if len(f)>1 and f[1]==g]
            assert len(idx)<=1,('Multiple features match panel gene',g)
            if idx: route[idx[0]]=PANEL.index(g)
            audits.append(dict(symbol=g,feature_index_1based=idx[0]+1 if idx else 'NA',feature_id=features[idx[0]][0] if idx else 'NA'))
        writecsv(target/'feature_routes.csv',audits)
        assert len(route)==len(PANEL),('Missing panel genes: stop before values', [x for x in audits if x['feature_id']=='NA'])
        assert all(features[i][0].startswith('ENSG') for i in route),'Nonhuman features'
        mt=np.array([f[1].upper().startswith('MT-') for f in features]); n=len(barcodes)
        counts=np.zeros((len(PANEL),n),dtype=np.int64); totals=np.zeros(n,dtype=np.int64); detected=totals.copy(); mitochondrial=totals.copy()
        panelrow=np.full(len(features),-1,dtype=np.int64)
        for ri,pi in route.items(): panelrow[ri]=pi
        seen=0; keys=[]; zeros=0
        with gzip.GzipFile(fileobj=tar.extractfile(required[2])) as stream:
            header=stream.readline(); assert b'MatrixMarket matrix coordinate' in header and b'general' in header,header
            dims=stream.readline()
            while dims.startswith(b'%'): dims=stream.readline()
            nr,nc,nnz=map(int,dims.split()); assert (nr,nc)==(len(features),n)
            while lines:=list(itertools.islice(stream,100000)):
                arr=np.fromstring(b''.join(lines).decode('ascii'),sep=' ',dtype=np.float64)
                assert arr.size==len(lines)*3,'Invalid matrix payload'
                arr=arr.reshape(-1,3)
                assert np.all(np.isfinite(arr)) and np.all(arr==np.floor(arr)) and np.all(arr[:,2]>=0)
                z=arr.astype(np.int64); rows=z[:,0]-1; cols=z[:,1]-1; vals=z[:,2]
                assert rows.min()>=0 and rows.max()<nr and cols.min()>=0 and cols.max()<nc
                seen+=len(z); keys.append(rows*nc+cols)
                nonzero=vals>0; zeros+=int((~nonzero).sum())
                totals+=np.bincount(cols,weights=vals,minlength=n).astype(np.int64)
                detected+=np.bincount(cols[nonzero],minlength=n)
                mask=mt[rows]; mitochondrial+=np.bincount(cols[mask],weights=vals[mask],minlength=n).astype(np.int64)
                mask=panelrow[rows]>=0
                np.add.at(counts,(panelrow[rows[mask]],cols[mask]),vals[mask])
        assert seen==nnz
        key=np.concatenate(keys); assert len(np.unique(key))==seen,'Duplicate matrix coordinates'; del keys,key
        assert np.all(counts.sum(axis=0)<=totals)
        pct=np.divide(100*mitochondrial,totals,out=np.full(n,np.nan),where=totals>0)
        records=[]
        for c,bc in enumerate(barcodes):
            d={g:int(counts[i,c]) for i,g in enumerate(PANEL)}; d['_total']=int(totals[c]); res=classify(d)
            q=bool(detected[c]>=200 and totals[c]>=500 and pct[c]<=20)
            records.append(dict(sample=sample,GSM=name.split('_')[0],barcode=bc,cell_key=sample+'::'+bc,total_UMI=int(totals[c]),nFeature=int(detected[c]),MT_percent=float(pct[c]),technical_evaluable=q,**res,**{g:d[g] for g in PANEL}))
        writecsv(target/'cell_panel_evidence.csv',records)
        report=dict(sample=sample,source_bytes=size,source_sha256=sha(path),n_features=nr,n_cells=nc,nnz=nnz,explicit_zero_entries=zeros,coordinate_duplicates=0,barcodes_unique=True,MT_features=int(mt.sum()),author_annotation_present=False,
                    scope='Panel-only independent provisional coverage; all-gene aggregates for technical QC only; no HLA gene result export',
                    median_UMI=float(np.median(totals)),median_nFeature=float(np.median(detected)),median_MT=float(np.nanmedian(pct)),technical_evaluable=sum(r['technical_evaluable'] for r in records),complete_utc=stamp())
        (target/'complete.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
        return report
def run():
    freeze=json.loads((OUT/'scientific_freeze.json').read_text())
    assert freeze['design_sha256']==sha(DESIGN) and freeze['script_sha256']==sha(Path(__file__))
    for p in json.loads((OUT/'protected_before.json').read_text()): assert sha(ROOT/p['path'])==p['sha256']
    with ProcessPoolExecutor(max_workers=2) as pool:
        for result in pool.map(process,range(1,13)): log(dict(stage='sample_complete',**result))
    log(dict(stage='all_samples_complete'))
if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    if sys.argv[1]=='preflight': preflight()
    elif sys.argv[1]=='run': run()
    else: raise ValueError('Unknown mode')
