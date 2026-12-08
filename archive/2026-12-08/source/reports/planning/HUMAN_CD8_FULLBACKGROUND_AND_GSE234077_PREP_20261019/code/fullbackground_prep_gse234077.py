"""GSE234077 IO-only adapter. Reuses extract_unit count-QA block from
scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py (lines 183-208).
Changes: GEO tar input, no author cell selection, no expression normalization,
no label assignment; all public barcodes retained and missing author fields blank.
"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import sys, json, csv, gzip, tarfile, hashlib, io, shutil, datetime
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'reports/planning/HUMAN_CD8_FULLBACKGROUND_AND_GSE234077_PREP_20261019'
ENV=ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'
sys.path.insert(0,str(ENV))
import numpy as np, scipy
from scipy.io import mmread
from threadpoolctl import threadpool_limits
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def put(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False),encoding='utf-8')
def csvout(p,rows):
    with p.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def validate(coo,nf,nb):
    assert coo.shape==(nf,nb)
    assert np.isfinite(coo.data).all() and (coo.data>=0).all() and np.equal(coo.data,np.floor(coo.data)).all()
    keys=coo.row.astype(np.int64)*coo.shape[1]+coo.col;keys.sort()
    duplicates=int(np.sum(keys[1:]==keys[:-1]));assert duplicates==0
    return duplicates
def preflight():
    # Actual current IO environment; historical NumPy 2.3.5 is not installed here.
    # No scientific model is run and no package is upgraded by this adapter.
    assert np.__version__=='2.5.2' and scipy.__version__=='1.16.2'
    with threadpool_limits(limits=1):
        a=mmread(io.BytesIO(b'%%MatrixMarket matrix coordinate integer general\n3 2 4\n1 1 2\n2 1 3\n3 1 5\n1 2 4\n'))
    validate(a,3,2);assert np.array_equal(np.bincount(a.col,weights=a.data),[10,4])
    negative=a.copy();negative.data[0]=-1
    try:validate(negative,3,2)
    except AssertionError:pass
    else:raise AssertionError('negative was not rejected')
    dup=mmread(io.BytesIO(b'%%MatrixMarket matrix coordinate integer general\n3 2 2\n1 1 2\n1 1 3\n'))
    try:validate(dup,3,2)
    except AssertionError:pass
    else:raise AssertionError('duplicate was not rejected')
    put(OUT/'evidence/IO_PREFLIGHT.json',dict(status='PASS',python=sys.version,numpy=np.__version__,scipy=scipy.__version__,environment=str(ENV),threads=1,workers=1,real_counts_read=False,checks=['MMread_interface','known_dimensions_UMI','reject_negative','reject_duplicate_coordinates']))
def main():
    preflight()
    archive=OUT/'data/GSE234077_RAW.tar';receipt=json.loads((OUT/'evidence/download_receipt.json').read_text())
    assert archive.stat().st_size==receipt['bytes'] and sha(archive)==receipt['sha256']
    soft=(ROOT/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE234077_metadata.txt').read_text(encoding='utf-8-sig')
    sources={};samples={};gsm=None
    for l in soft.splitlines():
        if l.startswith('^SAMPLE = '):gsm=l.split(' = ')[1];samples[gsm]={'gsm':gsm}
        elif l.startswith('!Sample_title = '):samples[gsm]['sample']=l.split(' = ')[1]
        elif l.startswith('!Sample_characteristics_ch1 = plaque source: '):samples[gsm]['tissue']=l.split(': ')[-1].replace('Pooled ','').lower();samples[gsm]['pool_status']='pooled' if 'Pooled ' in l else 'unpooled'
        elif l.startswith('!Sample_supplementary_file_'):u=l.split(' = ')[1].replace('ftp://','https://');sources[u.rsplit('/',1)[1]]=u
    dest=OUT/'data/mtx';dest.mkdir(exist_ok=True);manifest=[]
    with tarfile.open(archive,'r:') as tar:
        members=tar.getmembers();assert len(members)==30
        for m in members:
            assert m.isfile() and Path(m.name).name==m.name and m.name in sources
            p=dest/m.name
            if not p.exists():
                with tar.extractfile(m) as src,p.open('xb') as dst:shutil.copyfileobj(src,dst)
            assert p.stat().st_size==m.size
            manifest.append(dict(path=str(p.relative_to(ROOT)),url=sources[m.name],bytes=m.size,sha256=sha(p),archive_sha256=receipt['sha256']))
    csvout(OUT/'tables/GSE234077_FILE_MANIFEST.csv',manifest)
    qas=[];metadata=OUT/'tables/GSE234077_CELL_METADATA_TEMPLATE.csv'
    assert not metadata.exists(),'Do not overwrite previous completed metadata'
    with metadata.open('w',newline='',encoding='utf-8-sig') as f:
        fields=['cell_key','original_barcode','library','sample','tissue','pool_status','author_final_keep','celltype','lymphoid_subtype','nCount_public_GEO','nFeature_public_GEO','annotation_status']
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for mp in sorted(dest.glob('*_matrix.mtx.gz')):
            stem=mp.name.removesuffix('_matrix.mtx.gz');gsm=stem.split('_')[0];s=samples[gsm]
            with gzip.open(dest/(stem+'_features.tsv.gz'),'rt') as z:features=list(csv.reader(z,delimiter='\t'))
            with gzip.open(dest/(stem+'_barcodes.tsv.gz'),'rt') as z:barcodes=[l.strip() for l in z]
            ids=[v[0] for v in features];symbols=[v[1] for v in features]
            assert len(ids)==len(set(ids)) and len(barcodes)==len(set(barcodes)) and all(barcodes)
            assert all(len(v)==3 and v[2]=='Gene Expression' for v in features)
            with threadpool_limits(limits=1),gzip.open(mp,'rb') as z:
                coo=mmread(z);z.read() # force gzip CRC/trailer verification, unchanged original IO pattern
            duplicate=validate(coo,len(features),len(barcodes))
            umi=np.bincount(coo.col,weights=coo.data,minlength=len(barcodes))
            nf=np.bincount(coo.col[coo.data>0],minlength=len(barcodes))
            for j,bc in enumerate(barcodes):
                w.writerow(dict(cell_key=gsm+'::'+bc,original_barcode=bc,library=gsm,sample=s['sample'],tissue=s['tissue'],pool_status=s['pool_status'],author_final_keep='',celltype='',lymphoid_subtype='',nCount_public_GEO=int(umi[j]),nFeature_public_GEO=int(nf[j]),annotation_status='AWAITING_AUTHOR_FINAL_METADATA'))
            row=dict(**s,features=len(features),barcodes=len(barcodes),nonzero_entries=int(np.count_nonzero(coo.data)),stored_entries=coo.nnz,total_UMI=int(umi.sum()),zero_UMI_barcodes=int((umi==0).sum()),duplicate_coordinates=duplicate,duplicate_feature_symbols=len(symbols)-len(set(symbols)),gzip_CRC='PASS',integer_nonnegative='PASS',shape='PASS',all_public_barcodes_retained=True)
            qas.append(row);csvout(OUT/'tables/GSE234077_SAMPLE_QA.csv',qas)
            print(json.dumps(row),flush=True);del coo
    assert len(qas)==10 and sum(x['barcodes'] for x in qas)==83121
    assert sum(x['pool_status']=='pooled' for x in qas)==2
    put(OUT/'evidence/GSE234077_QA_COMPLETE.json',dict(status='PASS',libraries=10,features=sorted(set(x['features'] for x in qas)),public_barcodes=83121,published_final_cells=65920,author_final_keep_known=False,mtx_gzip_all_pass=True,total_UMI=sum(x['total_UMI'] for x in qas),new_models=0,new_annotations=0,QC_filter_applied=False,metadata_sha256=sha(metadata),script_sha256=sha(Path(__file__)),time=datetime.datetime.now(datetime.timezone.utc).isoformat()))
if __name__=='__main__':main()
