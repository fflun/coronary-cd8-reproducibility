"""Stream three frozen matrices: only mapped607 CD8 nonHTO ADT, no RNA values."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import csv,gzip,hashlib,json,math,sys,socket,time,traceback
from pathlib import Path
from datetime import datetime,timezone
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def table(p,rows):
    with p.open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows({k:'NA' if v is None else v for k,v in r.items()} for r in rows)
def main():
    control=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=False)
    cfg=json.loads(control.read_text());receipts=[];files=[]
    # Verify all9 first, before numerical reads.
    for r in cfg['raw_files']:
        p=Path(r['path']);h=sha(p);n=p.stat().st_size
        assert h==r['sha256'] and n==int(r['bytes']),'RAW HASH CONFLICT '+str(p)
        files.append(dict(path=str(p),bytes=n,pre_sha256=h,library=r['library']))
    table(out/'raw_pre.csv',files)
    for lib in ['G3','G4','F7']:
        start=time.time();paths={Path(r['path']).name:Path(r['path']) for r in cfg['raw_files'] if r['library']==lib}
        with gzip.open(paths['features.tsv.gz'],'rt') as f:feats=[r.rstrip('\r\n').split('\t') for r in f]
        inv=[r for r in cfg['feature_inventory'] if r['library']==lib]
        assert [(i+1,*r[:3]) for i,r in enumerate(feats) if r[2]=='Antibody Capture']==[(int(r['row_index_1based']),r['feature_id'],r['feature_name'],r['feature_type']) for r in inv]
        proteins={int(r['row_index_1based']):r['feature_id'] for r in inv if not r['feature_id'].startswith('Hashtag')}
        assert len(proteins)==(42 if lib=='F7' else 43)
        with gzip.open(paths['barcodes.tsv.gz'],'rt') as f:bc=[r.rstrip('\r\n') for r in f]
        assert len(bc)==len(set(bc))
        keys=[r for r in cfg['crosswalk'] if r['library']==lib];colmap={int(r['raw_column_1based']):r for r in keys};assert len(colmap)==len(keys)
        for col,r in colmap.items():assert bc[col-1]==r['raw_barcode']
        sums={c:0. for c in colmap};totals={c:0 for c in colmap};selected={};seen=set();records=0
        with gzip.open(paths['matrix.mtx.gz'],'rt') as f:
            header=next(f).strip();assert header.lower()=='%%matrixmarket matrix coordinate integer general'
            line=next(f)
            while line.startswith('%'):line=next(f)
            nr,nc,nnz=map(int,line.split());assert nr==len(feats) and nc==len(bc)
            for line in f:
                a=line.split();records+=1;assert len(a)==3
                i,j=int(a[0]),int(a[1]);assert 1<=i<=nr and 1<=j<=nc
                if i not in proteins or j not in colmap:continue
                assert (i,j) not in seen,'DUPLICATE ADT COORDINATE';seen.add((i,j))
                v=int(a[2]);assert v>=0
                sums[j]+=math.log1p(v);totals[j]+=v
                if proteins[i] in cfg['markers']:selected[(j,proteins[i])]=v
            assert records==nnz
        vals=[];norm=[]
        for j,c in sorted(colmap.items()):
            denom=sums[j]/len(proteins);norm.append(dict(cell_key=c['cell_key'],library=lib,n_nonHTO_proteins=len(proteins),sum_log1p_ADT=sums[j],mean_log1p_ADT=denom,total_nonHTO_ADT_count=totals[j],matrix_complete=True))
            for marker in cfg['markers']:
                measured=marker in proteins.values();valid=totals[j]>0
                status='NOT_MEASURED' if not measured else 'TECHNICAL_MISSING_ZERO_ADT_LIBRARY' if not valid else 'MEASURED_ZERO' if selected.get((j,marker),0)==0 else 'MEASURED_NONZERO'
                count=selected.get((j,marker),0) if measured else None
                vals.append(dict(cell_key=c['cell_key'],cohort=c['dataset'],library=lib,pool=c['biological_unit'],raw_barcode=c['raw_barcode'],raw_column_1based=j,marker=marker,feature_row_1based=next((i for i,v in proteins.items() if v==marker),None),measurement_status=status,count=count,log1p=math.log1p(count) if measured and valid else None,CLR=math.log1p(count)-denom if measured and valid else None,CLR_denominator_mean_log1p=denom,n_nonHTO_denominator=len(proteins)))
        table(out/(lib+'_protein_values.csv'),vals);table(out/(lib+'_normalization.csv'),norm)
        receipts.append(dict(library=lib,mapped_CD8=len(keys),nonHTO_proteins=len(proteins),matrix_records_verified=records,selected_ADT_coordinates=len(seen),elapsed_seconds=time.time()-start,RNA_values_retained=False,unlisted_proteins='normalization denominator only',HTO_excluded=True))
        print(json.dumps(receipts[-1]),flush=True)
    for r in files:
        r['post_sha256']=sha(r['path']);r['post_bytes']=Path(r['path']).stat().st_size;r['unchanged']=r['pre_sha256']==r['post_sha256'] and r['bytes']==r['post_bytes'];assert r['unchanged']
    table(out/'raw_pre_post.csv',files)
    receipt=dict(task=cfg['task'],host=socket.gethostname(),utc=datetime.now(timezone.utc).isoformat(),control_sha256=sha(control),script_sha256=sha(__file__),workers=1,libraries=receipts)
    with (out/'receipt.json').open('x') as f:json.dump(receipt,f,indent=2)
    outputs=[dict(name=p.name,bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(out.iterdir()) if p.is_file()]
    with (out/'output_manifest.json').open('x') as f:json.dump(outputs,f,indent=2)
if __name__=='__main__':main()
