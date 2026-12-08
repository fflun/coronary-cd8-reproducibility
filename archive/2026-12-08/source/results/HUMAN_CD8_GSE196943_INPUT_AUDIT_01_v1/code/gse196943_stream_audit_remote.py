"""Input structure audit only: one streaming pass, no labels/models/filtering."""
from pathlib import Path
import csv, json, hashlib, re, time, resource, traceback
from collections import Counter, defaultdict
import numpy as np
R=Path(__file__).resolve().parent
def save(n,x): (R/n).write_text(json.dumps(x,indent=2),encoding='utf-8')
def table(n,rows):
    if rows:
        with (R/n).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    start=time.time();cfg=json.loads((R/'config.json').read_text());p=Path(cfg['counts'])
    toy=np.fromstring('0 2 3 0',sep=' ');assert len(toy)==4 and toy.sum()==5
    save('PREFLIGHT.json',dict(numpy=np.__version__,synthetic_parser='PASS',threads=1,workers=1,scope='INPUT_AUDIT_ONLY'))
    before=p.stat();h=hashlib.sha256();sets=cfg['sets'];target=set().union(*map(set,sets.values()))
    genes=[];coverage=[];samplegene=[];dup_different=Counter()
    with p.open('rb') as f:
        raw=f.readline();h.update(raw);barcodes=[s.strip('"') for s in raw.decode().split()];n=len(barcodes)
        parsed=[re.fullmatch(r'([ACGT]+)_([A-L])_(plaque|blood)',b) for b in barcodes];assert all(parsed),'Unparsed cell keys'
        samples=[m[2]+'_'+m[3] for m in parsed];group={s:np.array([i for i,x in enumerate(samples) if x==s]) for s in sorted(set(samples))}
        positions=defaultdict(list)
        for i,b in enumerate(barcodes):positions[b].append(i)
        duplicate={b:v for b,v in positions.items() if len(v)>1}
        totals=np.zeros(n);features=np.zeros(n,dtype=np.int64);maxval=0.;nonzero=0
        for row,raw in enumerate(f,1):
            h.update(raw);g,sep,values=raw.partition(b' ');assert sep
            g=g.decode().strip('"');a=np.fromstring(values,sep=' ')
            assert len(a)==n,('wrong row width',row,g,len(a),n)
            assert np.isfinite(a).all() and (a>=0).all() and (a==np.floor(a)).all(),('non-count value',row,g)
            detected=a>0;totals+=a;features+=detected;nonzero+=int(detected.sum());maxval=max(maxval,float(a.max()))
            genes.append(dict(row_1based=row,gene=g,total_counts=int(a.sum()),cells_detected=int(detected.sum())))
            for b,ii in duplicate.items():
                if not (a[ii]==a[ii[0]]).all():dup_different[b]+=1
            if g in target:
                coverage.append(dict(gene=g,row_1based=row,total_counts=int(a.sum()),cells_detected=int(detected.sum())))
                for s,ii in group.items():samplegene.append(dict(gene=g,row_1based=row,sample=s,patient=s.split('_')[0],tissue=s.split('_')[1],n_cells=len(ii),cells_detected=int(detected[ii].sum()),total_counts=int(a[ii].sum())))
            if row%5000==0:save('PROGRESS.json',dict(rows=row,elapsed_seconds=time.time()-start))
    after=p.stat();assert (before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns),'Input changed'
    gc=Counter(x['gene'] for x in genes);cd={}
    for x in coverage:cd.setdefault(x['gene'],[]).append(x)
    cov=[]
    for name,members in sets.items():
        for g in members:cov.append(dict(gene_set=name,gene=g,feature_occurrences=gc[g],present=gc[g]>0,detected_any=any(x['cells_detected']>0 for x in cd.get(g,[])),cells_detected_summed_over_feature_rows=sum(x['cells_detected'] for x in cd.get(g,[]))))
    table('cell_keys.csv',[dict(column_1based=i+1,barcode=b,patient=parsed[i][2],tissue=parsed[i][3],sample=samples[i],barcode_multiplicity=len(positions[b]),total_counts=int(totals[i]),n_features_detected=int(features[i])) for i,b in enumerate(barcodes)])
    table('sample_counts.csv',[dict(sample=s,patient=s.split('_')[0],tissue=s.split('_')[1],n_cells=len(ii),n_unique_barcodes=len(set(barcodes[i] for i in ii)),CD8_cells='NA_NOT_TRACEABLE',AB_candidate_cells='NA_NOT_DEFINED',reference_cells='NA_NOT_DEFINED') for s,ii in group.items()])
    table('gene_inventory.csv',genes);table('gene_set_coverage.csv',cov);table('target_gene_by_sample.csv',samplegene)
    table('duplicate_barcodes.csv',[dict(barcode=b,columns_1based=';'.join(str(i+1) for i in ii),multiplicity=len(ii),n_gene_rows_with_different_counts=dup_different[b]) for b,ii in duplicate.items()])
    table('duplicate_genes.csv',[dict(gene=g,multiplicity=c) for g,c in gc.items() if c>1])
    summary=dict(status='INPUT_AUDIT_COMPLETE',path=str(p),bytes=before.st_size,sha256=h.hexdigest(),n_feature_rows=len(genes),n_unique_gene_symbols=len(gc),n_cells=n,n_unique_cell_keys=len(positions),n_duplicate_cell_keys=len(duplicate),n_duplicate_gene_symbols=sum(c>1 for c in gc.values()),samples={s:len(ii) for s,ii in group.items()},value_type='ALL_FINITE_NONNEGATIVE_INTEGER',max_count=maxval,nonzero_entries=nonzero,total_counts=int(totals.sum()),coverage={name:dict(size=len(members),present=sum(gc[g]>0 for g in members),unique=sum(gc[g]==1 for g in members),detected=sum(any(x['cells_detected']>0 for x in cd.get(g,[])) for g in members),missing=[g for g in members if gc[g]==0]) for name,members in sets.items()},elapsed_seconds=time.time()-start,peak_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,no_annotation_or_AB_or_DE_or_GSEA=True)
    save('COMPLETE.json',summary)
if __name__=='__main__':
    try:main()
    except Exception:
        save('FAILURE.json',dict(traceback=traceback.format_exc()));raise
