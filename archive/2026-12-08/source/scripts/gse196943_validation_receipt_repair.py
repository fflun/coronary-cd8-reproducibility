from pathlib import Path
import sys,json,csv,hashlib
r=Path(sys.argv[1]);d=r/'trace';out=r/'receipt_repair';out.mkdir(exist_ok=True)
rows=[]
for n in ['raw_counts','Tenriched_doublet_audited','Tenriched_clean_singlets']:
 p=Path('/home/data/t130627/coronary_Tcell/revision_v4/objects')/('GSE196943_'+n+'.rds')
 md=list(csv.DictReader((d/(n+'_metadata.csv')).open()))
 with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 rows.append(dict(object=n,rows=len(md),sha256_after=h,bytes=p.stat().st_size,sample_unique=len(set(x.get('sample_label','') for x in md)),compartments=sorted(set(x.get('compartment','') for x in md))))
(out/'TRACE_RECOVERED.json').write_text(json.dumps(dict(objects=rows,reason='R jsonlite cannot serialize table; all metadata and fingerprints were exported before failure. Reconstructed receipt only; no RDS reload or scientific rerun.',original_exit=1,DE_starts=0,GSEA_starts=0),indent=2))
