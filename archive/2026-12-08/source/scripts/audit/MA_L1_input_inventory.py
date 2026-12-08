"""Read-only remote metadata inventory; matrix bytes hashed, never decompressed."""
import csv, gzip, hashlib, json
from pathlib import Path
base=Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1')
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
md=list(csv.DictReader((base/'results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv').open()))
out={'files':[],'features':[],'alignment':[],'matrix_signal_read':False}
groups=[('GSE251907','Lavillegrand2024','G3','lavillegrand_2024/G3_2_filtered_feature_bc_matrix'),('GSE251907','Lavillegrand2024','G4','lavillegrand_2024/G4_2_filtered_feature_bc_matrix'),('GSE182950','Slenders2022','F7','slenders_2022/F7_2_filtered_feature_bc_matrix')]
bcsets={}
for accession,cohort,lib,rel in groups:
    p=base/'raw_inputs'/rel
    for fname in ('features.tsv.gz','barcodes.tsv.gz','matrix.mtx.gz'):
        f=p/fname
        out['files'].append(dict(accession=accession,library=lib,path=str(f),bytes=f.stat().st_size,sha256=digest(f),role='MIXED_GEX_ANTIBODY_MATRIX_HASH_ONLY' if fname.startswith('matrix') else 'METADATA_READ'))
    with gzip.open(p/'features.tsv.gz','rt') as f:features=list(csv.reader(f,delimiter='\t'))
    with gzip.open(p/'barcodes.tsv.gz','rt') as f:bc=[x.strip() for x in f if x.strip()]
    bcsets[lib]=set(bc)
    for i,row in enumerate(features,1):
        if len(row)>2 and row[2]!='Gene Expression':out['features'].append(dict(accession=accession,library=lib,row_index_1based=i,feature_id=row[0],feature_name=row[1],feature_type=row[2]))
    cells=[r for r in md if r['dataset']==cohort and (lib=='F7' or r['source_barcode'].startswith(lib+'_'))]
    def original(r):return r['source_barcode'] if lib=='F7' else r['source_barcode'][3:]
    out['alignment'].append(dict(accession=accession,library=lib,raw_feature_rows=len(features),raw_barcode_rows=len(bc),raw_barcode_duplicates=len(bc)-len(set(bc)),QC=len(cells),T_KEEP=sum(r['T_status']=='KEEP' for r in cells),CD8_KEEP=sum(r['CD8_status']=='KEEP' for r in cells),unmatched=sum(original(r) not in bcsets[lib] for r in cells),mapped_duplicate_keys=len(cells)-len({original(r) for r in cells}),rule='source_barcode identity' if lib=='F7' else 'remove exact '+lib+'_ prefix only; preserve -1 suffix'))
out['G3_G4_raw_barcode_string_overlap']=len(bcsets['G3']&bcsets['G4'])
manifest=Path('/home/data/t130627/mouse_aorta_meta_atlas/source_cache/manifest.tsv')
out['source_manifest_path']=str(manifest)
out['source_records']=[line.strip() for line in manifest.read_text().splitlines() if '251907' in line or '182950' in line or 'G3_2_' in line or 'G4_2_' in line or 'F7_2_' in line]
print(json.dumps(out))
