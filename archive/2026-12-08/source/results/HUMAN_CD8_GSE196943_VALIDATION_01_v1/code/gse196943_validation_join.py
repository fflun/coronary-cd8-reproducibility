from pathlib import Path
import csv,json,collections,hashlib
R=Path(__file__).resolve().parents[1];D=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';A=R/'results/HUMAN_CD8_GSE196943_INPUT_AUDIT_01_v1'
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def write(n,rows):
 with (D/'tables'/n).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
raw=read(D/'remote/trace/raw_fingerprints.csv');original=read(D/'remote/fingerprint/original_fingerprints.csv');keys=read(A/'tables/cell_keys.csv')
byhash=collections.defaultdict(list)
for x in original:byhash[x['sha256']].append(x)
counts=collections.Counter(x['sha256'] for x in raw);mapping=[]
for x in raw:
 matches=byhash[x['sha256']];ok=len(matches)==1 and counts[x['sha256']]==1
 m=matches[0] if ok else None;k=keys[int(m['column_1based'])-1] if ok else {}
 mapping.append(dict(old_cell=x['old_cell'],sha256=x['sha256'],status='UNIQUE_EXACT_EXPRESSION' if ok else 'UNRESOLVED',original_column_1based=m['column_1based'] if ok else '',original_barcode=k.get('barcode',''),patient=k.get('patient',''),tissue=k.get('tissue',''),sample=k.get('sample',''),original_key_multiplicity=k.get('barcode_multiplicity',''),nCount_old=x['nCount'],nFeature_old=x['nFeature']))
write('raw_exact_expression_crosswalk.csv',mapping);assert all(x['status']=='UNIQUE_EXACT_EXPRESSION' for x in mapping)
lookup={x['old_cell']:x for x in mapping};stats={}
for label in ['CD8','Tcell']:
 old=read(R/f'results/tables/archive/revision_v5/revision_v5_{label}_annotation_final.csv');old=[x for x in old if x['dataset']=='GSE196943']
 assert all(x['barcode'] in lookup for x in old)
 joined=[dict(**x,**lookup[x['barcode']],current_annotation_validated=False,current_AB='NOT_DEFINED') for x in old]
 write(label+'_historical_labels_recovered.csv',joined)
 stats[label]=dict(rows=len(joined),matched=len(joined),old_keep=sum(x['keep_for_type_analysis']=='TRUE' for x in joined),old_stemlike=sum(x.get('stemlike_v5')=='TRUE' for x in joined),blood=sum(x['tissue']=='blood' for x in joined))
 groups=collections.defaultdict(list)
 for x in joined:groups[x['sample']].append(x)
 write(label+'_historical_counts_by_sample.csv',[dict(sample=s,patient=xs[0]['patient'],tissue=xs[0]['tissue'],old_label_cells=len(xs),old_keep=sum(x['keep_for_type_analysis']=='TRUE' for x in xs),old_stemlike=sum(x.get('stemlike_v5')=='TRUE' for x in xs),current_valid_CD8='NA_ANNOTATION_HOLD',current_AB='NA',current_reference='NA') for s,xs in sorted(groups.items())])
duplicates=read(A/'tables/duplicate_barcodes.csv');bycol={x['original_column_1based']:x for x in mapping}
write('duplicate_key_provenance.csv',[dict(**x,old_cells=';'.join(bycol[c]['old_cell'] for c in x['columns_1based'].split(';')),unique_expression_hashes=len(set(bycol[c]['sha256'] for c in x['columns_1based'].split(';'))),source='PRESENT_IN_ORIGINAL_TXT_HEADER_NOT_CREATED_BY_RENAMING',library_identity='UNRESOLVED_WITHIN_PATIENT_SAMPLE',action='KEEP_ORIGINAL_COLUMN_ID_NO_MERGE_NO_DROP') for x in duplicates])
result=dict(status='EXACT_EXPRESSION_MAPPING_RECOVERED_ANNOTATION_HOLD',raw_cells=len(raw),original_cells=len(original),unique_raw_hashes=len(counts),unique_original_hashes=len(byhash),matched=len(mapping),fingerprint_genes=len((D/'remote/trace/raw_genes.txt').read_text().splitlines()),historical_labels=stats,DE_starts=0,GSEA_starts=0)
(D/'receipts/MAPPING.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
