from pathlib import Path
import csv,json,collections,gzip,re,hashlib,sys
sys.stdout.reconfigure(encoding='utf-8')
R=Path(__file__).resolve().parents[1];D=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1'
def read(p):
 with (gzip.open(p,'rt',encoding='utf-8-sig') if str(p).endswith('.gz') else p.open(encoding='utf-8-sig',newline='')) as f:return list(csv.DictReader(f))
def write(n,rows):
 with (D/'tables'/n).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
mapping={x['old_cell']:x for x in read(D/'tables/raw_exact_expression_crosswalk.csv')}
wirka=read(D/'remote/shared_fingerprint/GSE131778_shared_fingerprints.csv');chow=read(D/'remote/shared_fingerprint/GSE196943_shared_fingerprints.csv')
md={x['cell_key']:x for x in read(D/'remote/wirka/wirka_metadata.csv')};h=collections.defaultdict(list)
for x in wirka:h[x['sha256']].append(x['cell_key'])
atlas=read(R/'results/tables/atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv');atlas_w={x['barcode']:x for x in atlas if x['dataset']=='GSE131778'}
oldcd8={x['old_cell'] for x in read(D/'tables/CD8_historical_labels_recovered.csv')};rows=[]
for x in chow:
 m=mapping[x['cell_key']]
 for k in h[x['sha256']]:
  ak='atlas_GSE131778_'+k;seq=re.match('[ACGT]+',k).group(0)
  rows.append(dict(old_cell=x['cell_key'],original_column=m['original_column_1based'],patient=m['patient'],tissue=m['tissue'],original_barcode=m['original_barcode'],wirka_cell=k,wirka_library=md[k]['library'],shared_gene_count=16691,exact_shared_expression=True,barcode_sequence_equal=seq==m['original_barcode'].split('_')[0],old_CD8_label=x['cell_key'] in oldcd8,in_existing_atlas_CD8=ak in atlas_w,atlas_cell_key=ak,sha256=x['sha256']))
if rows:write('Wirka_exact_shared_expression_links.csv',rows)
summary=dict(shared_genes=16691,linked_pairs=len(rows),unique_GSE196943_cells=len(set(x['old_cell'] for x in rows)),patient_counts=dict(collections.Counter(x['patient'] for x in rows)),all_matching_barcode_sequence=all(x['barcode_sequence_equal'] for x in rows),existing_atlas_CD8_links=sum(x['in_existing_atlas_CD8'] for x in rows),historical_CD8_links=sum(x['old_CD8_label'] for x in rows),limit='Exact equality on common genes only; unmatched cells are NOT proved independent; source object absence does not prove original GEO absence')
(D/'receipts/OVERLAP.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
sources=[('GSE253903','results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_core_cell_scores_and_layers.csv.gz','cell_key'),('GSE246315','results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_cell_rule_sidecar_v1.csv','cell_key'),('GSE314596','results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/inputs/branch_members.csv','cell_key')]
evidence=[];orig_keys={x['original_barcode'] for x in mapping.values()};linked_atlas={x['atlas_cell_key'] for x in rows}
for cohort,path,key in sources:
 p=R/path;rr=read(p);kk={x[key] for x in rr}
 evidence.append(dict(cohort=cohort,source=path,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),rows=len(rr),unique_cells=len(kk),exact_GSE196943_original_keys=len(kk&orig_keys),exact_linked_Wirka_atlas_keys=len(kk&linked_atlas),source_units=';'.join(sorted(set(x.get('gsm',x.get('sampleID',x.get('sample',''))) for x in rr))),conclusion='NO_DIRECT_REUSE_IN_EXAMINED_FROZEN_MEMBERSHIP',limitation='Identifier/provenance check; distinct namespaces alone do not prove biological independence; GSE314596 atlas learning context included Wirka'))
write('current_cohort_input_evidence.csv',evidence)
samples=[];gsm=None
for line in (R/'results/HUMAN_CD8_GSE196943_INPUT_AUDIT_01_v1/sources/GSE196943_metadata.txt').read_text(encoding='utf-8-sig').splitlines():
 if line.startswith('^SAMPLE = '):gsm=line.split(' = ')[1]
 if line.startswith('!Sample_title = '):
  s=line.split(' = ')[1];samples.append(dict(sample=s,gsm=gsm,patient=s.split('_')[0],tissue=s.split('_')[1],capture_library='UNKNOWN_NOT_SEPARATELY_BRIDGED',basis='Archived GEO SOFT sample title'))
write('sample_GSM_crosswalk.csv',samples)
