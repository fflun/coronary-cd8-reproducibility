"""Local evidence packaging for source design/panel, not expression-derived results."""
import csv,gzip,hashlib,json,shutil
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01';TABLE=ROOT/'results/tables'
def savecsv(p,rows):
 with p.open('x',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
design=RUN/'remote/prepare/sample_design.csv';rows=list(csv.DictReader(design.open()))
savecsv(TABLE/'HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01_sample_design_v1.csv',rows)
m=json.loads((RUN/'remote/metadata_env/GSE253902_metadata.json').read_text());samples=[s for s in m if s['entity']=='SAMPLE'];pairs={}
for s in samples:
 f=s['fields'];title=f['Sample_title'][0];key=title.split(',')[0];c=dict(v.split(': ',1) for v in f.get('Sample_characteristics_ch1',[]));pairs.setdefault(key,[]).append(dict(gsm=s['accession'],title=title,symptom=c.get('symptom presence','NA'),molecule=f.get('Sample_molecule_ch1',['NA'])[0],files=';'.join(v for k,vs in f.items() if k.startswith('Sample_supplementary_file') for v in vs)))
pairrows=[]
for k,v in pairs.items():
 pairrows.append(dict(author_sample=k,n_GSM=len(v),GSMs=';'.join(x['gsm'] for x in v),titles=';'.join(x['title'] for x in v),symptoms=';'.join(sorted(set(x['symptom'] for x in v))),source='GSE253902 official family SOFT',GEX_ADT_pair_level='SAME_AUTHOR_SAMPLE_TITLE; barcode-level NOT_EVALUATED',expression_read=False,independent_of_253903='DIFFERENT_PUBLIC_AUTHOR_SAMPLE_KEYS; broader external-resource reuse NOT_FULLY_AUDITED'))
savecsv(TABLE/'HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01_GSE253902_pairs_v1.csv',pairrows)
panelpath=RUN/'local_sources/GSE253902_Samples_ADT_barcodesequences.txt.gz';lines=gzip.decompress(panelpath.read_bytes()).decode().splitlines();pr=list(csv.DictReader(lines,delimiter='\t'))
proteins=[r['ADT'] for r in pr]
savecsv(TABLE/'HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01_ADT_panel_registry_v1.csv',[dict(submitted_feature=r['ADT'],barcode_sequence=r['barcode sequence'],listed_in_public_panel=True,actual_expression_matrix_feature='NOT_VERIFIED',interpretable_measured_signal='NOT_EVALUATED',GSE253903_assignment='NOT_AUTHORIZED_DIFFERENT_SUBSERIES',source_sha256=sha(panelpath)) for r in pr])
want={'CD3':'CD3_ADT','CD8':'CD8_ADT','PD-1':'CD279_PD-1_ADT','CD62L':'CD62L_ADT','CD45RA':'CD45RA_ADT','CD45RO':'CD45RO_ADT','CCR7':'CD197_CCR7_ADT','IL7R':'CD127_IL-7Ralpha_ADT','CD27':'CD27_ADT','CD28':'CD28_ADT','CD95':'CD95_Fas_ADT','TIM3':'CD366_Tim-3_ADT','LAG3':'CD223_LAG-3_ADT'}
savecsv(TABLE/'HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01_ADT_selected_panel_presence_v1.csv',[dict(marker=k,exact_panel_name=v,listed=v in proteins,matrix_presence='NOT_VERIFIED',signal='NOT_EVALUATED') for k,v in want.items()])
freeze=dict(task='HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01',time=datetime.now(timezone.utc).isoformat(),method_lock_sha256=sha(ROOT/'reports/tasks/HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01_method_lock_v1.md'),sample_design_sha256=sha(design),analysis_started=False,source_GSM_count=12,source_panel_rows=len(pr),public_ADT_sample_pairs=len(pairs),environment_receipt_sha256=sha(RUN/'remote/environment_resume/receipt.json'),codes=[dict(path=str(p.relative_to(ROOT)),sha256=sha(p)) for p in [ROOT/'scripts/atlas/HUMAN_GSE253903_qc.py',ROOT/'scripts/atlas/HUMAN_GSE253903_coarse.R']])
(RUN/'method_input_lock_before_expression.json').write_text(json.dumps(freeze,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(freeze,ensure_ascii=False,indent=2));print('GSE253902_PAIRS',pairrows)
