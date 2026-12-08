"""Read-only source/derived-table audit for the bioinformatics-first study plan.

No clustering, marker discovery, new cohort execution or statistical testing.
Original files are hashed; all excerpts and inventory outputs are independent.
"""
from pathlib import Path
import csv, gzip, hashlib, json, re
from collections import Counter
import xml.etree.ElementTree as ET
import pymupdf as fitz

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'reports/C2身份与生信论文定位_20261208_v1'
E = OUT / 'evidence'
T = ROOT / 'results/tables/C2_BIOINFO_POSITION_20261208_v1'
E.mkdir(parents=True, exist_ok=True)
T.mkdir(parents=True, exist_ok=True)
INPUTS = [
 'references/403007220014_罗仁飞_学位论文.pdf',
 'results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01/sources/S03_readable.txt',
 'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_four_definitions_and_substate_benchmark.csv',
 'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_protein_purity_audit_by_cluster.csv',
 'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz',
 'results/tables/LUO_DISCOVERY_REFINEMENT_v1/L1_GSE253902_carotid_paired_patient_ADT_shifts.csv',
 'results/LUO_DISCOVERY_REFINEMENT_v1/run01/remote/coronary4_sample_manifest.csv',
 'results/LUO_GSE155512_CD8_v1/A/author_GSE155512.R',
 'scripts/luo_discovery_refinement_v1/r_server_m1_m2.R',
 'scripts/luo_discovery_refinement_v1/local_tcr_carotid_validation.py',
 'reports/C2_CD127患者级对照_20261206_v1/结果与解释.md',
 'reports/CD127前置与空间参考映射_20261207_v1/结果与汇报说明.md',
]
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(path, obj): path.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding='utf-8')
before = {x: sha(ROOT/x) for x in INPUTS}

pdf = fitz.open(ROOT/INPUTS[0])
index = []
for i, page in enumerate(pdf):
    txt = page.get_text()
    if any(s in txt for s in ['3.11', '3.12', '3.18', '表 2.10']):
        index.append({'pdf_page':i+1,'matches':[s for s in ['3.11','3.12','3.18','表 2.10'] if s in txt]})
pages = [48,49,50,58,59]
for n in pages:
    pg = pdf[n-1]
    (E/f'Luo_PDF_page_{n}.txt').write_text(pg.get_text(), encoding='utf-8')
    pg.get_pixmap(matrix=fitz.Matrix(1.5,1.5)).save(E/f'Luo_PDF_page_{n}.png')
dump(E/'Luo_page_index.json', index)

maintext = (ROOT/INPUTS[1]).read_text(encoding='utf-8-sig')
title = 'Targeting modulated vascular smooth muscle cells in atherosclerosis via FAP-directed immunotherapy'
assert title.casefold() in maintext.casefold() and '10.1126/science.adx1736' in maintext
ids = {'pmid':'41610194','pmcid':'PMC13481335','doi':'10.1126/science.adx1736'}
# Preserve original line locations, retaining methods, captions and reference list.
pars = [(n,'line',' '.join(s.split())) for n,s in enumerate(maintext.splitlines(),1) if s.strip()]
textbody = '\n'.join(f'line {n} {s}' for n,tag,s in pars)
(E/'main_paper_body_indexed.txt').write_text(textbody, encoding='utf-8')
terms = ['CD127','IL7R','IL-7','TCF7','TCF1','stem-like','heart failure','adventitia','FAP','GSE314596']
hits = {term:[{'node':n,'tag':tag,'text':s} for n,tag,s in pars if term.casefold() in s.casefold()] for term in terms}
dump(E/'main_paper_term_audit.json', {'title':title,'article_ids':ids,'scope':'Archived readable full article including methods/captions/references; no complete supplement novelty audit. Zero keyword hits are not proof of novelty.','hits':hits})

def rows(rel):
    p=ROOT/rel
    op=gzip.open if p.suffix=='.gz' else open
    with op(p,'rt',encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
bench=rows(INPUTS[2]); purity=rows(INPUTS[3]); cells=rows(INPUTS[4]); carotid=rows(INPUTS[5]); manifest=rows(INPUTS[6])
schema=list(cells[0])
counts={k:dict(Counter(r[k] for r in cells)) for k in schema if any(v in k.lower() for v in ['state','cluster','definition','substate']) and len(set(r[k] for r in cells))<40}
sample_fields=[k for k in schema if 'sample' in k or 'donor' in k]
c2row=next(r for r in bench if r['definition']=='Def1_Luo_Cluster_C2_Pure')
summary={'verified_from_frozen_derived_tables':True,'cell_rows':len(cells),'schema':schema,'counts':counts,'sample_unique':{k:len(set(r[k] for r in cells)) for k in sample_fields},'C2_benchmark':c2row,'C2_purity':next(r for r in purity if r['cluster']=='LUO_V1_C2'),'carotid_existing_CD127':next(r for r in carotid if r['marker']=='CD127'),'coronary4_datasets':dict(Counter(r['dataset'] for r in manifest)), 'coronary4_units':{d:sorted(set(r['unit_group'] for r in manifest if r['dataset']==d)) for d in set(r['dataset'] for r in manifest)}}
dump(E/'frozen_identity_summary.json',summary)
with (T/'T01_C2_marker_definition_evidence.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['gene','role','C2_detected_percent','source']);w.writeheader()
    for g in ['TCF7','CCR7','SELL','CD44','LEF1','IL7R','GZMK','GZMB','PRF1']:
        w.writerow({'gene':g,'role':'Luo_human_cluster_identity' if g in ['TCF7','CCR7','SELL','CD44'] else ('supplementary_support' if g in ['LEF1','IL7R'] else 'effector_counterevidence'),'C2_detected_percent':c2row['RNA_'+g+'_pct'],'source':INPUTS[2]+':Def1_Luo_Cluster_C2_Pure'})
for rel in INPUTS[7:10]:
    p=ROOT/rel; lines=p.read_text(encoding='utf-8-sig').splitlines()
    if p.name=='author_GSE155512.R': ranges=[(60,90)]
    elif p.name=='r_server_m1_m2.R': ranges=[(339,455)]
    else:ranges=[(245,270),(324,352)]
    selected=[]
    for a,b in ranges:
        selected += [f'{i+1}: {lines[i]}' for i in range(a-1,min(b,len(lines)))]
    (E/(p.stem+'_indexed_excerpt.txt')).write_text('\n'.join(selected),encoding='utf-8')
after={x:sha(ROOT/x) for x in INPUTS}
assert before==after
dump(E/'source_manifest.json',[{'path':x,'sha256':h,'unchanged_after_read':after[x]==h} for x,h in before.items()])
print(json.dumps({'main_title':title,'ids':ids,'body_keyword_hit_counts':{k:len(v) for k,v in hits.items()},'cells':len(cells),'state_counts':counts,'pdf_index':index,'source_files':len(INPUTS)},ensure_ascii=False))
