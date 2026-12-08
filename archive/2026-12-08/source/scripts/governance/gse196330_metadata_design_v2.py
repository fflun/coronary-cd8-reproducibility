from pathlib import Path
import csv,json,collections,math,hashlib,zipfile
ROOT=Path(__file__).resolve().parents[2]; OUT=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_supplement_v2'
SRC=OUT/'sources'; BASE=SRC/'author_selected/SUPPLEMENTARY_CODE_AND_DATA'
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,rows):
 with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def finite(s):
 try:return math.isfinite(float(s))
 except:return False
meta=read(BASE/'Referenced_files/HCV_metadata_August20_2022.csv'); bc=(BASE/'Referenced_files/sct_combine/barcodes.tsv').read_text().splitlines()
assert len(bc)==len(set(bc))==1603
md={r['CellID']:r for r in meta}; assert len(md)==len(meta)
supp=read(SRC/'41467_2022_35281_MOESM6_ESM.csv');sd={r['CellID']:r for r in supp};assert len(sd)==len(supp)
assert set(bc)<=md.keys() and set(bc)<=sd.keys()
rows=[];checks=[]
labels={'PD-1int CD127low':'PINT','PD-1low CD127low':'EFF','ML':'ML','Mem':'Mem','Ex':'Ex'}
for cell in bc:
 r=md[cell];s=sd[cell]
 for col in ('Full_Subject','Epitope','DPI','Disease_Stage','Disease_Outcome'):
  same=float(r[col])==float(s[col]) if col=='DPI' else r[col]==s[col]
  checks.append(dict(CellID=cell,field=col,match=same));assert same,(cell,col)
 label=labels.get(r['MemLike'],'NA')
 rows.append({k:r[k] for k in ('CellID','Full_Subject','DPI','Epitope','Disease_Stage','Disease_Outcome','MemLike','Canonical_Subset','PD1_MFI','CD127_MFI','CD38_MFI','CD95_MFI','PD1','CD127','raw_library_size','raw_gene_count','batch.sequence')}|dict(label=label,dual_MFI=finite(r['PD1_MFI']) and finite(r['CD127_MFI']),DPI_eligible=finite(r['DPI']) and float(r['DPI'])>=0))
save('final_cell_metadata_bridge.csv',rows);save('metadata_key_reconciliation.csv',checks)
eligible=[r for r in rows if r['dual_MFI'] and r['DPI_eligible'] and r['label']!='NA']
coverage=[];members=[]
for level,keys in [('exact',['Full_Subject','DPI','Epitope']),('time',['Full_Subject','DPI']),('subject',['Full_Subject'])]:
 groups=collections.defaultdict(list)
 for r in eligible:groups[tuple(r[k] for k in keys)].append(r)
 for ref in ['Mem','PINT','EFF','Ex']:
  for minimum in (1,2,5):
   selected=[];gs=[]
   for key,rr in groups.items():
    a=[r for r in rr if r['label']=='ML'];b=[r for r in rr if r['label']==ref]
    if min(len(a),len(b))>=minimum:
     selected+=a+b;gs.append(key)
     members.append(dict(level=level,reference=ref,min_each=minimum,stratum='|'.join(key),subject=key[0],n_ML=len(a),n_reference=len(b),cells=';'.join(r['CellID'] for r in a+b)))
   coverage.append(dict(level=level,reference=ref,min_each=minimum,n_subjects=len({r['Full_Subject'] for r in selected}),n_strata=len(gs),n_ML=sum(r['label']=='ML' for r in selected),n_reference=sum(r['label']==ref for r in selected),subjects=';'.join(sorted({r['Full_Subject'] for r in selected})),epitopes=';'.join(sorted({r['Epitope'] for r in selected}))))
save('design_coverage_tradeoffs.csv',coverage);save('design_stratum_membership.csv',members)
count=collections.Counter((r['Full_Subject'],r['label']) for r in eligible)
save('subject_label_coverage.csv',[dict(subject=sub,label=l,n_cells=count[sub,l]) for sub in sorted({r['Full_Subject'] for r in rows}) for l in ('ML','Mem','PINT','EFF','Ex')])
pd=collections.Counter((r['PD1'],r['CD127']) for r in eligible if r['label']=='ML')
with zipfile.ZipFile(SRC/'SUPPLEMENTARY_CODE_AND_DATA.zip') as z:
 name='SUPPLEMENTARY_CODE_AND_DATA/Referenced_files/sct_combine/genes.tsv'; data=z.read(name)
 p=BASE/'Referenced_files/sct_combine/genes.tsv';p.write_bytes(data)
genes=[line.split('\t')[0] for line in data.decode().splitlines()]
fixed=['RUNX3','RPS8','CD247','XCL2','XCL1','RGS1','ITM2C','HOPX','GZMA','NSA2','HLA-DRB1','LDHB','CD63','TRAC','CCL4','KLF2','CST7','LGALS1','APOBEC3G']
save('pre_expression_gene_schema.csv',[dict(gene=g,n_exact=sum(g==x for x in genes),role='fixed19' if g in fixed else 'figure3d_calibration') for g in fixed+['IL7R','PDCD1','CD38','FAS']])
summary=dict(metadata_rows=len(meta),supplement_rows=len(supp),final_unique=len(bc),n_subjects=len({r['Full_Subject'] for r in rows}),timepoints=len({(r['Full_Subject'],r['DPI']) for r in rows}),exact_strata=len({(r['Full_Subject'],r['DPI'],r['Epitope']) for r in rows}),dual_MFI=sum(r['dual_MFI'] for r in rows),eligible_label_dual_MFI=len(eligible),labels=dict(collections.Counter(r['label'] for r in eligible)),ML_gate_categories={str(k):v for k,v in pd.items()},gene_schema_complete=all(g in genes for g in fixed+['IL7R','PDCD1','CD38','FAS']),expression_read=False)
(OUT/'metadata_design_receipt.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary));print(json.dumps(coverage[:12]))
