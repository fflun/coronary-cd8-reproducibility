"""Read and align existing published/project tables. No model, scoring or enrichment."""
from pathlib import Path
import csv,json,hashlib,re
from openpyxl import load_workbook
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_CAI41_REPORT_SYNTHESIS_01_v1';OUT.mkdir(exist_ok=True)
src=ROOT/'results/HUMAN_CAI2022_S7A_METHOD_REVIEW_01_v1/sources/41467_2022_35281_MOESM9_ESM.xlsx'
ours=ROOT/'results/tables/HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01_fgsea41_complete_results_v1.csv'
leading=ROOT/'results/tables/HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01_leading_edge_genes_v1.csv'
external=ROOT/'results/tables/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_fixed19_evidence_summary_v1a.csv'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def write(rows,name):
 with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
rows=list(load_workbook(src,read_only=True,data_only=True)['Phenotypes_GSEA'].values);head=rows[0];pub=[]
for rownum,row in enumerate(rows[1:],2):
 if row[0]=='ML':pub.append(dict(zip(head,row))|{'excel_row':rownum})
a=read(ours);b={x['pathway']:x for x in pub};assert len(a)==len(b)==41 and set(b)=={x['pathway'] for x in a}
def cls(p):
 if p is None or p=='NA':return 'NOT_TESTED'
 p=float(p)
 return 'FDR_LT_0.05' if p<.05 else 'EXPLORATORY_0.05_TO_0.25' if p<.25 else 'NOT_REACH_REPORT_LINE'
out=[]
for x in a:
 y=b[x['pathway']];valid=x['NES']!='NA'
 out.append(dict(pathway=x['pathway'],Cai_excel_row=y['excel_row'],Cai_comparison='ML vs Ex+PINT+Mem+EFF',plaque_comparison='A+B vs same-patient C1 reference',Cai_rank_genes=2606,plaque_rank_genes=853,Cai_NES=y['NES'],Cai_pval=y['pval'],Cai_FDR=y['padj'],Cai_size=y['size'],Cai_class=cls(y['padj']),plaque_NES=x['NES'],plaque_pval=x['pval'],plaque_FDR=x['FDR'],plaque_size=x['size'],plaque_whole_set_n=x['whole_set_n'],plaque_class=cls(x['FDR']),direction_relation=('SAME' if float(x['NES'])*y['NES']>0 else 'OPPOSITE') if valid else 'NOT_EVALUABLE',Cai_leading_edge=y['leadingEdge'],plaque_leading_edge=x['leadingEdge']))
write(out,'Cai_ML_vs_plaque_all41.csv')
ex={x['gene']:x for x in read(external)};lead=read(leading);support=[]
for x in lead:
 if x['gene'] in ex:
  z=ex[x['gene']]
  support.append(dict(pathway=x['pathway'],gene=x['gene'],plaque_log2FC=x['log2FC'],external_P8_log2FC=z['P8_logFC'],external_P8_FDR=z['P8_FDR_fixed853'],external_reason=z['reason'],external_evidence_grade=z['evidence_grade'],external_sensitivity_grade=z['sensitivity_grade'],external_patient_same_direction=z['patient_same_original'],external_patient_valid=z['patient_valid'],external_U7_FDR=z['U7_FDR_fixed853'],evidence_unit='Existing gene-level result; not external pathway test'))
write(support,'leading_edge_existing_external19_evidence.csv')
selected=['CD8+.EM','CD8+.cytotoxic','HALLMARK_INTERFERON_GAMMA_RESPONSE','HALLMARK_MYC_TARGETS_V1','Central.memory','Progenitor.exhausted']
lines=['# Cai原文ML与斑块：41项已有结果对照','', '仅逐键摘录已发布/已完成数值，不新增统计；相同名称不表示相同可测成员。原文ML为A84:I124，原文padj原样保留。','', '|集合|原文NES|原文FDR|原文交集|斑块NES|斑块FDR|斑块交集/完整集合|方向|','|---|---:|---:|---:|---:|---:|---:|---|']
for x in out:
 def f(v):return 'NA' if v=='NA' else f'{float(v):.6g}'
 lines.append(f"|{x['pathway']}|{f(x['Cai_NES'])}|{f(x['Cai_FDR'])}|{x['Cai_size']}|{f(x['plaque_NES'])}|{f(x['plaque_FDR'])}|{x['plaque_size']}/{x['plaque_whole_set_n']}|{x['direction_relation']}|")
(OUT/'Cai_ML_vs_plaque_all41.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
inputs=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in [src,ours,leading,external]]
(OUT/'source_receipt.json').write_text(json.dumps(dict(inputs=inputs,published_ML_rows=len(pub),excel_rows=[min(x['excel_row'] for x in pub),max(x['excel_row'] for x in pub)],published_significant=sum(x['padj']<.05 for x in pub),published_trend=sum(.05<=x['padj']<.25 for x in pub),new_scientific_analysis=False,existing_tables_aligned=True),ensure_ascii=False,indent=2),encoding='utf8')
print((OUT/'source_receipt.json').read_text(encoding='utf8'))
print(json.dumps([x for x in out if x['pathway'] in selected],ensure_ascii=False,indent=2))
