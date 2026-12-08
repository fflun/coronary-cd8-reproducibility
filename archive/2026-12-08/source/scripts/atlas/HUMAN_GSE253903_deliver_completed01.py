"""Package completed GSE253903 feasibility only, with explicit non-certified boundaries."""
import json,hashlib,csv
from pathlib import Path
import pandas as pd
import HUMAN_GSE253903_resume01 as r
t=r.t;ROOT=t.ROOT;RUN=r.RUN;BASE=r.BASE;P='HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01'
def save(name,x):t.save(RUN/name,x)
def table(name,x):
 p=ROOT/'results/tables'/f'{P}_{name}_v2.csv';assert not p.exists();pd.DataFrame(x).to_csv(p,index=False,na_rep='NA')

def prepare():
 source=json.loads((RUN/'remote/manual_input01/input_manifest.json').read_text())
 table('input_manifest',source)
 md=pd.read_csv(RUN/'remote/coarse/barcode_coarse_annotation.csv.gz');c=md[md.provisional_CD8]
 gamma=c[['count_TRDC','count_TRGC1','count_TRGC2']]
 rows=[]
 for gsm,x in c.groupby('gsm'):
  g=x[['count_TRDC','count_TRGC1','count_TRGC2']]
  rows.append(dict(gsm=gsm,n_provisional_CD8=len(x),single_gamma_marker_flag=int(x.gamma_delta_low_signal.sum()),single_gamma_marker_ge2UMI=int((x.gamma_delta_low_signal & (g.max(axis=1)>=2)).sum()),NK_associated_flag=int(x.NK_associated_flag.sum()),outside_T_enriched_cluster=int((~x.T_enriched_cluster).sum()),one_T_gene_cluster_supported=int((x.t_genes_detected==1).sum()),note='Flags overlap. Single gamma marker is not always low count; no confirmed alpha-beta call.'))
 table('CD8_review_flags',rows)
 total=dict(n_CD8=len(c),single_gamma_marker_flag=int(c.gamma_delta_low_signal.sum()),single_gamma_marker_ge2UMI=int((c.gamma_delta_low_signal&(gamma.max(axis=1)>=2)).sum()),single_gamma_max_UMI=int(gamma[c.gamma_delta_low_signal].max().max()),outside_T_enriched_cluster=int((~c.T_enriched_cluster).sum()),one_T_gene_cluster_supported=int((c.t_genes_detected==1).sum()),flags_overlap=True,no_new_exclusions=True)
 save('boundary_interpretation.json',total)
 images=[('sample_CD8_coverage.png','ACCEPT_DESCRIPTIVE','12 source samples; no symptom effect test.'),('canonical_lineage_dotplot.png','ACCEPT_COARSE_LINEAGE_ONLY','21 temporary clusters, no formal subtype calls.'),('QC_distributions.png','ACCEPT_QC','Boxplots omit outliers visually; all cells remain in QC tables.'),('scrublet_diagnostics_v2.png','ACCEPT_QC_WITH_MODEL_LIMITATION','Automatic thresholds retained; no verified true singlet/doublet labels.'),('scrublet_diagnostics.png','SUPERSEDED_LAYOUT_ONLY','Title and legend overlap; v2 changes layout only.'),('coarse_PCA_lineage.png','EXPLORATORY_NOT_FORMAL_NK_ANNOTATION','NK_like_no_T_evidence is an operational flag from shared innate genes; it includes possible myeloid cells. Not a validated NK census. Do not use as full-cell annotation or integration proof.')]
 table('figure_review',[dict(file=f'{P}_{name}',verdict=verdict,limitation=note) for name,verdict,note in images])
 save('technical_adaptations.json',dict(changes=[dict(item='manual archive',detail='Verified same official member universe; 24 existing small-file hashes identical. Prior failed download evidence retained.'),dict(item='QC resume receipt path',detail='Only triples/receipt.json changed to manual_input01/receipt.json. All scientific QC rules unchanged.'),dict(item='coarse terminal LayerData call',detail='Original positional LayerData(s,RNA,counts) reversed assay/layer under installed API. Read saved new-cohort object and verify with explicit assay=RNA, layer=counts. No normalization, PCA, graph, cluster or identity rerun; original exit=1 remains.'),dict(item='local process probe quoting',detail='One Python -c quote parsing error occurred before SSH was invoked. Replaced with file-based helper; scientific process unaffected.'),dict(item='Scrublet plot layout',detail='Retained original render; v2 moves legend below panels without changing data.'),dict(item='local R parse startup warning',detail='Windows locale warnings occurred during parse-only validation; real R execution used verified server 4.5.3. Finalizer synthetic matrix-to-sparse warning is expected.')],core_method_or_threshold_change=False))
 totals=json.loads((RUN/'reviewed_descriptive_totals.json').read_text());coverage=pd.read_csv(ROOT/'results/tables'/f'{P}_input_CD8_coverage_v2.csv')
 decision=dict(task=P,status='COMPLETE / INPUT PASS / PROVISIONAL CD8 FEASIBILITY SUPPORTED WITH LIMITATIONS',time=t.now(),input='PASS: all 12 linked libraries and 36 files verified',CD8_next_stage='WORTHWHILE: independent CD8 entry/state review, not automatic target discovery',clinical_inference='NOT_AUTHORIZED: clinical patient bridge, repeated/pooling semantics and processing/confounder metadata unresolved',new_stage_started=False,counts=totals,annotation='PROVISIONAL_FEASIBILITY_ONLY_NOT_ALPHA_BETA_CERTIFICATION',coronary_and_mouse='Not read or modified by task; no new full frozen-input hash audit claimed',all_task_processes_stopped=True,source_design_subjects=12,clinical_patient_id='NA_NOT_LINKED',technical_completion_receipt='remote/coarse_finalize01/receipt.json',prior_parent_coarse_exit=1,scientific_recompute_for_repair=False)
 save('controller_decision_v2.json',decision)
 sources={'schemaVersion':1,'items':[{'id':'new-cohort-cd8-coverage','title':'12例颈动脉补充队列：初步CD8覆盖','queries':[{'id':'completed-sample-coverage','source':{'label':'GSE253903实际QC与逐样本覆盖','files':[{'label':f'{P}_input_CD8_coverage_v2.csv'},{'label':f'{P}_CD8_review_flags_v2.csv'}],'metricDefinitions':[{'label':'初步CD8','definition':'固定QC及多基因粗识别后，预测singlet中共有14,367个初步T细胞，其中4,179个为初步CD8。'}],'filters':['数据集：GSE253903','12个GEO来源样本','基础QC通过且Scrublet未预测为doublet','固定T/CD8及竞争谱系规则'],'caveats':['两组都是颈动脉斑块患者；有症状和无症状不是疾病与健康对照。','4,179个初步CD8尚非确证的纯αβ CD8，其中1,108个带单基因γδ相关信号，需保留后续边界复核。','补表患者ID与批次尚未连接，本轮没有临床显著性检验。'],'evidenceFlow':[{'kind':'validation','title':'来源、计数与传输闭合','detail':'36个压缩成员通过完整性验证，12份矩阵均为有限非负整数；逐细胞至逐样本27项闭合检查通过。双细胞排除前CD8为4,195，排除后4,179。'},{'kind':'calculation','title':'覆盖集中度','detail':'最大来源样本841/4,179=20.12%，前三样本合计52.02%；12/12样本可见初步CD8，范围26–841。'}]},'columns':['sample','symptom','QC_cells','T_cells','CD8_cells'],'rows':[dict(sample=x.author_sample,symptom=x.symptom,QC_cells=int(x.basic_qc_keep),T_cells=int(x.provisional_T),CD8_cells=int(x.provisional_CD8)) for x in coverage.itertuples()]}]}]}
 save('inline_sources_completed.json',sources)
 print(json.dumps(decision,ensure_ascii=False,indent=2))

def seal():
 old=json.loads((BASE/'output_manifest_v1.json').read_text());closure=[]
 for e in old['entries']:
  p=ROOT/e['path'];good=p.stat().st_size==e['bytes'] and t.sha(p)==e['sha256'];closure.append(dict(path=e['path'],matches=good));assert good,e['path']
 save('prior_partial_package_preservation.json',closure)
 lock=json.loads((BASE/'method_input_lock_before_expression.json').read_text())
 assert t.sha(ROOT/'reports/tasks'/f'{P}_method_lock_v1.md')==lock['method_lock_sha256']
 assert all(t.sha(ROOT/e['path'])==e['sha256'] for e in lock['codes'])
 assert t.sha(ROOT/'AGENTS.md')==t.sha(RUN/'AGENTS.md.resume_start_snapshot')
 oldstatus=(RUN/'STATUS.md.resume_start_snapshot').read_text(encoding='utf-8');now=(ROOT/'STATUS.md').read_text(encoding='utf-8')
 assert now.endswith(oldstatus.split('# 项目状态\n',1)[1]),'Do not change old STATUS history'
 changes=[dict(file=n,before_sha256=t.sha(RUN/(n+'.resume_start_snapshot')),after_sha256=t.sha(ROOT/n),scope='AUTHORIZED_CURRENT_NAVIGATION_AND_NEW_STATUS_ENTRY') for n in ['PROJECT_CURRENT.md','STATUS.md']]
 save('administrative_change_receipt.json',changes)
 assert json.loads((RUN/'remote_completed_manifest.json').read_text())['all_task_processes_stopped']
 # Log before sealing so this task's execution stream is covered by the manifest.
 t.log('COMPLETION_SEALED',task=P,clinical_analysis=False,new_stage_started=False)
 paths=set(x for x in RUN.rglob('*') if x.is_file() and '__pycache__' not in x.parts)
 paths.update((ROOT/'results/tables').glob(f'{P}_*_v2.csv'))
 paths.update((ROOT/'results/figures').glob(f'{P}_*'))
 paths.add(ROOT/'reports'/f'{P}_controller_report_v2.md')
 for n in ['resume01.py','manual_input01.py','qc_resume01.py','finish01.py','coarse_finalize01.R','deliver_completed01.py']:paths.add(ROOT/'scripts/atlas'/('HUMAN_GSE253903_'+n))
 entries=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=t.sha(p)) for p in sorted(paths)]
 save('output_manifest_v2.json',dict(task=P,time=t.now(),entries=entries,prior_entries_unchanged=len(closure),remote_manifest='remote_completed_manifest.json',large_RDS_location='SERVER_ONLY',scientific_scope='Input, QC, provisional T/CD8 coverage only'))
 assert all((ROOT/e['path']).stat().st_size==e['bytes'] and t.sha(ROOT/e['path'])==e['sha256'] for e in entries)
 print('SEALED',len(entries),'local artifacts;',len(closure),'prior artifacts unchanged; SHA256',t.sha(RUN/'output_manifest_v2.json'))

if __name__=='__main__':
 import sys
 {'prepare':prepare,'seal':seal}[sys.argv[1]]()
