"""Final evidence closeout only after actual mapping, local summaries and visual QA."""
from pathlib import Path
import json,hashlib,csv,datetime
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
csv.field_size_limit(16*1024*1024)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
if __name__=='__main__':
 assert json.loads((RUN/'mapping/sealed.json').read_text())['status']=='M1_COMPLETE'
 assert json.loads((RUN/'logs/actual_science_exit.json').read_text())['exit']==0
 visual=json.loads((RUN/'figures/visual_QA.json').read_text());assert visual['status']=='PASS'
 delivery=json.loads((RUN/'logs/delivery_qc.json').read_text());assert delivery['all_checks_passed']
 assert not (RUN/'final_phase_status.json').exists()
 m2=json.loads((RUN/'logs/m2_summary.json').read_text());assert m2['mapping_n']==16323
 checks=[]
 freeze=json.loads((ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_resume01_freeze_v1.json').read_text(encoding='utf-8'))
 for x in freeze['inputs']:
  p=Path(x['path']);h=sha(p);checks.append(dict(path=str(p),expected_sha256=x['sha256'],sha256=h,bytes=p.stat().st_size,unchanged=h==x['sha256'] and p.stat().st_size==x['bytes']))
 assert all(x['unchanged'] for x in checks)
 (RUN/'input_post_current_authority.json').write_text(json.dumps({'inputs':checks,'administrative_changes':'Only explicitly frozen AGENTS/STATUS changes between historic freezes; no Executor STATUS writes','utc':datetime.datetime.now(datetime.timezone.utc).isoformat()},ensure_ascii=False,indent=2),encoding='utf-8')
 src=json.loads((RUN/'input/source_post.json').read_text());assert src['unchanged']
 cells=pd.read_csv(RUN/'tables/cell_reference_predictions.csv',keep_default_na=False)
 cluster=pd.read_csv(RUN/'tables/cluster_label_summary.csv',keep_default_na=False)
 roles=pd.read_csv(RUN/'tables/legacy_membership_mapping.csv',keep_default_na=False)
 labels=cells.author_label.value_counts().to_dict();tpex=[l for l in labels if 'TPEX' in l.upper()]
 lines=['# HUMAN-CD8-REFERENCE-MAP-01 执行证据报告','', 'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW','', '## 实际结果','',f'完整16,323个人体CD8细胞共同映射至固定10,045-cell人体CD8 TIL reference。原11群及127 candidate / 473 supporting / 15,723 neither保持不变。作者标签分布：{json.dumps(labels,ensure_ascii=False)}。', '',f'作者NA={m2["NA_n"]}；top-support平票={m2["tie_n"]}；未知working-unit细胞={m2["unknown_unit_cells"]}。所有汇总同时提供全输入与可分配者分母，不删除NA或将未知单位称作donor。','', '## 逐群参考分类与竞争解释','']
 for group,g in cluster.groupby('group'):
  g=g.sort_values('n',ascending=False);lines.append(f'- Cluster {group}，n={g.total_input_n.iloc[0]}：最高占比参考类{g.author_label.iloc[0]}，{g.n.iloc[0]} cells（全群{g.proportion_all.iloc[0]:.1%}）。这是描述性组成，不是整群注释替换。')
 lines+=['','C2/C4仍保留unresolved；C6的普通naive/Tcm解释、C7的cytotoxic边界及C8/C10的cycling/IFN覆盖不因映射而改变。原11群解释和44条对照证据仍为既有背景；逐群合并解释见competing_interpretation_by_cluster.csv。','','## 原冻结名单的去向','']
 for key,g in roles.groupby('group'):
  lines.append(f'- {key}（n={g.total_input_n.iloc[0]}）：'+ '；'.join(f'{r.author_label}={r.n}' for r in g.itertuples())+'。')
 lines+=['','## 表达支持与限制','','20个预设marker仅从已验收canonical侧表重分组描述counts>0比例及原normalized data均值/中位数；没有重新评分、DE、pseudobulk或新增marker。分母及可测数见expression_support_descriptive.csv。已有选择特征相关表达不构成新的独立验证。','','参考来自CD8 TIL而非冠脉；7类不含独立activated-memory/cycling/ISG类别，存在参考构建筛选先验及域差异。来源/donor独立性尚未确证。作者confidence是近邻支持，不是经过校准的身份概率；OOD=NOT_CALIBRATED。TPEX样标签如出现仅为reference-dependent working label，不是confirmed Tpex、新candidate或127名单替换。','','## 输入、环境与实现QC','','两源RDS仅各读取一次，source前后hash一致；13唯一同基因名称适配只在副本发生，13,777×16,323 counts/data数值hash和行总量保持；共同参考features779/800。名称及实现参数在真实预测前锁定。','','原生DCF与版本fixture通过；固定ProjecTILs commit1159e1778820180fd0233bbfc0d7f296e35bd25f，seed20260911、50PC、ncores1及原STACAS/分类参数保持。一般/tie/low-support作者与hook均真实成功且RNG/标签/conf/NA等价；small-query作者原有同错保留。50PC合成projection通过后才读取真实对象。实际worker退出/资源、projection分支和warning见logs及版本阶段记录。','','## 实现修订和保留的失败','','此前在线依赖下载、Windows路径、DCF空header和R版本字符串比较错误全部保留，按逐次冻结附录定向修复。没有修改科学规则、下载新数据、重筛候选或重启已完成科学步骤。源数据读入后保存新run checkpoint，原对象不覆盖。安装私有化且共享环境未被本任务升级。','','## 图表、证据与下一步','','静态PNG/PDF及实际视觉QA见figures/；逐细胞标签、同次支持/邻居索引距离、各层级分布与诊断见mapping/和tables/。脚本及环境/输入/输出hash见对应manifest。正式科学结果与环境/合成测试严格区分。','','建议下一步指令：请统筹者验收本参考依赖描述性证据包，不据此自动升级身份或授权下一阶段。']
 # Explicitly disclose the actual failed first classifier call and bounded recovery.
 old='没有修改科学规则、下载新数据、重筛候选或重启已完成科学步骤。'
 lines=[line.replace(old,'没有修改科学规则、下载新数据或重筛候选；投影未重跑，但分类器按CLASS-EXPORT-IR1授权固定seed恢复调用一次，详见下节。') for line in lines]
 lines+=['','## CLASS-EXPORT-IR1 实际调用与恢复历史（不可省略）','',
 'Canonical query RDS与reference RDS在实际原worker中各readRDS一次。原worker PID2478280完成一次完整query projection，随后首次classifier及hook已经实际调用；在保存分类输出前，names属性差异使strict identical NA断言失败，原worker exit1和日志永久保留。不能写成首次分类未执行，也不能声称整个任务只调用一次分类器。',
 '经冻结CLASS-EXPORT-IR1附录授权，恢复worker PID2502359仅额外读取projected checkpoint一次；source query/ref没有额外读取，未重跑projection。固定seed20260911及原参数恢复调用classifier/hook一次；先保存raw checkpoint再核验。实际13项顺序、名称和值检查全部通过，原严格NA identical仍为FALSE而NA值失配为0，确认是names-only断言问题。query PCA/UMAP和reference UMAP重新导出的CSV字节hash与原输出一致。',
 '恢复真实exit0，UTC 2026-09-11T09:53:58.914746+00:00，进程树RSS峰值2473865216 bytes；原parent exit1没有被改成exit0。恢复证据位于env_ir2/resume01/logs/class_export_ir1_collect01/attempt1/snapshot/class_export_ir1/，包括preflight/names_vs_values_check.json、coordinate_check.json、read_receipt.json、classification_receipt.json与logs/pipeline_exit.json。',
 '', '## 交付QC与解释边界','',
 f'当前权威resume01 freeze的{len(checks)}个输入在本地post核对hash与bytes均一致；服务器两源RDS前后hash保全复用已收件实际回执，不为封包再次SSH。M2与图件底表hash未改变。22项本地交付检查仅是工程/闭合检查，不是独立科学证据数量；Controller独立验收结果不计入Executor自算检查。',
 '参考TPEX工作标签18个均在neither，不回收为新candidate；原127映射为NaiveLike13、CM89、EM24、TEX1，TPEX0。原473映射为NaiveLike49、CM358、EM63、TEMRA3。127中零参考TPEX不能单独排除目标身份，18个参考TPEX也不能单独认证身份。',
 '9张正式图的路由为figures/figure_manifest_v2.json；02/07采用_v2，其余7张沿用原图，原版02/07仍保留。02仅修改百分比显示精度；07仅修图例布局并保留NA空行。NA标签n=0的空行不是基因表达零；参考TPEX n=18、MAIT n=3，稀少细胞的平均表达须谨慎解读。',
 '所有正式PNG已实际看图；PDF由同一Matplotlib画布导出并检查文件签名/结尾，未另外栅格化逐页检查。不声称已做正式色觉模拟；固定参考配色保留，提供直接标签及精确底表。图例/来源/版本/分母见figures/figure_legends.md。',
 '0新增DE/程序评分/疾病比较/人鼠或Mouse分析，127/473和旧11群注释未改变，STATUS.md未写入。后续工作未授权。','',
 '## 交付入口','',
 f'- 绝对目录：{RUN}',
 '- required_artifact_manifest.json：每项必需交付与证据依据；output_manifest.json：本run全部产物及保留的历史失败hash；script_manifest.json：项目脚本绝对路径/hash。',
 '- input_post_current_authority.json：246权威输入post；logs/delivery_qc.json：本地闭合；final_phase_status.json：执行者终态。',
 '', '建议下一步指令：请统筹者验收完整证据包；不据此自动升级身份或启动下一阶段。']
 (RUN/'executor_evidence_report_zh.md').write_text('\n'.join(lines),encoding='utf-8')
 mandatory=['mapping/sealed.json','mapping/author_predictions.csv','mapping/class_support.csv','mapping/nn_toref_indices.csv','mapping/nn_toref_distances.csv','mapping/nn_self_indices.csv','mapping/nn_self_distances.csv','mapping/query_pca.csv','mapping/query_umap.csv','input/source_pre.json','input/source_post.json','input/adaptation_integrity.json','implementation_and_input_lock.json','tables/cell_reference_predictions.csv','tables/cluster_label_summary.csv','tables/cohort_unit_label_summary.csv','tables/legacy_membership_mapping.csv','tables/prediction_diagnostics.csv','tables/expression_support_descriptive.csv','tables/competing_interpretation_by_cluster.csv','figures/figure_manifest.json','figures/visual_QA.json','logs/actual_science_exit.json','executor_evidence_report_zh.md']
 recovery='env_ir2/resume01/logs/class_export_ir1_collect01/attempt1/snapshot/class_export_ir1/'
 mandatory+=['input_post_current_authority.json','input/query_barcode_order_lock.csv','input/query_read_receipt.json','input/read_receipt.json','input/genes4integration.csv','preflight/sessionInfo.txt','preflight/environment.csv','preflight/gene_name_adaptation_lock.csv','preflight/gene_name_adaptation_lock.json','preflight/full_feature_names_lock.csv','preflight/toy_equivalence.csv','preflight/toy_pass.json','preflight/author_cellstate_predict.R','preflight/hooked_cellstate_predict.R','mapping/support_semantics.json','mapping/reference_umap.csv','figures/figure_manifest_v2.json','figures/figure_legends.md','figures/figure_revision01_receipt.json','logs/delivery_qc.json']
 mandatory += [recovery+'preflight/'+n for n in ['names_vs_values_check.json','coordinate_check.json','read_receipt.json','classification_receipt.json','export_fixture_pass.json','export_fixture.json','implementation_lock.json','remote_checkpoint_manifest.json']]
 mandatory += [recovery+'logs/'+n for n in ['pipeline_exit.json','pipeline_start.json','pipeline_stdout.log','pipeline_stderr.log','resource_samples.jsonl']]
 for row in json.loads((RUN/'figures/figure_manifest_v2.json').read_text()):
  mandatory.extend('figures/'+row['name']+'.'+ext for ext in ['png','pdf'])
 assert len(mandatory)==len(set(mandatory)) and all((RUN/n).exists() for n in mandatory)
 def basis(n):
  if n.startswith('tables/'):return 'logs/m2_summary.json; logs/delivery_qc.json; original script validation. No new M2 run.'
  if n.startswith('figures/'):return 'figures/visual_QA.json; figures/figure_revision01_receipt.json; active v2 routing; PDF visual limitation explicit.'
  if 'names_vs_values' in n or n.startswith('mapping/'):return recovery+'preflight/names_vs_values_check.json; mapping/sealed.json; same author-call export checks.'
  if n.startswith('input') or 'adaptation' in n:return 'input_post_current_authority.json; input/source_post.json; input/adaptation_integrity.json; barcode closure in delivery_qc.'
  return 'Frozen-scope execution provenance; actual recovery exit0, preserved parent exit1; not a biological validation claim.'
 (RUN/'required_artifact_manifest.json').write_text(json.dumps([{'required_artifact':n,'path':n,'sha256':sha(RUN/n),'evidence_basis':basis(n),'status':'DELIVERED_WITH_STATED_VALIDATION_SCOPE'} for n in mandatory],indent=2))
 script_files=sorted((ROOT/'scripts/atlas').glob('HUMAN_CD8_REFERENCE_MAP_01*'))
 (RUN/'script_manifest.json').write_text(json.dumps([{'path':str(p),'sha256':sha(p)} for p in script_files if p.is_file()],indent=2))
 files=[{'path':p.relative_to(RUN).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(RUN.rglob('*')) if p.is_file() and p!=RUN/'output_manifest.json']
 (RUN/'output_manifest.json').write_text(json.dumps({'files':files,'self_hash_external':True,'scope':'Includes preserved engineering failures distinctly from final science'},indent=2))
 # Terminal completion is written only after the evidence, checks and manifest exist.
 (RUN/'final_phase_status.json').write_text(json.dumps({'status':'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW','science_completed':True,'identity_upgraded':False,'STATUS_modified':False,'source_unchanged':True,'current_authority_inputs_unchanged':len(checks),'primary_worker_exit':1,'recovery_worker_exit':0,'source_query_RDS_reads':1,'source_reference_RDS_reads':1,'recovery_projected_checkpoint_reads':1,'original_classifier_calls':1,'recovery_classifier_calls':1,'next_stage_authorized':False,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat()},indent=2))
 terminal=RUN/'final_phase_status.json';files.append({'path':terminal.name,'bytes':terminal.stat().st_size,'sha256':sha(terminal)})
 (RUN/'output_manifest.json').write_text(json.dumps({'files':files,'self_hash_external':True,'scope':'All run files except output_manifest itself; old engineering failures retained; final terminal phase included'},indent=2))
 print(json.dumps({'files':len(files),'manifest_sha256':sha(RUN/'output_manifest.json'),'status':'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW'}))
