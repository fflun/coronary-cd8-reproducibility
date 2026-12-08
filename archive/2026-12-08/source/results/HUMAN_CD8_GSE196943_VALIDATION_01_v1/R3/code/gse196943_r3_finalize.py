from pathlib import Path
import json,hashlib,shutil,datetime
import pandas as pd,numpy as np
R=Path(__file__).resolve().parents[1];B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R3'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(n,x):(D/'receipts'/n).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
checks=[]
def ck(n,v):
 checks.append(dict(check=n,PASS=bool(v)));assert v,n
proc=json.loads((D/'remote_final_process_check.json').read_text(encoding='utf-8'))
ck('all_task_processes_exited',not any(x['task_process_still_running'] for x in proc['phases']))
for x in proc['phases']:ck('expected_exit_'+x['phase'],x['exit']['exit']==(1 if x['phase'] in ['merge','merge_v2'] else 0))
merge=json.loads((D/'remote/merge_v3/COMPLETE.json').read_text(encoding='utf-8'))
for k in ['all_original_rows_assigned_once','integer_nonnegative','barcodes_order_unchanged','full_UMI_exact_conservation','untouched_23848_rows_exact']:ck(k,merge[k])
ck('5_merges_only',merge['pairs']==5 and merge['genes_before']==23858 and merge['genes_after']==23853)
ck('source_SHA_preserved',merge['source_sha256']=='3135ce081fda8328cc0539b1b423082ac2dac19aaf3fa00ca252714728d1ba02')
cons=pd.read_csv(D/'tables/cell_conservation.csv');ck('21991_UMI_full_conservation',len(cons)==21991 and cons.full_UMI_before.equals(cons.full_UMI_after));ck('nFeature_unchanged',cons.nFeature_before.equals(cons.nFeature_after))
members=pd.read_csv(D/'tables/annotation_members.csv');ck('all9380_members_unique',len(members)==9380 and members.cell_key.is_unique);ck('retained8759',members.lineage_accepted.sum()==8759);ck('unresolved621',(~members.lineage_accepted).sum()==621)
patients=pd.read_csv(D/'tables/patient_pair_readiness.csv',keep_default_na=False);ck('12_patient_ledger',len(patients)==12);ck('patient_conservation',patients.lineage_retained.sum()==8759 and patients.broad_CD8.sum()==9380)
ck('no_AB_receipt_or_results',not (D/'receipts/AB_COMPLETE.json').exists() and not (D/'tables/frozen_AB_members.csv.gz').exists())
imp=pd.read_csv(D/'tables/marker_mapping_impact.csv');ck('definition25',imp[imp.family=='definition_25'].gene.nunique()==25);ck('score16',imp[imp.family=='actual_score_16'].gene.nunique()==16);ck('marker_not_merged',not imp.in_approved_merge.any())
for s in ['context','cd8']:
 cp=json.loads((D/'remote'/s/'COMPLETE.json').read_text(encoding='utf-8'));ck(s+'_no_AB_DE_GSEA',cp['AB_starts']==cp['edgeR_starts']==cp['GSEA_starts']==0)
 session=(D/'remote'/s/'sessionInfo.txt').read_text(encoding='utf-8');ck(s+'_same_Seurat', 'Seurat_5.5.1' in session and 'R version 4.5.3' in session)
ck('parameters_frozen',json.loads((D/'receipts/FROZEN_PARAMETERS.json').read_text(encoding='utf-8'))['all_equal'])
prot=[]
for parent in [B,B/'R1',B/'R2']:
 entries=json.loads((parent/'MANIFEST.json').read_text(encoding='utf-8'))
 for x in entries:ck(str(parent.relative_to(B))+'/'+x['path'],sha(parent/x['path'])==x['sha256'])
 prot.append(dict(phase=str(parent.relative_to(B)),files=len(entries),all_unchanged=True))
save('FINAL_QA.json',dict(status='PASS',checks=len(checks),same_executor_not_external_audit=True,checks_detail=checks,prior_phases=prot))
pd.DataFrame(checks).to_csv(D/'tables/QA_checks.csv',index=False,encoding='utf-8-sig')
report='''# GSE196943 R3 结果：五对名称修正通过，谱系分层完成；严格入口与参照尚未冻结

**本轮计算和证据交付完成。** 技术修复成功，不等于正式IFN验证成功。保留明确T/CD8谱系支持8759细胞，并将621个局部未决细胞单列；严格常规非MAIT/γδ入口及跨患者可比记忆参照未冻结，故真实AB、edgeR、GSEA均未启动。配对患者数为NA，不是0，也不是已证明最多1。

## 已验证：限定五对合并

HGNC缓存来自既有`HUMAN_CD8_REFERENCE_MAP_01_v1/run01/sources/hgnc_complete_set.json`；实际SHA、缓存时间及每条官方记录修改日期见[来源回执](../receipts/NAME_PROVENANCE.json)和[合并清单](../tables/accepted_pairs.csv)。缓存无内嵌发布日，未冒称最新HGNC版本。本轮按已授权固定缓存核验，不更新参考。

|历史名→现名|HGNC ID|原全26352列历史名UMI|现名UMI|同细胞两行非零重叠|
|---|---|---:|---:|---:|
|GNB2L1→RACK1|4399|73256|118225|0|
|ATP5E→ATP5F1E|838|42888|72467|0|
|ATP5L→ATP5MG|14247|26343|32634|0|
|FYB→FYB1|4036|10637|31386|0|
|GLTSCR2→NOP53|4333|17510|39200|0|

每对为官方唯一prev_symbol同HGNC身份。当前正式符号优先，不能因为也是另一基因alias而改配。计数验证使用原始GEO矩阵全26352列：两行物理位置不同、各自有正计数、内容不相同、没有同一细胞重复非零计数；精确入选列的十行逐项复现源矩阵。患者互斥仅为支持，身份与重复计数证据另有核查。原源全文件SHA仍为`3135ce081fda8328cc0539b1b423082ac2dac19aaf3fa00ca252714728d1ba02`。

隔离矩阵23858→23853行。每个原行恰好分配一次；21991个细胞的UMI、条码顺序、检测特征数均完全不变；其余23848行逐项一致，整数非负。检测特征数未下降是五对同细胞非零不重叠的结果，不是重新QC。新矩阵仅存R3服务器目录，原counts和R2矩阵未覆盖。

[全特征账本](../tables/final_full_feature_ledger.csv)列原行号/名、HGNC ID/现名、候选身份/冲突、动作、原→新行追踪。其他别名、撤销/拆分或未决条目仅记账并原样保留，未扩大合并名单。原矩阵仅符号，没有每原行稳定ID；HGNC给出的稳定ID是映射证据，不是假称源矩阵本来提供。25个定义基因、16个实际评分基因及全部现用谱系/记忆panel均不在五对中，名称、计数和全基因UMI归一化分母不变，见[影响表](../tables/marker_mapping_impact.csv)。

## 已验证：固定参数重注释及前后比较

复用R2实际服务器有效环境与合成回执；仅新增整数行合并/MatrixMarket接口合成检查。R4.5.3/Seurat5.5.1、21991上下文/9380宽CD8、患者范围、LogNormalize1e4、HVG vst及3000/2500数量、PCA30、SNN k20、Louvain主res0.4、同图敏感性0.2/0.6、seed20261019均不变。未开Harmony、双细胞重算、分类器或IFN身份筛选。

|范围|R2群数→R3群数|重新计算HVG的同名交集|marker归一化逐细胞差异|
|---|---:|---:|---:|
|上下文21991|15→16|2990/3000|0|
|宽CD8 9380|13→13|2490/2500|0|

HVG名单实际重新计算，未固定旧名单。完整[群成员转移](../tables/cd8_cluster_transition.csv)、[患者组成](../tables/cd8_patient_composition.csv)、[前后图](../figures/cd8_before_after.png)和[参数回执](../receipts/FROZEN_PARAMETERS.json)可复核。患者分离仍存在；不能据此断言全是技术或全是生物学，也不能说五对修正解释全部问题。群号和UMAP坐标无需对应，混合程度不是验收标准。其他发现未自动扩成合并或整合分析。

## 已验证的分层结论与局部待验证项

[逐群判读](../tables/layered_cluster_review.csv)结合发表宽标签、T/CD8/CD4多marker、描述性cluster marker、谱系混合、非经典T疑点及患者组成；单患者集中不是剔除理由，单marker或独立成群也不是充分身份依据。

- **8759细胞所在9群保留T/CD8谱系支持**：R3群0/1/2/3/4/5/6/7/9。0/2/4/5/6/7/9共6029支持较强；1/3共2730为T明确、CD8支持较弱但仍相容，结合作者宽CD8、CD8A/B、相对CD4及较浅检测保留，并记录较低置信度。未因A/B单患者占优直接排除。此为谱系层面的明确保留集，不冒称每个细胞已证明严格非MAIT/γδ。
- **局部621单列**：群8的482为低T/CD8、mt富集但有记忆信号；群10的69为T/髓系混合转录；群11/12的70为T/B混合转录。既不直接判非T，也不称已证实doublet，不改QC门。
- **非经典T疑点逐细胞定位**：保留集153个TRDC+TRGC联合检出，33个SLC4A10+KLRB1/ZBTB16联合检出，14个TRAV1-2+SLC4A10/ZBTB16联合检出；三类并集188，计数可重叠。见[逐患者/群表](../tables/nonclassical_mixed_flags_patient_cluster.csv)及[完整成员表](../tables/annotation_members.csv)。这些是待判读证据，不是自动纯化阈值；TRGC2、KLRB1单独表达或零表达不用于排除身份。其余无旗标细胞也不因此被证明绝对非经典T阴性。

## 为什么尚未运行AB：具体参照问题

已检查多个群和各患者，**并不要求所有患者都进入同一个cluster**。群0/1/2/3共5748具有不同程度GZMK/IL7R记忆-效应程序，不能因此整群改称naive/Tcm；多数LEF1/CCR7/SELL协同弱，部分伴明显细胞毒程序。群5的693（全D）有LEF1/CCR7/SELL/MAL与低终末程序，但GZMK71.1%、异质记忆状态及MAIT上下文疑点尚在；其D单患者属性本身不是拒绝理由，也不构成其他患者没有记忆细胞的证据。

群8虽TCF7/LEF1/CCR7/IL7R信号更成组，CD3D/E/TRAC仅24.9/32.6/33.0%、CD8A/B18.0/8.9%，群内CD8身份尚不可靠；群11/12的记忆信号又伴明确多B marker，不能拿来凑参照。固定res0.2/0.6仍保留这些主要限制，没有据更有利结果换分辨率。详见[患者×群证据](../tables/reference_evidence_patient_cluster.csv)、[res0.2](../tables/reference_evidence_resolution02.csv)、[res0.6](../tables/reference_evidence_resolution06.csv)。这些是描述性证据，不是新设marker百分比阈值。

因此当前不能可靠列出严格常规CD8完整入口和跨患者可比naive/Tcm样背景的具体成员。已明确谱系部分照常保留，局部疑点和记忆参照分别记录；没有把全部细胞打成未知。**AB入口/参照未冻结→未评分→配对数NA**，而非已运行后未达5/10。原最低候选5、参照10、配对6、df≥5不变。

[逐患者准备/配对表](../tables/patient_pair_readiness.csv)提供每患者宽CD8、保留谱系、置信度、混合/低谱系、记忆-效应程序、非经典旗标的真实数量。A/B/C/U、正式参照数、可用配对数保留NA并写明原因；H/I是来源无注释，不当作生物学排除。26352列[总账本](../tables/all_original_cells_R3_ledger.csv)继续保全32歧义键、H/I、血液及原548个Wirka共享表达标识。

原AB函数及全入口cell-weighted ddof1基线、患者全入口type7分位数已备好；R3脚本有入口与参照双锁，未调用真实评分。不会在记忆子集重标定、为凑配对扩参照、替换状态或降低门槛。真实edgeR/GSEA均0。

## 来源、代码与执行限制

名称索引/唯一身份审核复用既有names/name_review实现；**整数counts合并为本轮新增适配，原代码只有重命名**。[适配说明及技术日志](CODE_ADAPTATION.md)、[聚类代码差异](CLUSTER_CODE.diff)保留。marker使用既有项目面板，并核对[人T细胞单细胞图谱](https://www.nature.com/articles/s41467-019-12464-3)、[人记忆T细胞CCR7研究](https://www.nature.com/articles/35005534)、[跨年龄人免疫单细胞/TCR研究](https://www.nature.com/articles/s41590-024-02059-6)的公开出版商检索内容；直接正文访问遇出版商跳转，未声称全文读取。RNA程序与文献背景不能证明真实抗原经历、Tcm功能、干性或Tpex。

合并69.9秒；context和CD8运行时间、峰值见各RESOURCE_EXIT。顺序主计算、独立marker摘要2worker×1线程，总2CPU/16GiB预算；子进程峰值不冒称并发总RSS。首次解析引号遗漏、第二次回执evidence字段冲突均为普通技术错误，保留失败目录并定向修复；只有merge_v3成功生成合并矩阵，未重复成功科学计算。所有连接首次成功，无网络重试或绕路。原阶段193件、R1 282件、R2 273件共748件SHA保持；行政文件前后另记。核验为同一执行者算术/来源核对，非外部独立审计或专家签审。

## 本轮终态与建议下一步（计划，未实施）

**FIVE_PAIR_CORRECTION_PASS / FIXED_REANNOTATION_COMPLETE / LINEAGE_PARTIALLY_RESOLVED / STRICT_ENTRY_AND_REFERENCE_NOT_FROZEN / AB_NOT_STARTED / STOPPED。**

建议下一步进行什么：复核已定位188个非经典T联合旗标、621个局部谱系未决以及群0/1/2/3/5/8的具体记忆参照成员；优先使用可精确接合的作者细分注释/已有TCR信息或审定的有界注释方法。上述范围已具体化，不能仅凭文献自动指定本队列细胞身份。若需扩大名称合并名单、重新整合、换分类器或改参照定义，须另作targeted revision；本轮未自动启动。明确谱系8759和所有已有证据继续复用，不重跑已完成五对修正。
'''
(D/'reports/RESULTS.md').write_text(report,encoding='utf-8')
(D/'README.md').write_text('# GSE196943 R3\n\n五对修正与固定重注释完成；保留8759谱系支持，621局部未决；严格入口/参照未冻结，真实AB/DE/GSEA=0。\n\n[结果](reports/RESULTS.md) · [逐患者准备](tables/patient_pair_readiness.csv) · [逐群分层](tables/layered_cluster_review.csv) · [全特征账本](tables/final_full_feature_ledger.csv)\n',encoding='utf-8')
save('COMPLETE.json',dict(time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='CORRECTION_PASS_REANNOTATION_COMPLETE_LINEAGE_PARTIAL_REFERENCE_UNRESOLVED_STOPPED',genes=23853,context_cells=21991,CD8_candidate_cells=9380,lineage_retained=8759,higher_confidence=6029,lower_confidence=2730,local_unresolved=621,nonclassical_joint_flag_union=188,AB_runs=0,edgeR_runs=0,GSEA_runs=0,paired_patients=None,all_task_processes_exited=True,QA_checks=len(checks),previous_artifacts_unchanged=748))
note=f'''## 当前完成：2026-10-19 HUMAN-CD8-GSE196943-VALIDATION-01 R3\n\n- 已执行用户“开始下发任务执行”授权：五对官方唯一同HGNC历史/现名修正通过。原全26352列身份/重复计数核查、隔离整数合并和21991细胞UMI守恒PASS；23858→23853行，其余23848行逐项一致，条码/nFeature不变，25定义/16评分/谱系记忆marker不变。\n- 固定R2参数完成上下文16群与CD8候选13群重注释，HVG重新计算，不开Harmony/分类器/doublet。保留8759细胞所在群的T/CD8谱系支持（6029较强、2730较弱但相容），621局部未决（482低谱系记忆信号、69 T/髓系、70 T/B）；未全局否决。\n- 待验证：保留集188个非经典T联合旗标及跨患者可比naive/Tcm参照成员；群0/1/2/3/5等记忆-效应证据分别保全，D单患者群不被当作总配对上限。严格常规入口/参照未冻结，真实AB/DE/GSEA=0，正式配对NA，原5/10/6及df5不变。\n- {len(checks)}项核验PASS；原阶段/R1/R2共748件SHA保持。5个服务器阶段均退出（merge/merge_v2技术失败日志保留，merge_v3/context/cd8成功），无剩余进程。本轮终态CORRECTION_PASS / REANNOTATION_COMPLETE / LINEAGE_PARTIAL / REFERENCE_UNRESOLVED / STOPPED。\n- [R3结果](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R3/reports/RESULTS.md) · [逐患者准备](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R3/tables/patient_pair_readiness.csv) · [分层判读](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R3/tables/layered_cluster_review.csv)。建议下一步仅对已定位非经典T/局部谱系及记忆参照补充可靠注释证据或审定targeted revision，不重复五对修正、不直接启动IFN。GSE234077仍WAITING_AUTHOR_METADATA。\n\n'''
changes=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=R/name;old=p.read_bytes();(D/'administrative_before'/('before_final_'+name)).write_bytes(old);new=note+old.decode('utf-8-sig') if name.startswith('PROJECT') else old.decode('utf-8-sig')+'\n'+note;p.write_text(new,encoding='utf-8');changes.append(dict(path=name,before=hashlib.sha256(old).hexdigest(),after=sha(p),kind='Administrative update; scientific frozen evidence unchanged'))
save('ADMINISTRATIVE_FINAL.json',changes)
for p in (R/'scripts').glob('gse196943_r3_*'):
 if p.is_file():shutil.copy2(p,D/'code'/p.name)
save('VISUAL_QA.json',dict(reviewed=['figures/cd8_before_after.png','figures/cd8_marker_dotplot.png','figures/layered_marker_evidence.png'],meaning='Layout and multi-marker evidence review, not external biological validation'))
manifest=[dict(path=str(p.relative_to(D)),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(D.rglob('*')) if p.is_file() and p.name!='MANIFEST.json'];(D/'MANIFEST.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8');ck('R3_manifest_roundtrip',all(sha(D/x['path'])==x['sha256'] for x in manifest))
print(json.dumps(dict(finalized=True,artifacts=len(manifest),checks=len(checks)-1,lineage=8759,unresolved=621,AB=0)))
