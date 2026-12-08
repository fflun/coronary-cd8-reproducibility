"""Independent key/numeric checks and final descriptive evidence package seal."""
from pathlib import Path
import pandas as pd,json,hashlib,datetime,os,csv
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01';T=RUN/'tables';IR=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1';OLD=IR.parent/'resume01';B=RUN/'logs/transport03/snapshot/body'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def hashfile(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def save(p,x):
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def prose(p,s):
 with p.open('x',encoding='utf-8') as f:f.write(s)
checks=[]
def ck(n,v,scope):checks.append(dict(check=n,pass_check=bool(v),scope=scope));assert v,n
pre=json.loads((RUN/'input_pre.json').read_text(encoding='utf-8'))
post=[]
for x in pre['inputs']:
 p=Path(x['path']);r=dict(path=str(p),bytes=p.stat().st_size,sha256=hashfile(p));ck('frozen_input:'+p.name,r['bytes']==x['bytes'] and r['sha256']==x['sha256'],'original53 inputs pre/post');post.append(r)
a=pd.read_csv(T/'cluster_literature_evidence_v2.csv');s=pd.read_csv(T/'cluster_state_summary.csv');can=pd.read_csv(IR/'summaries/canonical_cluster_summary.csv');pairs=pd.read_csv(IR/'pairs/same_cell_pair_descriptions.csv')
ck('A44_unique',len(a)==44 and not a.duplicated(['cluster','explanation']).any(),'11x4 evidence records')
ck('A11_total',len(s)==11 and s.n.sum()==16323,'frozen cluster counts')
for r in a.itertuples():
 for v in json.loads(r.canonical_quantitative):
  z=can[(can.cluster==r.cluster)&(can.gene==v['gene'])&(can.layer=='counts')].iloc[0]
  ck(f'Acanonical_C{r.cluster}_{r.explanation}_{v["gene"]}',v['n_detected']==z.n_detected and v['n_measured']==z.n_measured and abs(v['fraction']-z.detection_fraction)<1e-12,'Existing values rejoined; no recomputation')
 ga,gb=r.pair.split('+');p=pairs[(pairs.cluster==r.cluster)&(pairs.gene_a==ga)&(pairs.gene_b==gb)].iloc[0]
 ck(f'Apair_C{r.cluster}_{r.explanation}',r.pair_both==p.n_both_detected and r.pair_denominator==p.n_pair_measured and r.pair_n_total==p.n_total,'Technical both-detection denominator')
 ck(f'Apaper_C{r.cluster}_{r.explanation}',bool(r.paper_doi) and bool(r.paper_exact_anchors),'Explicit primary-paper anchors')
membership=pd.read_csv(IR/'tables/legacy_membership_crosswalk.csv')
ck('membership_fixed',membership.legacy_membership.value_counts().to_dict()=={'neither':15723,'supporting473':473,'candidate127':127},'Existing crosswalk only')
rec=json.loads((B/'body_receipt.json').read_text());pex=json.loads((B/'process_exit.json').read_text());before=json.loads((B.parent/'reference_pre.json').read_text());after=json.loads((B.parent/'reference_post.json').read_text())
ck('reference_once',rec['reference_reads']==1 and rec['project_reads']==0 and pex['exit']==0,'body read receipt and actual worker exit')
ck('reference_integrity',before==after and before['bytes']==257797783 and before['md5']=='524d9a554241f18ad3bb976c88c6a179','source hash pre/post')
ck('reference_valid',rec['validity'] is True and rec['n_cells']==10045 and rec['duplicate_barcodes']==0 and rec['missing_barcodes']==0,'actual Seurat validity')
md=pd.read_csv(B/'reference_public_metadata.csv',keep_default_na=False);labels=pd.read_csv(T/'reference_label_counts.csv');cov=pd.read_csv(T/'reference_label_source_coverage.csv')
ck('label_total',labels.n.sum()==10045 and len(labels)==7 and labels.n.max()==2000,'published body label counts not abundance estimate')
for field,g in cov.groupby('source_field'):ck('source_total_'+field,g.n.sum()==10045,'NA category included')
counts=pd.read_csv(B/'assay_layers.csv');rna=counts[(counts.assay=='RNA')&(counts.layer=='counts')].iloc[0]
ck('RNA_counts',rna.n_features==27407 and rna.n_cells==10045 and rna.counts_finite and rna.counts_nonnegative and rna.counts_integer,'nonempty counts; integrated empty counts NOT evaluated')
f=pd.read_csv(T/'reference_feature_coverage_v2.csv');rna=f[f.reference_assay=='RNA'].set_index('feature_set')
ck('coverage_v2',int(rna.loc['project_original_HVG','present_n'])==2920 and int(rna.loc['project_all_features','present_n'])==13504 and int(rna.loc['canonical93','present_n'])==93,'Explicit gene column; names only')
ck('programs12',sum(rna.index.str.startswith('program:'))==12,'original dictionary only')
ck('project_missing_remains',set(can.loc[~can.feature_present,'gene'])=={'CXCL13','TRAV1-2'},'reference feature presence does not fill project missing data')
rev=pd.read_csv(T/'reference_space_coverage.csv');ck('integrated_overlap',set(rev.loc[rev.reference_assay=='integrated','exact_shared_n'])=={766,631},'800 reference features vs full project/HVG')
src=pd.read_csv(T/'reference_source_study_audit.csv');ck('source_closure',len(src)==20 and src.n.sum()==10045 and src.loc[src.study_comparison_status=='UNKNOWN','n'].sum()==870,'17 knownGSE links,3 unresolvedGSE units; donor unverified')
ck('no_independent_claim',a.truly_independent_source.eq('NA_NOT_ESTABLISHED').all(),'literature analogy not independent project validation')
pd.DataFrame(checks).to_csv(T/'QC.csv',index=False)
save(RUN/'input_post.json',dict(time=now(),inputs=post,all_53_equal=True))
# Supplemental files were not all in initial freeze. Their observation time is not backdated.
extra={}
for x in json.loads((RUN/'A/input_reads.json').read_text()):extra[x['path']]=x
for group in ['reports/sources/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_v1','reports/sources/HUMAN-TPEX-METHOD-COMPARISON-01_v1']:
 for p in (ROOT/group).iterdir():
  if p.name in ['source_manifest.json','construction_README.md','construction_1-QC_CD8_atlas.Rmd','construction_3-Clustering_annotation.Rmd','carmonalab_ProjecTILs__README.md','PMC8137700.xml','PMC9729230.xml']:
   extra[str(p)]=dict(path=str(p),bytes=p.stat().st_size,sha256=hashfile(p),first_hash_time='seal-time supplemental observation; source snapshots also covered by source/frozen manifests')
for rel in ['AGENTS.md','reports/HUMAN-CD8-STATE-REFERENCE-01_controller_source_review_v1.md','reports/HUMAN-CD8-STATE-REFERENCE-01_transport_scope_note_v1.md']:
 p=ROOT/rel;extra[str(p)]=dict(path=str(p),bytes=p.stat().st_size,sha256=hashfile(p),first_hash_time='seal-time supplemental observation; not backdated')
for x in json.loads((RUN/'sources/extraction_input_hashes.json').read_text(encoding='utf-8')):extra[x['path']]=x
extra_post=[]
for x in extra.values():
 p=Path(x['path']);y=dict(path=str(p),bytes=p.stat().st_size,sha256=hashfile(p));assert y['sha256']==x['sha256'] and y['bytes']==x['bytes'];extra_post.append(y)
save(RUN/'supplemental_input_integrity.json',dict(observed_at=now(),pre_observations=list(extra.values()),post_observations=extra_post,limitation='Per-read hashes when captured; late supplemental observations explicitly marked, not historical pre-execution claims'))
lines=['| Cluster | n | 冻结背景/覆盖 | 证据层允许解释 |','|---|---:|---|---|']
for r in s.itertuples():lines.append(f'| {r.cluster} | {r.n} | {r.frozen_label} / {r.frozen_state} | {r.working_interpretation} |')
table='\n'.join(lines)
report=f'''# HUMAN-CD8-STATE-REFERENCE-01 中文综合证据报告

## 结论与边界

执行范围完成，等待Controller验收。11个冻结群的已验收93gene/8pairs/35原量支持异质naive/memory、激活、细胞毒及cycling/IFN覆盖解释；没有据此建立新的Tpex身份。Human16323/11/127/473、原annotation、原阈值和Mouse状态均未改变。

R1已取得并实际只读一次；技术可读与参考类别适用性分开。建议仅考虑未来另行授权的**参考依赖描述性投影**，不适合凭该参考单独认证ordinary activation与TPEX的特异区分；是否采纳由Controller决定。本轮没有query mapping。

## A：逐群与文献

权威44条表是`tables/cluster_literature_evidence_v2.csv`；原v1保留，v2仅直接嵌入原文DOI/精确锚。每行保留canonical原counts/data均值、检测分母、固定pair共检、既有程序median/IQR、单位范围及来源集中度。1023条canonical/HVG账将预选描述与历史positive-only marker证据分栏，不重做DE。

{table}

具体边界：C2的TCF7+PDCD1为134/2583，TCF7+TOX161/2583；此前旧背景文字“共现未取得”不再适用于新证据，但这些是技术共同检测，不解除unresolved。C4对应32/1747与21/1747，且1224/1747单位未知、68.06%来自GSE198750；不能将少数已知单位的范围推广为全群donor稳健。C6的IL7R+CCR7为881/1501，TCF7+PDCD1仅53/1501，普通naive/Tcm竞争不能被memory程序抹去。C8/10分别保持cycling/IFN覆盖，不作lineage重命名或一票排除。

### 三篇原文的可迁移内容与不能迁移的证据

- Liu2023：本地PDF p5/印刷1855、p6 Fig2、p26/e6及p27/e7。先在肿瘤多checkpoint-rich CD8 Tex父群内比较SPRY1/XAF1，再结合外部前体/terminal程序、推断轨迹及肿瘤验证证据。不能将这条肿瘤定义链当冠脉必要且充分门槛，推断轨迹也不等于真实命运追踪。[原文DOI](https://doi.org/10.1016/j.ccell.2023.09.011)
- Andreatta2021：PMC8137700 Par8-9/Fig1、Par21-29/Fig6-8。原参考是mouse TIL，明确区分naive-like、EM、early-activation、Tpex/Tex多基因组合；人示例是向mouse参考投影，不等于后来human v1的训练/类别验证。TCF7/GZMK均不足以独占目标解释。[原文DOI](https://doi.org/10.1038/s41467-021-23324-4)
- Cai2022：PMC9729230 Par10/Fig2、Par14/Fig3、Par16-18及Par21-22。HCV dextramer抗原特异、纵向和index-sorting蛋白/TCR使TPINT/TML解释具有本项目当前不具备的背景；其RNA仍与memory/activation交叠。PD1/CD127蛋白high/int/low不能变为RNA或CLR门槛。IFNG RNA、IFNγ ELISpot与ISG程序严格分开。[原文DOI](https://doi.org/10.1038/s41467-022-35281-7)

SPRY1不在当前93gene canonical，原值NOT_EVALUATED；但现成历史HVG positive-only表中C1有SPRY1记录，单列`SPRY1_historical_scope_note.csv`，不能把“当前未评价”误写成“完全无历史记录”，也不把它当新target证据。CXCL13/TRAV1-2是项目feature缺失NA，不是零。文献与重复RNA程序均不算本项目独立验证。既有ADT仅作为适用域/覆盖背景，未新增逐群蛋白效应。

## B：实际本体与来源

唯一发布为Figshare version1/file41414556，CC BY4.0已在本地live官方metadata核到。下载257797783bytes、MD5 `524d9a554241f18ad3bb976c88c6a179`、SHA256 `03516ffdb30b6a217cae28e7988be433169731b2e1169f610bbe12b8384aee99`。服务器metadata403在body下载前发生；本地同一官方URL下载1次成功后逐字节传至原隔离缓存，不换镜像。toy PASS复用，reference reader PID2018051 exit0、约1.196GB峰值RSS；project RDS reads=0，reference reads=1，pre/post相同。[官方发布](https://doi.org/10.6084/m9.figshare.23608308.v1)

实际Seurat版本槽4.1.3、validity TRUE、10045 unique cells；RNA和RNA_trimmed counts/data各27407×10045；integrated data/scale为800×10045，integrated counts 0×0是空层，不是测量到全零。非空RNA counts有限、非负、整数。存有PCA50维/UMAP2维及misc模型；没有测试投影。commands记录LogNormalize整合与scale，但逐来源RNA归一化细节不完整，不猜全部scale factor。

实际7标签：TEX2000、EM2000、CM2000、NaiveLike1646、TEMRA972、TPEX898、MAIT529。旧ProjecTILs README:90称11021，当前10045以实物为准。固定构建先保存v1_large，再每类下采样≤2000后保存v1；实物与此阶段相容但没有证明逐步二进制复现到该commit，保持UNKNOWN。标签频率不是肿瘤真实组成。

20个SampleLabel、15个作者Sample标签、7种Tissue值；不能称15独立donor。Cohort/Type/Sorted在对象inventory中存在，但本轮未导出值，不能写源对象缺失，也不因此重读。HNSCC原GEO标题证实PD1+ CD8 sorted，属于来源先验。17个GSM单位/9175cells经官方accession→GSE核查，无项目5个GSE同号；SRR renal关联到公开study/BioProject但无GSE闭合，另2个Breast单位541cells无GEO，共3单位870cells保留GSE范围UNKNOWN。所有donor/跨研究复用的无泄漏结论仍UNKNOWN；不是“已证无重叠”。34.6GB原collection archive未下载。

固定构建明确CD8 scGate prior及半监督整合，且保留G1S<.1、G2M<.1、IFN<.25，过滤了部分瞬时状态。实际没有独立activated-memory、Cycling、ISG类，因此将来获得TPEX标签也不能自动排除这些解释；OOD/reject不代表本项目没有目标。

## 名称覆盖及备选

权威覆盖为`reference_feature_coverage_v2.csv`。项目13777中13504在reference RNA，HVG3000中2920；reference RNA含93/93panel名称及全部12程序请求marker，但项目仍仅91/93存在。反向reference integrated800中766在完整project feature、631在原HVG；34项精确未匹配含生物/注释版本等可能原因，不能全部叫生物缺失。本轮未做alias转换；将来不得用仅3000HVG代替完整query输入，也不能以总体覆盖高证明TPEX鉴别力。

Xue仅`METADATA_ONLY_BACKUP_REVIEW`。作者入口列全CD8/HVG4k及独立Tex checkpoint；Tex矩阵链接复用了全CD8链接，父群及标签仍需核。全CD8与条件化Tex子模型不能互换。Nature返回3038bytes Client Challenge不是正文，方法/实际类别/模型版本及数据许可保持未核。GitHub页面列BSD-3-Clause只是软件许可，不等于数据许可；没有下载模型或切换参考。[作者下载](https://huarc.net/v2/download/)；[作者代码](https://github.com/WanluLiuLab/scAtlasVAE)。

## QC、实现修复与限制

{len(checks)}项当前技术检查通过（不是独立生物学证据数），53冻结输入pre/post相同。初版HVG覆盖误取order列已在v2按gene修复，原表保留且明确不得用于结论；A原值和其他已验收结果未重跑。metadata403、HTTP200反bot页面、GitHub限流、旧版本数据量不一致均保留。

额外输入的逐次hash和封存观察分开登记，不伪造事前时间。未知单位2611、来源集中、文献父群不同、缺独立功能/抗原证据、reference类别/来源先验、未校准与gene-ID缺口均是解释上限，不自动变成生物阴性。

无新项目score/DE/归一化/降维/聚类/annotation/ADT比较、无query projection、无疾病/Mouse/C1、无STATUS改写。两端下载不是重复：仅本地官方body下载一次，服务器只接收该已验文件。B完成后剩余工作只读侧表。

## 交付与停止

主表/证据路径见`semantic_manifest.csv`及`output_manifest.json`；全部脚本在项目`scripts/atlas/HUMAN_CD8_STATE_REFERENCE_01*`并登记hash。保留4张旧图的引用，不新画UMAP或重绘旧结果。未来计算只见`future_mapping_plan_DRAFT.md`，不是授权。

EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW

建议下一步指令：请统筹者验收本证据包及参考用途限制；本轮不启动mapping或身份升级。
'''
prose(RUN/'中文综合报告.md',report)
prose(RUN/'future_mapping_plan_DRAFT.md','''# 未来映射方案 DRAFT — NOT AUTHORIZED / NOT EXECUTED

## D0 当前已执行

固定11群的既有描述与原文对照；参考本体结构/名称/来源适用域审计。不是query映射或身份确认。

## D1 参考依赖投影（必须另行授权）

锁定本次MD5/SHA的v1参考及作者代码pin、可复现软件环境与作者固定参数；沿原参考空间，不为了分离目标重建embedding。先冻结完整query RNA feature名单与gene-ID/alias适配及冲突/一对多处理规则，再评估800 reference features中的34 exact缺项；不能看query预测后调整，也不能仅用3000query HVG替代完整输入。本轮没有实施alias修复。

每个输出并列原冻结群/参考依赖label、coverage、未匹配、NA/OOD/reject及缺失类别；不把reject当目标不存在，不默认将所有query强行指派到7类。保留普通naive/CM/EM与activation/cycling/ISG竞争描述；参考缺少后三类，不能以TPEX预测替代排除证据。明确TIL与冠脉domain gap，source-overlap UNKNOWN不得称独立验证。

## D2 高置信仅作为后续验证设计

需要query-blind/reference-only、适用于未见来源的验证设计；训练参考坐标上遮邻居只能算内部诊断，不是假装held-out source。来源/样本/供体关系未闭合先保留UNKNOWN；若确认重叠，另交Controller决定是否允许更换/去重参考，本稿不授权重建。预留NA、缺类、支持不足类、独立测试失败的拒判规则。

precision≥.80、每类≥2heldout sources及旧阈值grid只是项目候选操作标准，不是论文事实、当前校准结果或普遍质量保证；参考稀有类无法满足则应如实拒判，不调标准救回。confidence不是生物学概率，更不是当前细胞的high-confidence Tpex结论。不能以当前127成员优化阈值/选择模型。

## D3 功能确证（本任务外）

抗原特异性、蛋白/克隆/纵向与功能等需要独立设计和授权；不直接照搬肿瘤或HCV父群作为冠脉必要门槛。现有127/473、11群保持。Mouse及其他下游不自动开启。
''')
prose(RUN/'executor_evidence.md',f'''# HUMAN-CD8-STATE-REFERENCE-01 Executor Evidence

## Task / Execution status

HUMAN-CD8-STATE-REFERENCE-01；EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW。

## What was done / Inputs

完成11群×4竞争解释、93gene/HVG账、限定三篇原文对照；实际下载并一次读取固定reference。复用当前53项冻结输入及已验收侧表，追加读取账见input/supplemental integrity。project RDS读取0，不新增RNA/ADT结果。

## Outputs / Key results

- [中文综合报告]({(RUN/'中文综合报告.md').as_posix()})
- [44条权威证据表v2]({(T/'cluster_literature_evidence_v2.csv').as_posix()})
- [11群摘要]({(T/'cluster_state_summary.csv').as_posix()})
- [参考用途建议]({(T/'reference_suitability_decision.csv').as_posix()})
- [完整文件manifest]({(RUN/'output_manifest.json').as_posix()})
- [未来方案DRAFT，未执行]({(RUN/'future_mapping_plan_DRAFT.md').as_posix()})

reference10045cells/7labels/27407RNA genes；只有描述性投影的受限技术基础，不足以独立区分ordinary activation和TPEX。17GSM/9175cells有study链接无项目GSE同号；3单位870cells GSE未闭合，donor/复用关系UNKNOWN。Human16323/11/127/473不变。

## QC / Problems found / Changes from plan

{len(checks)}技术检查通过，53冻结输入保全；reference前后hash一致。server metadata403改为同官方URL本地下载并传输，独立recovery01读一次；toy不重跑。初版HVG列误读经显式gene修复，旧文件保留、v2为权威。未改变科学设计。参考未导出Cohort/Type/Sorted值保持范围限制；Xue方法页是challenge页，不伪称正文。细胞数文档11021与本体10045分开记录。

## Needs controller decision / Recommended next action

是否接受本包及参考各用途限制由Controller裁决；不申请自动执行映射、不升级身份、不启动Mouse。

建议下一步指令：请统筹者验收本证据包；执行者停在当前范围。
''')
sem=[('A_cluster_evidence','tables/cluster_literature_evidence_v2.csv','AUTHORITATIVE','44rows with direct DOI/anchors'),('A_summary','tables/cluster_state_summary.csv','AUTHORITATIVE','11clusters'),('A_history','tables/canonical_vs_hvg_evidence_ledger.csv','AUTHORITATIVE','1023ledger'),('B_body','logs/transport03/snapshot/body/body_receipt.json','AUTHORITATIVE','actual body read'),('B_coverage','tables/reference_feature_coverage_v2.csv','AUTHORITATIVE','correct gene column'),('B_provenance','tables/reference_training_provenance.csv','AUTHORITATIVE','pinned code vs body'),('B_overlap','tables/reference_project_overlap.csv','AUTHORITATIVE','unit limits'),('B_use','tables/reference_suitability_decision.csv','PROPOSED_ONLY','controller adjudication pending'),('backup','tables/backup_reference_suitability.csv','METADATA_ONLY','no body'),('old_feature_table','tables/reference_feature_coverage.csv','SUPERSEDED_IMPLEMENTATION_ERROR','HVG rows invalid; do not use'),('old_A','tables/cluster_literature_evidence.csv','SUPERSEDED_PRESENTATION','same44 numeric values; v2 anchors inline'),('report','中文综合报告.md','AUTHORITATIVE','Chinese comprehensive report'),('draft','future_mapping_plan_DRAFT.md','NOT_EXECUTED','not authorization')]
pd.DataFrame(sem,columns=['semantic_group','path','status','meaning']).to_csv(RUN/'semantic_manifest.csv',index=False)
save(RUN/'final_phase_status.json',dict(task='HUMAN-CD8-STATE-REFERENCE-01',status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',A='COMPLETE',B='BODY_AUDIT_COMPLETE_WITH_DOCUMENTED_LIMITATIONS',project_RDS_reads=0,reference_RDS_reads=1,query_mapping=False,new_project_scores=False,identity_upgraded=False,STATUS_modified=False,stop=True,time=now()))
save(RUN/'logs/final_execution_receipt.json',dict(pid=os.getpid(),time=now(),checks_passed=len(checks),frozen_input_count=53,report_written=True,seal_step='all assertions passed; awaiting process exit0 confirmation'))
items=[]
for p in sorted(list(RUN.rglob('*'))+list((ROOT/'scripts/atlas').glob('HUMAN_CD8_STATE_REFERENCE_01*.py'))+list((ROOT/'scripts/atlas').glob('HUMAN_CD8_STATE_REFERENCE_01*.R'))):
 if p.is_file() and p.name!='output_manifest.json':
  row=dict(path=str(p),bytes=p.stat().st_size,sha256=hashfile(p),semantic='execution source script' if 'scripts/atlas' in p.as_posix() else 'audit/evidence artifact')
  if p.suffix=='.csv':
   with p.open(encoding='utf-8-sig',newline='') as f:it=csv.reader(f);row['columns']=len(next(it));row['rows']=sum(1 for _ in it)
  items.append(row)
save(RUN/'output_manifest.json',dict(time=now(),artifacts=items,external_reference_input=dict(local_path=str(ROOT/'data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1/CD8T_human_ref_v1.rds'),remote_path='/home/data/t130627/coronary_Tcell/atlas/data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1/CD8T_human_ref_v1.rds',**before),manifest_self_hash='reported externally; no recursive self-hash'))
print(json.dumps(dict(status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',artifacts=len(items),checks=len(checks),manifest_sha256=hashfile(RUN/'output_manifest.json')),ensure_ascii=False))
