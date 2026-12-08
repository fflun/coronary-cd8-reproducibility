"""Read-only evidence clarification. Preserve v1; publish corrected v2; no models."""
from pathlib import Path
import csv,json,hashlib,shutil,collections,datetime
R=Path(__file__).resolve().parents[1]
V1=R/'reports/audit/HUMAN_CD8_PROJECT_AUDIT_20261018_v1'
V2=R/'reports/audit/HUMAN_CD8_PROJECT_AUDIT_20261018_v2'
assert not V2.exists()
shutil.copytree(V1,V2)
sources={}
def read(path):
 p=R/path;sources[path]=hashlib.sha256(p.read_bytes()).hexdigest()
 return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def write(path,rows):
 with path.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def put(path,text):path.write_text(text,encoding='utf-8')
clinical=read('results/HUMAN_GSE314596_CLINICAL_01_v1/inputs/clinical.csv')
author=read('results/HUMAN_GSE314596_CLINICAL_01_v1/inputs/author_clinical.csv')
frozen=[x for x in clinical if x['in_frozen_CD8']=='True']
assert len(author)==28 and len({x['Label'] for x in author})==28
assert len(frozen)==26 and len({x['Label'] for x in frozen})==26
am={x['Seurat sampleID']:x for x in author}
for x in frozen:
 for col in ['Label','HF etiology']:assert x[col]==am[x['Seurat sampleID']][col]
changed=[x for x in frozen if x['HF_changed_from_legacy']=='True']
assert [x['Seurat sampleID'] for x in changed]==['sample26']
bylabel={x['Label']:x for x in frozen}
coverage=[]
for branch in ['TR_Tcm','TR_naive','TR_CCR7']:
 rows=read(f'results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/tables/{branch}_library_QC.csv')
 for patient in sorted({x['patient_unit'] for x in rows}):
  a=bylabel[patient]
  coverage.append(dict(branch=branch,patient_unit=patient,sampleID=a['Seurat sampleID'],author_HF=a['HF etiology'],legacy_HF=a['legacy_object_HF'],author_direct_bridge=True,sample26_HF_corrected=a['Seurat sampleID']=='sample26',sample10_GEO_scope_open=a['Seurat sampleID']=='sample10'))
write(V2/'tables/GSE314596_protein_branch_patient_bridge.csv',coverage)
write(V2/'tables/GSE314596_HF_label_change.csv',[{k:x[k] for k in ['Seurat sampleID','Label','legacy_object_HF','HF etiology','Txp/LVAD','n_frozen_CD8','match_status']} for x in changed])

flags=read('results/HUMAN_GSE246315_AUTHOR_QC_LINEAGE_CHECK_01_v2/CEA7_16_version_trace.csv')
side=read('results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_cell_rule_sidecar_v1.csv');sm={x['cell_key']:x for x in side}
depth=read('results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_depth_cell_eligibility_v1.csv')
dm={(x['cell_key'],x['contrast']):x['within_reference_both_marginal_ranges']=='True' for x in depth}
lib=read('results/tables/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_library_design_v1a.csv')
ab=read('results/HUMAN_CD8_MYC_VALIDATION_01_v1/inputs/GSE246315_library_design.csv')
assert any('CEA_scRNAseq_7' in x['patient_unit'] for x in ab)
joined=[]
for f in flags:
 x=sm[f['cell_key']];assert x['in_primary_background']=='True'
 isab=x['layer'] in ['A','B']
 joined.append(dict(cell_key=x['cell_key'],nFeature=x['nFeature'],frozen_layer=x['layer'],old_group=f['original_group'],in_P8=True,in_U7=x['layer']!='C',in_P8_depth=(not isab or dm[(x['cell_key'],'primary')]),in_U7_depth=(x['layer']=='U' or (isab and dm[(x['cell_key'],'U_sensitivity')])),in_A_vs_B=isab,Q2=f['Q2_existing_membership'],Q3=f['Q3_existing_membership'],author_final_QC_status=f['actual_final_author_QC_status']))
write(V2/'tables/CEA7_16_current_analysis_membership.csv',joined)
summary={k:sum(x[k] for x in joined) for k in ['in_P8','in_U7','in_P8_depth','in_U7_depth','in_A_vs_B']}
layers=dict(collections.Counter(x['frozen_layer'] for x in joined))
sets=read('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/tables/sensitivity_all_planned.csv')
assert len(sets)==12
write(V2/'tables/IFN_formal_12_verbatim.csv',sets)
names={'gamma_full':'HALLMARK_INTERFERON_GAMMA_RESPONSE 全集','alpha_full':'HALLMARK_INTERFERON_ALPHA_RESPONSE 全集','shared_gamma_alpha':'IFNγ ∩ IFNα','gamma_not_alpha':'IFNγ \\ IFNα','alpha_not_gamma':'IFNα \\ IFNγ','gamma_without_Cai_CD8_cytotoxic':'IFNγ去除与Cai CD8 cytotoxic集合重叠成员'}
header='| 集合 | 覆盖/定义数 | 基线 NES / P / q | 深度 NES / P / q |\n|---|---:|---|---|\n'
for key,name in names.items():
 vals=[next(x for x in sets if x['pathway']==key and x['analysis_id']==b) for b in ['GSE314596_TR_Tcm','GSE314596_TR_Tcm_depth']]
 def fmt(x):return 'NA / NA / NA' if x['NES']=='NA' else ' / '.join(f'{float(x[k]):.9g}' for k in ['NES','pval','q_BH_sensitivity'])
 header+=f'| {name} (`{key}`) | {vals[0]["covered_n"]}/{vals[0]["defined_n"]} | {fmt(vals[0])} | {fmt(vals[1])} |\n'
text='''# 正式12项数值、来源缺口范围与审计更正

本v2取代v1中关于GSE314596“仍缺直接患者字典”的现行判断；v1原文件及清单完整保留。本次只是读表、精确键连接和报告更正，未重拟合、未新跑GSEA、未修改冻结结果。

## 正式IFN12项

比较均为GSE314596蛋白CCR7+CD45RA−CD45RO+背景中的AB减非AB；同8配对，780全背景非定义基因。深度分支沿用患者内中心化log2中位细胞UMI协变量。负NES表示AB中响应相关程序较低，不能解释成IFNγ产生下降。

'''+header+'''
BH是**跨两个分支的同一个固定12项家族**：6集合×2分支；对10个有限P值调用`p.adjust(...,method='BH',n=12)`。两个alpha_not_gamma覆盖3/24，小于minSize5，保留NA；不当成P=0或零效应，也不把分母降为10。原41集合BH是另一家族，不能用原q替换本表。seed25390341、nperm10000、minSize5、maxSize500、std、gseaParam1、SerialParam沿用批准配置。

原始数值：`results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/tables/sensitivity_all_planned.csv`；实现：同目录`code/scripts/ifn_sensitivity.R`；批准配置：`inputs/RUN_CONFIG.json`。本目录`tables/IFN_formal_12_verbatim.csv`逐值复制，原表未动。全部新q≥0.05。

## GSE314596：已闭合的关系与仍开放的问题分开

**直接作者桥已存在。** 最新作者附件解析表为28行/28唯一Label，当前26个有冻结CD8的sampleID与26个作者Label逐键一一对应。本次直接复核`clinical.csv`的Label和HF etiology与`author_clinical.csv`完全一致。来源字段明确为Junedh Amrute提供的`Supplementary_Table_1_with_Seurat_SampleIDs.csv`。本轮核的是已保存附件/派生表，不重复登录邮箱或声称核过邮件投递。

因此，2026-10-15的14单位“五字段间接匹配、缺作者直接字典”是历史状态，已被较新附件更新。v1审计把该历史缺口带到现行结论是审计错误，现予纠正；不是新的输入漂移，也不是发现26位患者重复。

**实际HF字段修正只有sample26。** `sample26 / D23-01-21`旧对象HF=Donor，作者HF etiology=ICM，但作者Txp/LVAD字段仍为Donor；两字段含义不同，不能让Txp/LVAD覆盖HF病因。当前overlay已改为ICM，原对象没改。它有274个全CD8（A24/B51）、cluster6有20个（A11/B5）。最新26供者HF分组为ICM12/NICM9/Donor5；21疾病样本及MI限ICM分析均按新字段。两个临床任务输入均采用此桥，不应称其仍用错HF。

影响范围：凡仍读取旧对象HF的历史疾病分组/配色需要版本说明；当前临床关联/回归已用纠正标签。sample26不在本次蛋白TR_Tcm8、TR_naive6、TR_CCR7 13的有效配对中，故其HF纠正没有改变这三分支成员及本次12项IFN值；这些模型也不是ICM−NICM比较。全CD8描述中仍保留该患者，未删除数据。

**sample10是GEO登记关联的范围缺口，不是患者未知。** 作者直接桥为sample10→T1049，454个冻结CD8；它进入蛋白主8配对、naive6及宽CCR7 13。旧14单位公开登记核查只找到13单位的GEX/ADT，sample10在该已核范围未匹配到GEO；不能扩写为全站无数据、患者不存在或必须删除。需作者/正式登记进一步说明公开accession，现有表达与直接临床桥保持可用。

作者附件中sample21/T1077及sample51/T1153无当前冻结CD8，不进入26供者、不补零。sample45、sample49在合并登记表无作者临床且当前CD8为0，也不进入本轮结果。WashU2的`T1045 (VT1045)`是一个完整Label，不能拆成两位患者。

剩余仅为更广的组织标本计数/是否存在额外组织段或池化说明（例如论文27动脉与当前样本集合的关系），以及sample10公开登记关联；**不再以缺第二份“独立字典”阻断作者桥的使用，不要求基因型去重来承认26个作者Label。** 如提出来源询问，仅问这些未覆盖点，不重新索取已收到的sampleID–Label表。

证据：`results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/tables/author_clinical_28x35_parsed.csv`、`sample_clinical_match.csv`及`inputs/clinical_author.csv`；当前临床输入为`results/HUMAN_GSE314596_CLINICAL_01_v1/inputs/author_clinical.csv`、`clinical.csv`，回归对应目录亦有同名输入；最新说明为`reports/GSE314596_CLINICAL_PLANNING_INPUTS_20261017_v1.md`。旧登记证据为`results/GSE314596_14unit_independence_review_20261015/14unit_patient_evidence.csv`及`technical_link_audit.csv`。本次蛋白样本逐行桥见`tables/GSE314596_protein_branch_patient_bridge.csv`。

## GSE246315：具体16细胞与结果依赖

已定位的是**CEA7 / GSM8393431**的16个barcode，均精确属于公开注释`IL7R+ Naïve CD8 T cell`，nFeature405–697。此前原始矩阵与项目矩阵逐向量核对相等，本次复用证据而未重读矩阵。16个均不满足公开静态脚本所写>700，但这尚不能证明该静态脚本就是这一注释release实际执行的最终流程。

历史candidate/reference分组为5/11；本次与当前冻结迁移sidecar精确连接后为A1/B4/C1/U10，16/16仍在主背景。并非把旧candidate直接称为当前A。各模型实际包含数量如下（只查名单，不重拟合）：

'''+json.dumps(summary,ensure_ascii=False)+'''

P8的16个包括AB5与参考11；U7参考排除C，保留AB5/U10。A−B外验的11配对设计包含CEA7，故有这16个中的A1/B4进入该比较，其他11个不直接进入A−B。P8/深度、U7/深度的精确成员表见`tables/CEA7_16_current_analysis_membership.csv`。主P8中CEA7本身有candidate465/reference209；不能把16个列成整个CEA7，也不能说其他样本全部证实无QC问题。

因此，GSE246315的P8/U7及其41集合、固定853/19结果，以及A−B/MYC外验具有同一来源资格限制；它不直接影响GSE314596蛋白主12项或GSE253903的输入。只有实际排除CEA7的既有LOO_7分支不含这16个；不据此宣称所有QC问题已被排除，也不在本轮重新计算任何分支。

更早Q2_6/Q3_5分别包含这16个中的8/3个；已有dropflag敏感性保留在`existing_sensitivity_excerpt_NO_REFIT.csv`：Q2的GZMA校正未显著、CST7仍显著；Q3为敏感性。这些有限结果不是作者最终QC资格证明，更不是本次新的重拟合。

**未闭合关系是版本链：** Annotations.csv→生成对象/导出阶段→CEA7实际列表索引及实际QC→最终keep/drop及multiplet决策。公开samples.csv第18项、静态代码索引17以及final_obj_list.rda/final_object_list.rda命名差异尚未由作者版本记录解释。69,442行注释只有4列，没有QC或doublet决策字段；不能将注释成员资格等同singlet认证，也不能凭缺字段认定作者没做QC。

精确证据：`results/HUMAN_GSE246315_AUTHOR_QC_LINEAGE_CHECK_01_v2/CEA7_16_version_trace.csv`、`existing_sensitivity_excerpt_NO_REFIT.csv`、`check_receipt.json`；当前标签为`results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_cell_rule_sidecar_v1.csv`，深度资格同前缀`depth_cell_eligibility_v1.csv`；模型设计为`results/tables/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_library_design_v1a.csv`及`results/HUMAN_CD8_MYC_VALIDATION_01_v1/inputs/GSE246315_library_design.csv`。16原始核验表路径和19份commit绑定表见原QC review报告。本次不推断剔除后的效应大小或显著性。

## 其他审计范围澄清与停点

v1的2698细胞、20个C6断连及0.770–0.798根敏感性属于旧`HUMAN_CD8_PAGA_DPT_01_v1`，不能套用到GSE314596的新13330细胞轨迹；新队列轨迹已有独立交接`reports/handoffs/GSE314596_RESULTS_HANDOFF_20261017_v1.md`，本次331项检查未覆盖新轨迹全部数值。v2明确区分两者。

跨队列完整背景重建仍待审阅：原运行树缺完整QL fit，已有counts/design不等于已保存拟合；没有重拟合、没有更换阈值或追加正式统计。此前331项已通过检查及其67来源SHA结论不变，本次更正的是文献/来源状态的优先级与影响解释。
'''
put(V2/'FORMAL12_AND_SCOPE_CORRECTION.md',text)
# Correct the new report copy, retaining v1 byte-for-byte.
p=V2/'AUDIT_REPORT.md';s=p.read_text('utf-8')
s='> **v2更正：作者直接sampleID→Label桥已收到，sample26旧HF标签已纠正。v1关于仍缺直接字典的判断撤回。详见[数值与范围更正](FORMAL12_AND_SCOPE_CORRECTION.md)。**\n\n'+s
start=s.index('1. **GSE314596独立患者桥接。**');end=s.index('\n2. **GSE246315',start)
s=s[:start]+'1. **GSE314596作者桥已闭合。** 最新28行作者附件将当前26个sampleID对应到26个唯一Label；旧14单位间接匹配状态已过时。sample26旧HF=Donor已在现行overlay依作者HF etiology纠正为ICM；当前临床分析采用纠正字段。待说明的是sample10公开登记与组织段计数，不是缺患者字典。具体受影响范围见v2补充表。'+s[end:]
s=s.replace('获取两个主队列的作者桥接/最终QC信息','优先获取GSE246315最终QC版本；GSE314596仅补尚未解释的公开登记/组织段信息')
s=s.replace('| PAGA/DPT |','| 旧GSE253903相关PAGA/DPT（非GSE314596新轨迹） |')
put(p,s)
issues=list(csv.DictReader((V2/'tables/ISSUES_AND_ACTIONS.csv').open(encoding='utf-8-sig')))
for x in issues:
 if x['id']=='A01':x.update(priority='CORRECTED',finding='Direct author sample-to-Label bridge is available; old missing-dictionary finding withdrawn',evidence='28 author rows;26 current samples to26 unique Labels;sample26 HF corrected in current overlay',next_action='Only clarify sample10 public accession and any remaining specimen accounting if needed',boundary='No known duplicated patient; no missing direct bridge; current clinical analyses use corrected HF',source='FORMAL12_AND_SCOPE_CORRECTION.md')
 if x['id']=='A06':x['finding']='Old 2698-cell PAGA/DPT supports state ordering only; not the newer GSE31459613330-cell trajectory'
write(V2/'tables/ISSUES_AND_ACTIONS.csv',issues)
p=V2/'AUTHOR_EMAIL_DRAFTS.md';s=p.read_text('utf-8');a=s.index('## 1.');b=s.index('## 2.',a)
s=s[:a]+'''## 1. GSE314596：撤回旧版重复索取患者桥的草稿

作者提供的Supplementary_Table_1_with_Seurat_SampleIDs.csv已包含直接桥。v1第一封基于旧状态，不应发送。其余草稿保留。若确需继续原邮件交流，仅询问sample10公开accession或27动脉的组织段计数等剩余点，先确认既有通信未回答；本次不自动催信或发送。

'''+s[b:];put(p,s)
p=V2/'README.md';s=p.read_text('utf-8');put(p,'**当前版本v2；v1保留但患者字典缺口判断已撤回。**\n\n- [正式12项及具体影响范围](FORMAL12_AND_SCOPE_CORRECTION.md)\n\n'+s)
shutil.copy2(Path(__file__),V2/'code/cd8_audit01_clarify.py')
for path,digest in sources.items():assert hashlib.sha256((R/path).read_bytes()).hexdigest()==digest
put(V2/'receipts/CLARIFICATION.json',json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),new_models=0,new_GSEA=0,author_rows=28,current_unique_patients=26,HF_changed_samples=['sample26'],CEA7_layers=layers,CEA7_model_membership=summary,sources=sources,previous_version_preserved=True),ensure_ascii=False,indent=2))
manifest=[dict(path=str(p.relative_to(V2)),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size) for p in sorted(V2.rglob('*')) if p.is_file() and p.name!='DELIVERY_MANIFEST.json']
put(V2/'DELIVERY_MANIFEST.json',json.dumps(dict(status='CORRECTED_V2',files=manifest),ensure_ascii=False,indent=2))
print(json.dumps(dict(status='V2_CREATED',CEA7_layers=layers,model_membership=summary,protein_sample26=sum(x['sample26_HF_corrected'] for x in coverage)),ensure_ascii=True))
