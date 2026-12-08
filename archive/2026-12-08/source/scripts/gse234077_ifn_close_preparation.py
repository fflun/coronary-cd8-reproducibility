"""Close the author-metadata waiting stage; no scientific data calculation."""
from pathlib import Path
from datetime import datetime,timezone
import csv,gzip,json,hashlib,shutil
B=Path(__file__).resolve().parents[1];R=B/'results/HUMAN_CD8_GSE234077_IFN_VALIDATION_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def js(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf-8')
def csvout(p,rows):
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
assert not (R/'receipts/PREPARATION_COMPLETE.json').exists()
py=json.loads((R/'preflight/PYTHON_INTERFACE_PASS.json').read_text(encoding='utf-8'));rt=json.loads((R/'preflight/R_MODEL_PASS.json').read_text(encoding='utf-8'))
assert py['status']==rt['status']=='PASS'
cfg=json.loads((R/'inputs/EXECUTION_CONFIG.json').read_text(encoding='utf-8'))
cfg['core17']='Retained as original reference file only; no separate inferential core17 family enabled for this new task'
cfg['family_freeze_state']='fixed41 list and original eligible-finite BH rule predeclared; actual estimable number and primary patient/background freeze pending author metadata'
js(R/'inputs/EXECUTION_CONFIG.json',cfg)
definitions=read(R/'inputs/definition25.csv');manifest=read(R/'inputs/GSE234077_FILE_MANIFEST.csv');maps=[]
for row in manifest:
 p=B/row['path']
 if '_features.tsv.gz' not in p.name:continue
 with gzip.open(p,'rt',encoding='utf-8') as f:features=[x.rstrip('\n').split('\t') for x in f]
 for d in definitions:
  hits=[x[0] for x in features if x[1]==d['gene']]
  maps.append({'library':p.name.split('_')[0],'gene':d['gene'],'n_mapping':len(hits),'GSE234077_feature_id':';'.join(hits),'source_definition_id':d['feature_ids'],'exact_ID_agreement':hits==[d['feature_ids']]})
assert len(maps)==250 and all(x['n_mapping']==1 for x in maps)
csvout(R/'tables/DEFINITION25_FEATURE_MAPPING.csv',maps)
missing=[
 {'field_or_evidence':'library + original_barcode','status':'public keys present; author bridge missing','requirement':'author original key or documented bijective renamed-ID map; no suffix/prefix guessing'},
 {'field_or_evidence':'author_final_keep','status':'83121 blanks in public template','requirement':'explicit all-cell keep flag or author-confirmed exhaustive final-kept list; missing does not default FALSE otherwise'},
 {'field_or_evidence':'celltype + lymphoid_subtype','status':'83121 blanks each','requirement':'author final CD8/non-MAIT and subtype annotation with label definitions'},
 {'field_or_evidence':'final QC version','status':'unresolved','requirement':'resolve nFeature 2500 vs 10000 and doublet/final retention rules; do not independently choose'},
 {'field_or_evidence':'sample/donor/pool mapping confirmation','status':'public library map available; final author confirmation pending','requirement':'six unpooled femoral biological units; preserve two carotid and two pools separately'},
 {'field_or_evidence':'RNA comparable memory reference label(s)','status':'not chosen','requirement':'select from documented author labels before IFN outcomes; if substantive new definition needed, return options'},
 {'field_or_evidence':'AB standardization entry and library scope','status':'algorithm fixed; application scope not finalized','requirement':'all fixed author post-QC non-MAIT CD8 entry, not memory subset; lock included libraries and patient mapping first'},
 {'field_or_evidence':'eligible paired patients and effective family size','status':'unknown, not zero','requirement':'freeze actual six-patient 5/10 coverage, rank/df and full background before fit'}]
csvout(R/'tables/MISSING_AUTHOR_INPUTS.csv',missing)
changes=[
 {'source':'Slysz2023 DOI10.1172/jci.insight.171359; Feinstein-Lab/single-cell-leukocyte-profiling-of-human-atheroma','reuse':'GEO library structure and documented sample/pooling map','change':'exact library+barcode join/provenance; no author QC replay or cluster renaming','status':'mapping interface prepared; final author version pending'},
 {'source':'scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py','reuse':'z_scores/assign_layers/independent_labels/eligible bodies unchanged','change':'extract functions to avoid old task side effects; input routing and scope guards only','status':'AST equality and synthetic branch checks PASS; no real scoring'},
 {'source':'fullbackground validation code/paired_core.R and original_paired_v1b.R','reuse':'original fit_base and qlfit functions, edgeR4.8.2','change':'GSE234077 dataframe/count identifiers; author/entry/reference gates; full export adapter','status':'six-patient synthetic design df5 PASS; no real fit'},
 {'source':'Cai2022 DOI10.1038/s41467-022-35281-7; Zenodo7309628 CC-BY-4.0','reuse':'existing cai_runGSEA_adapted.R unchanged','change':'only surrounding full-rank/coverage/output interface; original fixed parameters','status':'synthetic fgsea PASS; no real GSEA'},
 {'source':'scripts/fullbackground_prep_gse234077.py and existing GEO QA','reuse':'cached raw matrix file layout and completed integrity receipts','change':'no repeat download/matrix parsing; exact metadata schema validation','status':'all30 sizes agree; original QA reused; metadata SHA rechecked'}]
csvout(R/'tables/METHOD_REUSE_AND_MINIMAL_CHANGES.csv',changes)
plan='''# GSE234077独立验证计划书

任务：HUMAN-CD8-GSE234077-IFN-VALIDATION-01；2026-10-19。**用户已批准启动；当前实际状态为WAITING_AUTHOR_METADATA。算法及统计原则已准备，作者CD8/记忆参照标签、A/B应用入口范围、真实配对数和完整运行冻结尚未完成。**

## 1. 研究问题

在独立股动脉斑块样本中，与同患者、可比RNA记忆样CD8背景内的非候选C+U相比，按原规则定义的A+B是否仍表现出较低IFNγ响应相关程序？验证方向、贡献成员与患者内原差值，不将低Hallmark等同低IFNγ分泌、受体缺陷或因果抑制。

## 2. 输入与样本单位

直接复用已完整下载及QA的GSE234077 GEO矩阵：10库、36601 features、83121公开条码，tar468531200 bytes、既有SHA64acb94458b230367584fc3e55002b86d63c7763c3008a3a5306b6bd63805cf8。不重复下载，不使用第三方Heinig decontX counts或标签替代作者final。

主分析候选库为六个未池化股动脉：GSM7445265、266、267、268、270、272（完整前缀均GSM7445）。两个未池化颈动脉GSM7445269/271另列描述；两个池化库GSM7445263/264不拆成人，不补足患者数。真正可分析配对数未知。继承原候选≥5、参考≥10、至少6患者且残差df≥5：六个股动脉样本必须全部满足覆盖；少一个即不执行此主模型，不降低门槛。

## 3. 作者资料与参照先锁定

需要作者最终保留名单/keep标记、celltype与lymphoid_subtype、原条码或明确改名映射、样本/供体/池化对应和最终QC版本。澄清nFeature上限2500/10000及双细胞规则，不自行选择。按library+原barcode一对一接合，记录重复、未匹配、重命名与保留状态；只有作者明确“完整final保留名单”时，名单外才可记排除。

先按作者最终注释确定CD8/non-MAIT入口，依据作者标签定义及现成注释证据确定可比memory参照，**在看IFN差异、成员效应或显著性之前**写入reference lock。具体标签目前待定，不硬搬其他队列的cluster6或IL7R标签，不套蛋白门，不用IFN/HLA高低选参照。如果作者标签不能支持可比背景，列明替代选项和限制后交统筹裁决，不另创标签。

## 4. A/B规则保持不变

复用本项目成熟迁移代码：M8/M4/T2/E4/Y4成员、全基因文库log1p(CP10K)、ddof=1、患者内Q50/Q75、检出数、包含端点和A→B→C→U顺序均不改。先在固定的作者post-QC non-MAIT CD8入口完成一次标准化/赋值，再取记忆背景；不在新门、记忆子群或最终合格患者中重新定标。新队列具体纳入哪些库形成标准化入口及其patient键仍须结合作者资料锁定，不能把原队列数值cutoff或原12患者范围直接搬来。必要16定义基因已在10库features逐一确认唯一定位；25排除基因也已完成字典核对。真实A/B尚未计算。

## 5. 配对统计与多重校正

按患者×候选/参考汇总原整数counts；模型沿用edgeR4.8.2 `~patient_unit + candidate_status`，reference为基线。TMM、原filterByExpr参数和robust QL实现保持，25定义基因通过过滤者保留于拟合，之后排除独立基因推断与GSEA排序。排序使用全部通过表达过滤、可估计且非定义的唯一symbol，不限旧853、不预筛P或logFC。

Cai runGSEA接口沿用fgsea1.36.2、seed25390341、nperm10000、minSize5、maxSize500、scoreType std、gseaParam1、SerialParam。预先指定原固定41集合及其有效有限P内BH，IFNγ解释其all41 q；覆盖<5保留NA，不新增IFNα或独立小家族，不跨队列合并q/NES。core17仅保留原来源，不另启正式家族。名单和校正规则已写配置；真实主分支ID、合格患者、有效家族项数待最终输入冻结，**不声称整个统计运行已锁定**。

## 6. 代码复用与最小改动

Slysz等2023（DOI10.1172/jci.insight.171359）及Feinstein作者仓库提供数据结构/样本来源依据，暂不运行存在QC版本冲突的原处理和cluster改名。原项目规则函数及paired edgeR核心函数原样复用；Cai等2022（DOI10.1038/s41467-022-35281-7，Zenodo7309628，CC-BY-4.0）复用已核实runGSEA适配。新增仅为条码/metadata接合、输入路由、冻结条件检查和完整输出组织，不改核心算法。Mazet机制背景不转成新实验或因果结论。

## 7. 运行、交付和恢复

现成环境已通过24项Python合成接口/规则检查及一套六患者合成edgeR→GSEA测试；没有读取真实表达矩阵、实际评分、DE或GSEA。没有安装/升级包。计划1worker×1内部线程、8GiB预算，逐库稀疏聚合，避免重复加载；只有一个主模型，额外并行没有明显收益。预算不冒充已实施硬内存上限。

作者文件到位后：保存原件与来源SHA→精确接合并解决QC版本→锁定CD8入口/标准化范围和memory参照→应用一次冻结A/B并核覆盖→保存患者/文库、背景、家族及输入hash完整freeze→仅在条件满足时运行既定主模型→交付全基因/全41/NA、覆盖及leading edge、患者logCPM差、模型/sessionInfo和QA。技术适配可在当前授权内修复；实质新参照、规则范围或核心方法改变需返回具体选项。

目前未收到本地作者final文件，邮箱由父线程核查。**停止在WAITING_AUTHOR_METADATA**；不反复检查或重做下载、矩阵CRC、完整IO QA和已通过合成预检。收到新资料只处理未完成项；输入/环境变更时才重验受影响部分。数据不足、方向减弱或不支持都可正常收口，不以找到显著性为完成标准。不追加临床扫描、TCR克隆统计或其他队列分析。
'''
# Use full sample IDs to avoid an ambiguous abbreviation in the final plan.
plan=plan.replace('GSM7445265、266、267、268、270、272（完整前缀均GSM7445）','GSM7445265、GSM7445266、GSM7445267、GSM7445268、GSM7445270、GSM7445272').replace('GSM7445269/271','GSM7445269/GSM7445271').replace('GSM7445263/264','GSM7445263/GSM7445264')
(R/'reports/PLAN_REVIEW.md').write_text(plan,encoding='utf-8')
(R/'reports/INPUT_HANDOFF.md').write_text('''# 实际输入接入状态

WAITING_AUTHOR_METADATA。原统筹只读确认未发现本机GSE234077活动进程或新作者文件；本执行者项目文件名盘点及相关Downloads/Desktop/staging检查未找到final文件。不能据此断言邮箱没有回复；邮箱由父线程查。

现成83121行模板的author_final_keep、celltype、lymphoid_subtype全部为空。当前真实作者行接合数未执行，不把空白当FALSE或新注释。10库矩阵此前QA全部通过，本次核30文件存在及bytes，archive核存在及bytes；原SHA/CRC回执复用，未宣称本轮再次哈希整个archive或重新解析矩阵。模板SHA本轮重核，必要16及排除25基因在10库features唯一匹配。

缺项详见../tables/MISSING_AUTHOR_INPUTS.csv；作者文件原件接收目录../author_originals/当前为空，不预填文件。接口bridge仅接受明确范围和来源的library+barcode配对，支持明确一对一改名表，拒绝猜后缀、重复、未知键、缺keep与保留细胞缺注释。只有作者确认的exhaustive final list可将名单外标FALSE。

恢复时不重复已完成数据下载/CRC/矩阵QA；首先保存作者原件来源和实际SHA，补全inputs/AUTHOR_PROVENANCE_REQUIRED.template.json，检查真实格式后适配字段。参考标签、入口库集合、主配对数尚未确定，freeze_complete和scientific_execution_enabled均FALSE；不编辑开关来绕过证据。若符合原批准范围，可续行剩余步骤；实质科学变更才返回统筹。
''',encoding='utf-8')
(R/'README.md').write_text('''# GSE234077 IFN独立验证

**WAITING_AUTHOR_METADATA。** [计划书](reports/PLAN_REVIEW.md)与[输入接入/恢复](reports/INPUT_HANDOFF.md)。已准备配置、接口和实际合成环境预检；真实A/B、DE、GSEA均未运行。

- inputs/EXECUTION_CONFIG.json：方法原则/六股动脉库已明确；作者QC、RNA参照、A/B入口及真实配对数待定，完整freeze关闭。
- tables/MISSING_AUTHOR_INPUTS.csv：缺项；LIBRARY_ROLES和16/25基因字典已核。
- preflight/：24项Python检查、一套六患者合成edgeR/fgsea通过及实际版本路径/sessionInfo。
- code/：原函数副本和最小接口；实际脚本在项目scripts/。gse234077_ifn_interface.py --self-test及R --preflight已完成，有防重跑保护。R real-data dispatcher未开启。
- author_originals/：等待作者原文件；不会拿公开空模板冒充final注释。

旧矩阵只引用不复制，原结果不改。新任务后续在专属对话续行；以receipts/中的实际交接记录为准。原配置细节/许可来源见SOURCE_CODE_MANIFEST及方法改动表。无自动邮件、外部上传、服务器连接或循环轮询。
''',encoding='utf-8')
for p in (B/'scripts').glob('gse234077_ifn_*'):
 if p.is_file():shutil.copy2(p,R/'code'/p.name)
src=json.loads((R/'inputs/SOURCE_CODE_MANIFEST.json').read_text(encoding='utf-8'))
for x in src['sources']:assert sha(B/x['source'])==x['sha256'] and sha(R/x['copy'])==x['sha256']
now=datetime.now(timezone.utc).isoformat()
js(R/'receipts/PREPARATION_COMPLETE.json',{'at':now,'status':'WAITING_AUTHOR_METADATA','Python_synthetic_checks':len(py['checks']),'synthetic_DE_calls':1,'synthetic_GSEA_calls':1,'real_matrix_reads':0,'real_cell_scores':0,'real_DE_fits':0,'real_GSEA_calls':0,'source_code_hash_checks':'PASS','required16_unique_all10':True,'definition25_unique_all10':True,'scientific_freeze_complete':False,'authors_missing':True,'remaining_gate':'author final metadata/QC, comparable reference and entry scope, actual primary pairing','not_access_denial':True})
state='''## 当前活动：2026-10-19 HUMAN-CD8-GSE234077-IFN-VALIDATION-01

- 用户已批准独立股动脉验证；已验证准备完成：复用10库/83121条码既有矩阵QA，未重复下载/解析；原模板SHA及16必要/25排除基因字典核对，24项Python接口/冻结规则合成检查与六患者edgeR→fgsea合成链通过。未运行真实评分、DE或GSEA，未安装/升级包。
- 当前WAITING_AUTHOR_METADATA：本地未发现作者final keep、celltype/lymphoid subtype及最终QC说明；邮箱由父线程核查。参照标签、A/B定标入口范围和真实配对数尚待锁定，不把方法配置写好当作完整freeze。六个未池化股动脉主样本需全满足原5/10/6及df≥5；两颈动脉另列、两pool不补患者。
- 下一步仅在作者资料到位后精确接合、锁入口/参照与实际覆盖，再续行既定统计；不猜2500/10000、cluster编号或第三方decontX替代，不自动新定义背景。技术适配可依既有授权继续，实质科学变更返回统筹。
- [专门计划](results/HUMAN_CD8_GSE234077_IFN_VALIDATION_01_v1/reports/PLAN_REVIEW.md) · [缺项与恢复](results/HUMAN_CD8_GSE234077_IFN_VALIDATION_01_v1/reports/INPUT_HANDOFF.md)。不重复已完成下载/矩阵QA/合成测试；原253903/246315/314596科学结果不改。

'''
changes=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=B/name;before=sha(p);text=p.read_text(encoding='utf-8-sig')
 p.write_text(state+text if name=='PROJECT_CURRENT.md' else text+'\n\n'+state,encoding='utf-8')
 changes.append({'path':name,'before':before,'after':sha(p),'administrative_only':True})
js(R/'receipts/ADMINISTRATIVE_CHANGES.json',changes)
print('WAITING_AUTHOR_METADATA; preparations and actual synthetic tests complete; no real scientific execution')
