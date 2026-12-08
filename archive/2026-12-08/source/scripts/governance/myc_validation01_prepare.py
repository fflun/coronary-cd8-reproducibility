from pathlib import Path
import json,csv,shutil,hashlib,sys
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/HUMAN_CD8_MYC_VALIDATION_01_v1'
BASE=ROOT/'results/HUMAN_GSE314596_A_VS_B_RNA_01_v1'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def init():
 R.mkdir(exist_ok=False)
 for n in ['inputs','sources','code','tables','figures','reports','receipts','logs','administrative_before']:(R/n).mkdir()
 for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,R/'administrative_before'/n)
 (R/'AUTHORIZATION.md').write_text('''# HUMAN-CD8-MYC-VALIDATION-01
用户2026-10-17原文：“接下来就按这三步做，尽量按照它的原文代码和分析思路来。”父线程01a13b36-3754-73b6-b882-20222f22e03c明确派发执行。
三步：1) MYC成员拆为核糖体结构、翻译/RNA处理、其余MYC靶基因，保留全部成员、歧义、逐患者方向和原统计，不按显著性分类。2) 基线TMM已校正文库大小；检查单细胞UMI/nGene/细胞数和设计可辨识性，选择一个有意义检出量指标作适度敏感性模型，原模型并列；可去核糖体集合敏感性。3a) 核实Marchingo eLife2020 PMID32022686补充文件1，复用作者正常/缺失Myc激活CD8蛋白组比较和原阈值；寻找实际公开代码，找不到明确按原方法；鼠人同源及蛋白RNA适配列明；不用仅19基因背景。3b) 按覆盖而非结果选择现有GSE253903/GSE246315相同记忆样背景，各A/B至少5，足够则均验证；不以AB合并对照代替。
原A/B标签和冻结对象保留；新结果独立目录。只传代码/哈希配置，在既有服务器内复用已有数据，不向其他服务上传非公开数据。每阶段报告和回执落盘。公开来源阻碍只停止对应步骤，其余继续。
网络重试遵循项目规则；拒绝操作只有材料性新证据且确定未执行才重试一次。不得绕过挑战/验证码。图表、全量统计、来源/方法改动、INDEX.html均交付；不预设成功，不自动启动其他阶段。
''',encoding='utf-8')
 files=[BASE/'inputs/gene_sets41.json',BASE/'inputs/definition.csv',BASE/'inputs/cells.csv',BASE/'inputs/selected_cells.csv',BASE/'tables/all_tested_gene_effects.csv',BASE/'tables/all41_programs.csv',BASE/'tables/all41_leading_edge_long.csv',BASE/'tables/all41_members_coverage.csv',BASE/'tables/patient_deltas_all_tested.csv',BASE/'tables/library_QC.csv',BASE/'tables/patient_depth_diagnostics.csv',BASE/'pseudobulk.rds',BASE/'model_artifact.rds',BASE/'code/original_edgeR.R',BASE/'receipts/DELIVERY_COMPLETE.json']
 rec=[]
 for p in files:rec.append(dict(source=str(p),bytes=p.stat().st_size,sha256=sha(p)))
 put(R/'receipts/baseline_source_manifest.json',rec)
 for n in ['gene_sets41.json','definition.csv']:shutil.copy2(BASE/'inputs'/n,R/'inputs'/n)
 put(R/'receipts/PROGRESS.json',dict(utc=datetime.now(timezone.utc).isoformat(),status='STARTED_INPUT_AND_SOURCE_REVIEW',step1='IN_PROGRESS',step2='NOT_STARTED',step3a='SOURCE_REVIEW',step3b='COVERAGE_REVIEW',baseline_models_rerun=0))
 (R/'reports/STAGE_00_STARTED.md').write_text('''# 已启动：输入与来源核查
授权已保存，既有A−B结果仅复用不重跑。正在核查MYC成员注释、另外两队列的配对覆盖及公开扰动资料。
公开网页：eLife主页返回Client Challenge；PMC返回reCAPTCHA，未绕过。将使用独立公开API/数据仓库正规接口获取可公开材料，若仍不可得仅报告对应阻碍。
尚未拟合新研究模型。
''',encoding='utf-8')
 print(R)
if __name__=='__main__':globals()[sys.argv[1]]()
