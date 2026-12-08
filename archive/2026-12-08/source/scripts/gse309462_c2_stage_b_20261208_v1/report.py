from common import *
import pandas as pd,numpy as np,html,shutil
lock=json.loads((RUN/'threshold_lock.json').read_text(encoding='utf-8'));join=json.loads((RUN/'group_join_receipt.json').read_text(encoding='utf-8'));verify=json.loads((RUN/'independent_R_verification.json').read_text(encoding='utf-8'));assert verify['pass']
d=pd.read_csv(TAB/'T03_all3999_blind_predictions_and_markers.csv.gz');s=pd.read_csv(TAB/'T05_patient_state_counts_scores_depth_coverage.csv');q=pd.read_csv(TAB/'T12_locked_patient_eligibility_with_groups.csv');g=pd.read_csv(TAB/'T13_group_coverage_counts.csv');v=pd.read_csv(TAB/'T10_fixed_holdout_performance.csv');mk=pd.read_csv(TAB/'T07_observed_marker_identity.csv')
def table(x):return x.to_html(index=False,border=0,classes='data',float_format=lambda v:f'{v:.4g}')
def image(n):return f'<figure><img src="../../results/figures/{TAG}/{n}.png"></figure>'
meta=json.loads((RUN/'prepared.json').read_text(encoding='utf-8'));c=d[d.state_primary=='C2'];gz=d[d.state_primary=='GZMK'];counts=d.state_primary.value_counts().rename_axis('state').reset_index(name='cells')
identity=mk[(mk.grouping=='state_primary')&mk['group'].isin(['C2','GZMK'])&mk.gene.isin('CD3D CD3E TRAC CD8A CD8B CD4 TCF7 CCR7 SELL CD44 LEF1 IL7R GZMK GZMB PRF1 GNLY TRDC LYZ COL1A1'.split())][['group','gene','n','detected_fraction','mean_LogNormalize10000']]
pt=s[(s['mode']=='primary_score_ge0.5')&s.state.isin(['C2','GZMK'])][['patient','state','n','total_UMI','detected_shared_genes','RNA_UMI_original_median','RNA_nFeature_original_median','cd8_prediction.score.max_median','lineage_competitor_high_n','nonT_two_gene_mixing_n']]
conf=c.groupby(['tnk_predicted.id','lineage_competitor_high']).size().reset_index(name='n')
body=f'''<h1>GSE309462 阶段B：身份映射与逐患者覆盖验收</h1><p class="date">2026-12-08 · 仅阶段B · 已完成并停止</p>
<div class="result"><b>已验证：未达到阶段C预定患者覆盖条件。</b>固定3999 core CD8中，主要口径得到47个C2对应细胞、3859个GZMK对应细胞。盲法锁定每状态≥10细胞后，C2-only与配对资格均为有症状1/6、无症状0/6；均不满足每组≥4人。≥8也保留同一位患者。</div>
<p>本结论是固定入口与固定映射规则下的覆盖验收结果，不代表该队列不存在早期记忆样CD8，也不代表已发现或排除了症状组表达效应。没有运行症状表达差异、程序分数差异、富集或阶段C。</p>
<h2>1. 已验证：输入、环境与方法</h2>
<p>12份本地归档原始整数counts逐包SHA256与原冻结manifest一致；逐键提取3999个审定core，未纳入extended8735、旧4092或新增样本。原始36601 feature ID完整保存；唯一且非空symbol共36581，重复symbol全部记录、不按marker合并挑选。Sample9只读唯一mtx/features/barcodes链路，内嵌zip不重复读入。</p>
<p>参考为冻结全T/NK母对象的45820细胞、全部13777基因导出，源context SHA为8df6fac3b9cf4aff267ea7951ff9cf2ee7f8d119087ab5460e6f957efd6f5004，导出counts SHA为d08e385d2e3e34cab501c51daf3739c67585fbacf920be9c38b574f2889d0094。此数是冻结母对象全基因空间，不是旧查询13762基因交集。新查询实际共有13769基因；缺失或歧义8基因另表记录。原14275基因C2-only导出不具备全T/NK竞争范围，未用其替换参考。</p>
<p>条件参考严格15973纯CD8、其中C2=2153；冻结C2a/b合为C2，其余GZMK、Cytotoxic、ISG、Proliferating竞争状态保留。独立R核对当前15973集合及2153 C2集合与冻结纯化表完全一致。全T/NK保留CD4、NK、γδ/innate-like、MAIT-like等原竞争标签。</p>
<p>本地R4.6.1、Seurat5.5.1、SeuratObject5.4.0、Matrix1.7.5、data.table1.18.4、jsonlite2.0.0；Python复用既有私有环境。合成整数稀疏矩阵、压缩读写、唯一symbol、跨样本barcode键以及Seurat PCA-anchor链路实际运行通过，合成分类准确率100%，之后才读真实counts。未升级共享依赖。一个映射worker，内部2线程、最多4CPU、10GiB本地内存预算，两参考顺序执行避免并发重复加载；无服务器连接或下载。</p>
<p>固定seed20261208、LogNormalize10000、参考VST2000、PC1:30、PCA projection、k.anchor5、k.filter=NA、k.score30、k.weight50、sd.weight1、l2.normTRUE、annoy、n.trees50。主要口径为最佳标签score≥0.5；score是对应分数，非校准概率。另保留所有最佳标签的一次敏感性；不以IL7R或程序阈值重挑C2、不重切A/B、不按目标位置筛选。</p>
<h2>2. 已验证：固定留出回测</h2>
<p>共有基因空间由旧13762变为13769，因此依任务书各分支做一次面板匹配回测，沿用旧7位留出供者、原留出细胞与固定参数。全T/NK验证6010细胞、条件CD8验证1332细胞。它是参考内部留出检验，不是本队列独立真值；没有用疾病结果调参。</p>{table(v)}
<p>条件分支C2主要口径召回426/482=88.38%，精确率426/437=97.48%；全T/NK相应召回152/482=31.54%、精确率152/173=87.86%。全T/NK对记忆样CD8与CD4/混合记忆状态存在竞争，因此单独保留其证据并限制解释，未将其悄悄变成新增删除门槛。</p>
<h2>3. 已验证：身份与竞争证据</h2>{table(counts)}
<p>C2对应细胞的实测TCF7、CCR7、SELL、CD44检出率分别61.7%、42.6%、53.2%、68.1%，LEF1为23.4%、IL7R为83.0%；GZMK/GZMB分别6.4%/2.1%。整体呈早期/记忆样特征；不能据此宣称功能性干细胞性或IL-7实测反应。CD8B在47/47检出，但它继承既有core入口，不能当独立验证。marker与映射特征存在共享信息，也不冒充彼此完全独立的身份验证。</p>
<p>47个C2中，10个全T/NK最佳标签也为C2；其余竞争标签详见下表。{int(c.lineage_competitor_high.sum())}/47个具有score≥0.5的全T/NK非纯CD8竞争标签；它是冲突证据，尤其限制单个细胞身份的确定性。{int(c.nonT_two_gene_mixing_flag.sum())}/47具有预列同一非T谱系至少2基因检出标记。未重新运行双细胞算法、未把这种描述性标记等同双细胞定论，原core与旧双细胞可评价字段完整保留。</p>{table(conf)}
{image('F02_observed_marker_dotplot')}{image('F04_patient_C2_marker_dotplot')}{image('F03_full_TNK_competition')}
<p>图为实际测得RNA：点大小为检出率，颜色为以原始全基因UMI为分母的log1p(CP10k)均值；未插补。所有状态及匿名患者完整marker数值见T07；混合/竞争标记见T08，所有3999逐细胞分数见T03/T11。</p>{table(identity)}
<h2>4. 已验证：逐患者深度、覆盖与盲法门槛</h2>{image('F01_patient_coverage')}{table(pt)}
<p>本次计算和门槛选择对疾病标签盲化，稳定匿名键与疾病表隔离；历史项目曾见过分组，故不称全项目从未知道组别。门槛锁定于{html.escape(lock['time'])}，T05/T06/T08的SHA写入只建一次的threshold_lock.json。没有8或9个C2的患者，≥8和≥10均只保留P09；选择≥10不损失额外患者。P09有20个C2、47182总UMI、5747个检出共有基因；每细胞UMI中位2457.5、原始nFeature中位895.5。GZMK各患者49–1116个，均达到8和10。没有新增测序深度/混合marker否决门槛。</p>
<p>原始基因ID与symbol的患者聚合覆盖另见T14，保留全量counts便于核查。使用所有最佳标签时C2为49个，其中2个低置信（P03 score0.393715、P07 score0.472396），主要口径为47个；≥8或≥10的合格患者仍同一位。低置信细胞另列、不隐去。</p>
<h2>5. 锁定后唯一组别检查</h2><p>锁定后仅读取已归档GEO SOFT的GSM与Sample_title并按原键连接资格表；12个斑块样本为6 symptomatic、6 asymptomatic，不引入另2个非本任务样本。组别未接入任何表达矩阵或marker统计。组别连接时间为{html.escape(join['time'])}。</p>{table(g)}{table(q)}
<p>P09为Sample3/GSM9267734、有症状；其他11人均因C2不足10而不合格。C2-only与配对均未达到两组各4人的条件。P09仍有2/20全T/NK高分竞争及2/20非T多marker标记，完整保留；即使后续身份判断更保守也不能使本轮覆盖达标。</p>
<h2>6. 运行、核验与交付边界</h2><p>正式映射日志退出0；独立R以另一实现复核患者状态数、UMI汇总、score规则、8/10资格、参考冻结集合和组别人数，共299项通过；原始ID层counts UMI再次精确核对。全部保护源SHA在交付前复核。图件逐一目检，PNG/SVG/PDF齐备。</p>
<p>普通技术修复均在同一运行记录：Python默认GBK改UTF-8；R中文绝对路径改项目相对路径；整理脚本带点列名改显式索引；独立核验用base R gzip读取避免缺R.utils，并显式解释Python布尔文字。Windows locale启动警告保留，合成及正式链路通过。未改变细胞定义、方法或科学阈值；失败日志与technical_repairs.json保留。</p>
<p><b>待验证：</b>本队列单细胞功能身份的外部真值及症状关联未验证；没有疾病表达/程序/富集结果可供解释。<b>计划：</b>将本次完整覆盖阴性结论交统筹验收，后续队列或方法方案由用户另行决策；本执行者不启动阶段C、不换队列、不扩大入口。</p>
<p><b>建议下一步进行什么：</b>先验收阶段B覆盖结果，并据此决定是否另行授权其他队列的资格工作。</p>
<h2>交付文件</h2><ul><li><a href="../../results/{TAG}/run01/delivery_QA.json">交付QA与停止状态</a></li><li><a href="../../results/{TAG}/run01/threshold_lock.json">盲法门槛锁定回执</a></li><li><a href="../../results/{TAG}/run01/group_join_receipt.json">锁定后组别连接回执</a></li><li><a href="../../results/{TAG}/run01/independent_R_verification.json">独立R299项核验</a></li><li><a href="../../results/tables/{TAG}/T11_all3999_predictions_original_keys.csv.gz">3999逐细胞预测与原始键</a></li><li><a href="../../results/tables/{TAG}/T05_patient_state_counts_scores_depth_coverage.csv">患者计数、分数与深度全量表</a></li><li><a href="../../results/tables/{TAG}/T06_blind_8_10_eligibility.csv">8/10盲法资格表</a></li><li><a href="../../results/tables/{TAG}/T13_group_coverage_counts.csv">组别人数验收表</a></li></ul>'''
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>GSE309462阶段B交付</title><style>body{font:16px/1.75 "Microsoft YaHei",sans-serif;max-width:1380px;margin:36px auto;padding:0 24px;color:#183044}h1,h2{color:#225d77}h2{margin-top:44px}.date{color:#647888}.result{background:#fff0dd;border-left:5px solid #ba7c2d;padding:18px}table{border-collapse:collapse;font-size:13px;width:100%;margin:20px 0;display:block;overflow-x:auto}th,td{padding:7px 10px;border-bottom:1px solid #dce4e8;text-align:right;white-space:nowrap}th{background:#eaf1f5}figure{margin:25px 0}img{max-width:100%;height:auto}a{color:#176a92}</style><body>'+body+'</body></html>'
(REP/'00_阶段B结果入口.html').write_text(doc,encoding='utf-8')
entry=f'''## 2026-12-08 GSE309462阶段B：已完成并停止，患者覆盖不满足阶段C条件

已验证：固定3999 core、12原始包SHA及逐键闭合，13769共有基因；全T/NK竞争与条件15973 CD8参考（C2=2153）映射完成。主要口径47个C2/3859个GZMK；条件留出C2召回88.38%、精确率97.48%，全T/NK冲突单列、无静默删细胞。盲法锁定≥10（≥8同资格），C2-only/配对均有症状1/6、无症状0/6，不满足每组≥4人。独立R299项核验通过。

已完成：逐细胞预测、匿名患者数量/score/UMI/基因覆盖、8/10门槛锁定及之后组别人数、4套PNG/SVG/PDF、中文HTML报告和QA。原输入/标签/旧结果保留，技术修复记入同一运行记录。阶段C未启动，未做症状表达、程序差异或富集。

待验证：外部功能身份、症状相关表达效应。计划：交统筹验收覆盖结果；后续队列或新阶段等待用户单独授权，不自动换队列或扩大入口。

[阶段B报告](reports/GSE309462_C2阶段B身份与覆盖_20261208_v1/00_阶段B结果入口.html) · [QA](results/{TAG}/run01/delivery_QA.json) · [门槛锁定](results/{TAG}/run01/threshold_lock.json)

'''
(REP/'project_current_entry.md').write_text(entry,encoding='utf-8')
print('CHINESE HTML REPORT WRITTEN')
