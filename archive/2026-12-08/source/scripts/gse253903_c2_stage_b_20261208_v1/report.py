from common import *
import pandas as pd,html
lock=json.loads((RUN/'threshold_lock.json').read_text(encoding='utf-8'));join=json.loads((RUN/'group_join_receipt.json').read_text(encoding='utf-8'));vr=json.loads((RUN/'independent_R_verification.json').read_text(encoding='utf-8'))
d=pd.read_csv(TAB/'T03_all2698_blind_predictions_and_markers.csv.gz');s=pd.read_csv(TAB/'T05_patient_state_counts_scores_depth_coverage.csv');g=pd.read_csv(TAB/'T13_group_coverage_counts.csv');q=pd.read_csv(TAB/'T12_locked_patient_eligibility_with_groups.csv');v=pd.read_csv(TAB/'T10_fixed_holdout_performance.csv');dg=pd.read_csv(TAB/'T16_seven_gene_patient_and_total_denominators.csv');mk=pd.read_csv(TAB/'T07_observed_marker_identity.csv');meta=json.loads((RUN/'prepared.json').read_text(encoding='utf-8'))
def table(x):return x.to_html(index=False,border=0,na_rep='NA',float_format=lambda z:f'{z:.4g}')
def image(n):return f'<figure><img src="../../results/figures/{TAG}/{n}.png"></figure>'
c2=int(d.state_primary.eq('C2').sum());gz=int(d.state_primary.eq('GZMK').sum());low=int((~d.high_confidence).sum());c2all=int(d['cd8_predicted.id'].eq('C2').sum());gzall=int(d['cd8_predicted.id'].eq('GZMK').sum());nd=int(dg[dg.patient=='ALL'].condition_n.iloc[0]);nraw=int(dg[(dg.patient=='ALL')&(dg['mode']=='all_winners')].condition_GZMK_n.iloc[0]);nhigh=int(dg[(dg.patient=='ALL')&(dg['mode']=='score_ge0.5')].condition_GZMK_n.iloc[0]);th=lock['C2_minimum_cells'];gate=bool(g.C2_only_ge4.all() and g.paired_ge4.all());result='达到' if gate else '未达到'
grouptext='；'.join(f"{r.group}：C2-only {r.C2_only_eligible_n}/6、配对 {r.paired_eligible_n}/6" for r in g.itertuples())
pt=s[(s['mode']=='primary_score_ge0.5')&s.state.isin(['C2','GZMK'])][['patient','state','n','total_UMI','detected_shared_genes','RNA_UMI_original_median','RNA_nFeature_original_median','cd8_prediction.score.max_median','lineage_competitor_high_n','nonT_two_gene_mixing_n']]
identity=mk[(mk.grouping=='state_primary')&mk['group'].isin(['C2','GZMK'])&mk.gene.isin('CD3D CD3E TRAC CD8A CD8B CD4 TCF7 CCR7 SELL CD44 LEF1 IL7R GZMK GZMB PRF1 NKG7 GNLY TRDC LYZ COL1A1'.split())][['group','gene','n','measured','detected_fraction','mean_raw','mean_LogNormalize10000']]
cross=pd.crosstab(d.state_primary,d['tnk_predicted.id']);c=d[d.state_primary=='C2'];conf=c.groupby(['tnk_predicted.id','lineage_competitor_high']).size().reset_index(name='n')
body=f'''<h1>GSE253903 阶段B：盲法身份与逐患者覆盖</h1><p>2026-12-08 · 仅阶段B · 完成后停止</p>
<div class="result"><b>已验证：{result}既定的每组≥4人覆盖条件。</b>固定2698 core CD8中，条件最佳标签score≥0.5为C2 {c2}个、GZMK {gz}个；全部最佳标签口径分别为{c2all}和{gzall}个，低置信{low}个。盲法锁定每状态≥{th}细胞。{grouptext}。无论覆盖是否通过，阶段C均未获授权、未启动。</div>
<h2>1. 固定输入、患者单位和盲法</h2><p>本次严格使用已审定2698 core，未扩大到extended4088。12个GSM对应12个已审定研究个体单位；clinical_patient_id的NA_NOT_LINKED不作为患者键。计算表仅有稳定匿名P01–P12，症状字段只在门槛锁定后用于人数核对。此前存在该队列历史分析，故这里指计算和门槛决策隔离，不能声称执行者从未接触过相关历史信息。</p>
<p>原本地完整raw归档已不在历史路径，残片未使用。只读核验服务器已存在的同一冻结归档（415416320 bytes，SHA256 688d00054b572a9cb65c4ba80227c99bea01e7dd5238e695804d44f613bc31ec），按2698原键提取整数counts后恢复本地；36份源文件SHA/大小与原manifest完全一致，逐细胞UMI和nFeature与原QC全部一致。没有新公共下载、QC、聚类或患者定义变更。</p>
<p>保留所有原始feature ID及每样本完整features列；dup_marked行政列与生物symbol分开。精确submitted symbol映射，重复symbol全部不进入唯一symbol映射，不去后缀、不择优。冻结父参考13777基因，实际共有{meta['shared_genes']}个；七个诊断基因均为唯一可测行。完整基因ID计数矩阵、冲突列表和所有预测分数均保存。</p>
<h2>2. 参考、参数与固定留出验证</h2><p>全T/NK父参考45820；条件纯CD8参考15973，完整C2=2153，与M1冻结名单闭合。参考包含竞争状态。seed20261208；LogNormalize10000；参考VST2000；PC1:30；PCA projection；k.anchor5、k.filter=NA、k.score30、k.weight50、sd.weight1、l2.normTRUE、annoy、n.trees50。score是转移分数，不是校准概率。</p>
<p>当前R4.6.1/Seurat5.5.1及Python成功环境已核验加载，原算法合成回执复用；新增features/七基因逻辑先在合成数据通过。共有基因与上一队列不同，固定原7供者、每标签每供者最多80细胞和相同seed/查询名单做一次回测；未扫描参数。回测是参考内部迁移性能，不等于查询细胞的独立功能确证。</p>{table(v)}
<h2>3. 匿名患者数量、分数与RNA覆盖</h2><p>下表以患者×状态为单位，主要口径score≥0.5。完整T05还保留allwinner、分数/UMI/nFeature五分位及聚合检测基因数；T14另列全部原始feature ID和symbol的覆盖。未用细胞数冒充独立患者数。</p>{table(pt)}{image('F01_patient_coverage')}{image('F06_scores_UMI_nFeature')}
<h2>4. 实测多marker与全T/NK竞争</h2><p>检出率和均值来自原始整数counts及log1p(count/原始UMI×10000)，没有插补。TCF7/CCR7/SELL/CD44、LEF1/IL7R、效应、T/CD8及竞争谱系共同描述身份，不按单基因重定义C2。与定义marker相关的核对不是独立功能验证。全T/NK冲突和非T多基因混合flag原样保留，不自动删细胞；混合flag不等于确证双细胞。</p>{image('F02_observed_marker_dotplot')}{image('F04_patient_C2_marker_dotplot')}{image('F03_full_TNK_competition')}<h3>C2主要口径的全T/NK最佳标签</h3>{table(conf)}<details><summary>C2/GZMK实测marker数值</summary>{table(identity)}</details>
<h2>5. 用户指定七基因诊断</h2><p>在原始counts中，TCF7/CCR7/SELL至少2个&gt;0，且GZMK/GZMB/PRF1/NKG7全部=0。七基因必须唯一可测，任何缺失记不可评价，不当作0。当前2698/2698细胞、12/12患者可评价。满足条件共{nd}个，其中条件最佳标签为GZMK {nraw}个，且GZMK score≥0.5的有{nhigh}个。标签未改。</p>
<p>两个不同分母：①条件且GZMK / 所有满足条件的可评价细胞（分母含低分细胞）；②条件且GZMK / 本口径所有可评价GZMK。allwinner与score≥0.5分列，分母0写NA。T17保留所有预测标签分布，T18保留条件GZMK与非GZMK分数和深度；T15为所有2698细胞原7基因counts和完整双分支预测。</p>{table(dg[dg.patient=='ALL'])}{image('F05_seven_gene_diagnostic')}<details><summary>12匿名患者诊断与正确分母</summary>{table(dg[dg.patient!='ALL'])}</details><p>这只是marker不一致质量描述，不能仅据此证明映射错误、吸附或测序深度因果；未做拟合、检验或下采样。数量为0也不能宣称排除所有吸附。</p>
<h2>6. 门槛锁定后仅连接组别人数</h2><p>锁定时间：{html.escape(lock['time'])}。≥8/≥10基于匿名数量、UMI和覆盖比较，所有状态/患者使用同一规则；无新硬阈值，无组别或表达效应驱动回调。理由：{html.escape(lock['reason'])}。锁定源表SHA和随后组别连接回执均保留。</p>{table(q[['patient','group','C2_n','GZMK_n','minimum_cells','C2_only_eligible','paired_eligible','ineligible_reason']])}{table(g)}
<h2>7. 核验、证据边界与停点</h2><p><b>已验证：</b>输入/2698原键/UMI闭合、两分支映射、固定回测、患者覆盖与七基因描述；同一执行者使用独立R算术路径完成{vr['checks']}项核验（不称外部独立审计）。原科学输入、正式标签和旧结果未改。技术修复和失败stdout/stderr保留。</p><p><b>待验证：</b>查询C2的外部功能身份及症状相关RNA效应；本次没有对此生成结果。样本单位依据已审定研究记录，未声称遗传去重。</p><p><b>计划：</b>交统筹验收本次覆盖交付；建议下一步先审阅锁定门槛、七基因诊断和竞争证据。没有自动授权阶段C或新队列。symptom_expression_test_performed=false；symptom_program_comparison_performed=false；enrichment_performed=false；stage_C_started=false。</p>
<h2>8. 可追溯交付</h2><ul>'''
for p in sorted(TAB.glob('*')):body+=f'<li><a href="../../results/tables/{TAG}/{p.name}">{html.escape(p.name)}</a></li>'
for n in ['plan.json','environment_reuse_receipt.json','prepared.json','input_recovery_receipt.json','validation_reuse_receipt.json','patient_identity_verified.json','threshold_lock.json','group_join_receipt.json','independent_R_verification.json','technical_repairs.json','delivery_QA.json','completion_receipt.json']:body+=f'<li><a href="../../results/{TAG}/run01/{n}">{n}</a></li>'
body+='</ul>'
early='TCF7 45.4% vs 15.0%、CCR7 39.0% vs 7.5%、SELL 42.6% vs 4.0%、LEF1 35.5% vs 5.0%、IL7R 95.0% vs 51.3%'
body=body.replace('<h2>5. 用户指定七基因诊断</h2>',f'<p><b>实测一致性：</b>C2对GZMK的检出率分别为{early}；GZMK基因34.0% vs 81.9%、GZMB 4.3% vs 28.0%、PRF1 7.8% vs 25.3%、NKG7 44.0% vs 87.0%。CD44两状态均常见（68.8% vs 67.0%），不视为C2特异证据。这支持条件映射群的早期/记忆样RNA特征；全T/NK最佳标签仅54/141仍为C2，44/141存在score≥0.5竞争谱系，相关不确定性完整保留，不能把141个条件C2全部称为已独立确证的纯C2。</p><h2>5. 用户指定七基因诊断</h2>')
body=body.replace('<h2>6. 门槛锁定后仅连接组别人数</h2>','<p>16个满足条件细胞的全部最佳标签为C2 15个、GZMK 1个。该GZMK细胞为P02_C0173，TCF7/CCR7/SELL原counts均为1，另四基因均0；条件分数0.600296，全T/NK最佳标签GZMK但分数0.350366，原UMI4011、nFeature1513。仅保留描述，不据此改名或推导深度因果。</p><h2>6. 门槛锁定后仅连接组别人数</h2>')
style='body{font:16px/1.8 "Microsoft YaHei",sans-serif;max-width:1420px;margin:36px auto;padding:0 24px;color:#183044}h1,h2{color:#225d77}h2{margin-top:40px}.result{background:#f5ecd9;border-left:5px solid #b47d36;padding:18px}table{border-collapse:collapse;font-size:13px;width:100%;display:block;overflow-x:auto;margin:20px 0}th,td{padding:7px 10px;border-bottom:1px solid #dce4e8;text-align:right;white-space:nowrap}th{background:#eaf1f5}img{max-width:100%;height:auto}figure{margin:24px 0}a{color:#176a92}'
(REP/'00_阶段B结果入口.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>GSE253903阶段B交付</title><style>'+style+'</style><body>'+body+'</body></html>',encoding='utf-8')
entry=f'''## 2026-12-08 GSE253903阶段B：已完成并停止，覆盖{result}每组≥4人条件

已验证：固定2698 core/12样本、源36文件SHA和逐细胞UMI/nFeature闭合，13762共有基因；完整45820 T/NK竞争与15973条件CD8（C2=2153）映射及匹配空间固定回测完成。主要口径C2={c2}、GZMK={gz}，allwinner C2={c2all}、GZMK={gzall}。盲法锁定每状态≥{th}后，{grouptext}。七基因2698细胞均可评价，满足条件{nd}，其中GZMK allwinner={nraw}、score≥0.5={nhigh}，完整分母、原counts与预测保存。R独立算术路径{vr['checks']}项通过（同一执行者，非外部审计）。

已完成：逐细胞/匿名患者数量分数覆盖、实测多marker/竞争、七基因诊断、门槛锁定与之后人数核对、6套PNG/SVG/PDF、中文HTML与QA。原本地归档缺失，经服务器同SHA冻结归档提取恢复本地；技术修复与失败证据留痕。原输入/标签/旧结果保留，未做症状表达、程序比较或富集；阶段C未授权、未启动，无论覆盖结果均停。

待验证：外部功能身份、症状RNA效应。计划：统筹验收本次阶段B；建议下一步先审阅覆盖和七基因/竞争证据，任何新阶段单独授权。

[阶段B报告](reports/GSE253903_C2阶段B身份与覆盖_20261208_v1/00_阶段B结果入口.html) · [QA](results/{TAG}/run01/delivery_QA.json) · [锁定回执](results/{TAG}/run01/threshold_lock.json)

'''
(REP/'project_current_entry.md').write_text(entry,encoding='utf-8');print('CHINESE REPORT WRITTEN')
