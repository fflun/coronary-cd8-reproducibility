from pathlib import Path
import csv,json,hashlib,shutil,datetime

ROOT=Path(__file__).resolve().parents[1]
REP=ROOT/'reports/探索性研究标准对齐_20261207_v1'
REP.mkdir(exist_ok=True,parents=True)
SNAP=REP/'administrative_before';SNAP.mkdir(exist_ok=True)
TAB=ROOT/'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1'
RUN=ROOT/'results/C2_CD127_STATE_SPECIFICITY_20261206_v1/run01'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def table(name):
 with (TAB/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write_json(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
background=table('T21_patient_background_diagnostics.csv')
loo=[x for x in table('T08_leave_one_patient_out.csv') if x['endpoint']=='D_mean']
primary={x['endpoint']:x for x in table('T05_primary_effects_and_direct_interaction.csv')}
bgmodels=table('T22_archived_normalization_and_background_checks.csv')
facts={
 'patients':len(background),
 'all_median_zero':sum(float(x['isotype_all_median'])==0 for x in background),
 'target_median_zero':sum(float(x['isotype_target_median'])==0 for x in background),
 'target_median_model_status':next(x['status'] for x in bgmodels if x['model']=='archived isotype_target_median'),
 'LOO_count':len(loo),
 'LOO_effect_negative':sum(float(x['delta_HF_minus_Donor'])<0 for x in loo),
 'LOO_nominal_p_lt05':sum(float(x['p_welch'])<.05 for x in loo),
 'D_Welch_P':float(primary['D_mean']['p_welch']),
 'D_permutation_P':float(primary['D_mean']['p_studentized_permutation']),
 'D_effect':float(primary['D_mean']['delta_HF_minus_Donor']),
 'D_CI':[float(primary['D_mean'][x]) for x in ['ci_low','ci_high']],
 'C2_Welch_P':float(primary['C2_CD127_mean']['p_welch']),
 'C2_rank_P':float(primary['C2_CD127_mean']['p_mwu_exact']),
}
assert facts['patients']==25 and facts['all_median_zero']==23 and facts['target_median_zero']==25
assert facts['LOO_effect_negative']==25 and facts['LOO_nominal_p_lt05']==23
assert facts['target_median_model_status']=='NOT_ESTIMABLE_OR_INSUFFICIENT'

policy='''## 探索性研究的分析与汇报标准（2026-12-07 用户更新）

- 按探索性基础研究尺度组织证据。保留患者/样本级推断、单样本驱动和批次检查、细胞身份一致性；不以细胞级伪重复替代患者证据。
- 区分主检验、关键稳健性检查、解释性/辅助敏感性。主结果具有患者级支持、合理内部参照且效应方向稳健时，可作为“阳性探索性发现/关联”主讲，明确比较对象、效应量及区间；不要求所有合理敏感性分析都达到P<0.05，不因单个辅助P跨0.05自动否决。
- 名义P可以用于清楚指定的探索性假说；不能看完结果后只挑最小P或重新宣称前瞻预设。涉及批量基因、通路、蛋白筛查时继续按分析目的处理多重比较，并区分名义P与FDR。期刊名称不是统一的统计阈值规则。
- 协变量依据生物学/技术含义、可识别性与实际分布选择。全零、常量、秩亏项不进入可估计主模型；极稀疏且信息很少的代理变量仅作辅助诊断，不能单凭其P否决主结论。保留已完成分析及真实结果，不删除不显著表格。
- 小样本或组成标准化改变了比较对象时，解释效应与区间如何变化；它帮助区分整体群体变化与内部状态变化，不自动否定整体关联。留一法分别报告方向稳定性、效应变化与显著性稳定性，不把25/25方向一致写成25/25显著。
- 对稀有T细胞、靶向空间面板，优先考虑适配的T/TNK参考映射（label transfer）及多marker特征评分，无监督重聚类作为补充。先检查共享基因及分割/混合信号，在保留原始表达与排查记录的前提下限制干扰特征；不把删除基质基因等同于已清除污染，不按目标富集位置倒推筛选条件。
- 空间参考保留相关竞争状态，不仅含目标C2；检查映射置信度及实际测到的marker，必要时做一次与面板匹配的参考验证。映射、插补与同组定义基因评分不是彼此独立的身份验证；低置信度可待定。原规则空间早期样群不能直接改名为C2。
- 小样本、单供体、缺功能验证通常属于证据范围与常规局限，集中放在Methods/局限/后续验证计划；主图仍标实际n和统计单位。代码/数据或供者错配、伪重复、无法区分疾病与技术来源的完全混杂、细胞定义偷换等属于需要修正或限制具体结论的问题；区分“限制外推”与“推翻观察”。
- 本更新是后续工作标准及汇报口径，不自动授权新队列、改变冻结细胞名单、改写旧统计或启动空间重分析。具体分析仍按当次授权和预检要求执行。

'''
note='''# 探索性研究标准对齐与当前结果口径

2026-12-07。按用户最新要求更新工作标准；本次仅核对既有源表、核查方法依据并登记规则，没有重跑科学分析。

## 对齐后的执行方式

1. 主结果先讲清楚“比较谁、差多少、患者级证据如何”。保留单样本影响、批次及身份核对，不要求探索性结果通过所有补充模型。
2. 主检验与重要稳健性检查决定如何呈现阳性探索关联；组成、稀疏背景模型等回答解释或诊断问题。P值跨0.05本身不构成一票否决，效应方向、大小、区间和模型可解释性一起看。
3. 全零或不可估计协变量不进模型；信息稀少的代理项不作为主模型。协变量和比较对象不能按显著性反复增删。既有不显著结果保留，不改P值。
4. 小样本、单供体及缺乏功能验证放在集中的局限/验证计划中；它们限定推断范围，不自动抹掉真实观察。单供体结果称“该供体内的空间发现”，主图保留n=1；机制尚未证明不妨碍报告表型关联。

## CD127 这次应该怎么讲

**在当前冠脉队列中，观察到心衰相关的 C2 相对 GZMK 状态 CD127 差值下降，是有患者级支持、值得主讲的阳性探索性关联。**

- 统计单位：5名供体、20名心衰；完整C2为主。每人先算C2−GZMK，再比较组间。
- 效应−0.435 CLR，95%CI[−0.790,−0.080]；主Welch P=0.0231，穷举置换P=0.0323。
- 留一法：25/25效应方向相同、23/25名义P<0.05。准确表述为“方向稳健，显著性并非每次保留”。GZMK是同患者参照，不是另一批独立患者的重复验证。
- 完整C2本身仍是下降方向，但旧秩和P=0.0423、均值Welch P=0.0947；这两个结果继续保留。不能把“相对参照的差值下降”改写成“已证明每一种C2都特异性下降”。
- 组成标准化后的相对差异减弱，用于讨论变化可能来自整体群体组成或内部状态。该分析使用同一批23人，不是按P值挑子群；它不自动否定原25人的整体关联，也不证明组成解释了全部变化。

## 阴性对照字段的事实纠正

| 字段 | 实际情况 | 处理与地位 |
|---|---|---|
| isotype_target_median | 25/25为0 | 已被代码标为不可估计，没有得到可用调整P值 |
| isotype_all_median | 23/25为0；仅sample25、sample38非零 | 并非全零，但信息集中在两人；且来自全来源细胞摘要，属于弱辅助背景诊断，P=0.098不承担否决主结果的作用 |
| isotype_target_q95 | 有跨样本变化，来自历史CD8入口 | 辅助背景调整P=0.021；也不等于当前C2逐细胞背景已验证 |

此前汇报把这些辅助模型与主检验并列得过重，容易让人误以为任何一个不显著就会让整个发现失效。后续调整展示层级，历史数据与统计保留。

## 空间方法如何调整

下一次已授权空间分析时，优先以冻结主队列的T/TNK参考及C2定义做映射，保留CD4、NK、初始/记忆和效应等竞争状态。使用空间实际覆盖的基因；屏蔽明确干扰特征不等于确认所有混合信号都是污染，原始表达及分割证据仍保留。

先根据参考相似度和多marker获得预测标签/状态分数，核对可信度和实际测得的表达，再接回冻结的区域对照。区域标签不参与身份确定；不使用插补出的marker反过来当成独立确证。全探针无监督重聚类仅作为补充诊断，不能凭未出现独立簇认定目标不存在。也不能保证换用映射就一定能识别C2。

参考映射属于已有成熟方法，而非为了让本项目出现阳性临时发明的方法：

- [Seurat官方参考映射教程](https://satijalab.org/seurat/articles/integration_mapping.html)：给出预测标签、预测分数和marker检查；映射不必改写原始查询表达。具体版本/维度/特征须在实施时对齐本项目面板和已验证环境，不直接复制教程全部参数。
- [Mantri等，Nature Communications 2021，PMID33741943](https://pubmed.ncbi.nlm.nih.gov/33741943/)：鸡胚心脏scRNA与空间整合和细胞谱系空间定位，原文展示label-transfer预测分数。可参考方法思路；物种、组织阶段和空间分辨率不同，不能照搬其细胞定义来认定成人冠脉C2。
- [Chan等，Nature Cardiovascular Research 2025，PMID41184578](https://pubmed.ncbi.nlm.nih.gov/41184578/)：小鼠心脏损伤的单细胞与高分辨率空间整合，使用NiCo进行空间细胞注释。说明心血管空间研究可借助参考信息定位细胞；不是本项目C2身份或功能的直接证据。

以上文献支持分析方式，不代表Circulation/Nature Communications/ATVB有统一的“名义P<0.05即可认证”规则。

## 已验证、待验证、计划

**已验证**：本页引用的CD127主结果、25次留一法、阴性背景分布及不可估计标记，均回到本地源表核实；项目规则及当前口径已登记。未修改既有表格、图件、名单、注释与PPT。

**待验证**：C2在独立冠脉供者中的重复、空间细胞与C2的身份对应、IL-7功能。它们分别对应外部重复、空间定位和机制阶段，不是本次探索性关联的前置一票否决项。

**计划**：后续CD127主讲使用阳性探索性关联口径；空间任务按本页参考映射优先方案制定具体实施参数，仍需遵守相应任务授权，当前没有启动。

建议下一步：把CD127主结果放回汇报主线，组成与背景结果留在补充解释；下一项空间任务以参考映射和实测marker核对为主。
'''
(REP/'标准与本项目解释.md').write_text(note,encoding='utf-8')

protected=json.loads((RUN/'delivery_manifest.json').read_text(encoding='utf-8'))
protected_checks=[{'path':x['path'],'recorded_sha256':x['sha256'],'before_sha256':sha(x['path'])} for x in protected]
assert all(x['recorded_sha256']==x['before_sha256'] for x in protected_checks),'Prior delivery drift requires inspection'
changes=[]
def admin(name,text,mode,marker):
 path=ROOT/name;old=path.read_bytes()
 if marker.encode('utf-8') in old:return
 backup=SNAP/name
 assert not backup.exists(),str(backup)
 shutil.copy2(path,backup)
 bom=b'\xef\xbb\xbf' if old.startswith(b'\xef\xbb\xbf') else b''
 body=old[len(bom):]
 new=bom+text.encode('utf-8')+body if mode=='prepend' else old+b'\n\n'+text.encode('utf-8')
 path.write_bytes(new)
 changes.append({'path':str(path),'before_sha256':sha(backup),'after_sha256':sha(path),'operation':mode,'snapshot':str(backup)})
admin('AGENTS.md',policy,'append',policy.splitlines()[0])
entry='''## 2026-12-07 探索性研究标准与汇报层级更新

用户授权更新后续标准：保留患者级、单样本驱动、批次及身份核查；不要求所有辅助敏感性P均<0.05，不把小样本、单供体或缺机制自动作为否定观察的依据。主结果、必要稳健性、组成/背景解释分层呈现；空间优先适配的T/TNK参考映射及多marker核对，不以全探针无监督分簇成功作为唯一身份门槛。细则已附于AGENTS.md。

已验证：CD127的患者内C2−GZMK差值，5供体/20心衰，效应−0.435，95%CI[−0.790,−0.080]，P=0.0231、置换P=0.0323，留一法25/25方向一致、23/25 P<0.05。定位为“有患者级支持的阳性探索性关联”。isotype_all_median并非全零，而是23/25零；全零target_median已被代码跳过。稀疏全来源背景调整仅为弱辅助诊断，不承担主结果否决作用。组成敏感性保留，用于解释整体与内部状态变化，不撤销主观察。

待验证：独立供者重复、空间C2对应及IL-7功能。计划：后续按上述层级汇报；空间按参考映射优先方案设计。此次仅标准/口径登记和既有表核对，没有重算、删除非显著结果、改P值、改细胞名单或启动新队列/空间任务。

[标准与本项目解释](reports/探索性研究标准对齐_20261207_v1/标准与本项目解释.md) · [事实核对与行政变更回执](reports/探索性研究标准对齐_20261207_v1/核对与变更回执.json)

'''
admin('PROJECT_CURRENT.md',entry,'prepend',entry.splitlines()[0])
admin('STATUS.md',entry,'append',entry.splitlines()[0])
for x in protected_checks:
 x['after_sha256']=sha(x['path']);x['unchanged']=x['before_sha256']==x['after_sha256'];assert x['unchanged']
write_json(REP/'核对与变更回执.json',{'status':'PASS','client_date':'2026-12-07','scope':'Authorized prospective standards and reporting hierarchy update; read-only existing-result verification, no scientific rerun','verified_facts':facts,'administrative_updates':changes,'protected_previous_deliverables':protected_checks,'old_scientific_outputs_changed':False,'new_spatial_analysis_started':False,'note_path':str(REP/'标准与本项目解释.md')})
print(json.dumps({'status':'PASS','facts':facts,'admin_files_changed':len(changes),'previous_deliverables_preserved':len(protected_checks),'note':str(REP/'标准与本项目解释.md')},ensure_ascii=False))
