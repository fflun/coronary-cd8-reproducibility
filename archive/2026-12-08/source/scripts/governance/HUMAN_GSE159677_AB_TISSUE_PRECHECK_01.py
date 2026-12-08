"""Input-only preparation. Does not normalize, z-score, assign AB, or fit/test."""
from pathlib import Path
import sys,json,hashlib,ast
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages'))
import pandas as pd
import numpy as np
OUT=ROOT/'reports/planning/HUMAN_GSE159677_AB_TISSUE_PRECHECK_20261020_v1'
if OUT.exists():raise RuntimeError('Precheck exists; inspect before repeating')
OUT.mkdir(parents=True)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
paths={
 'definition_cache':'results/HUMAN_GSE159677_UP32_READINESS_01_v1/fixed_CD8_program_counts.csv',
 'definition_mapping':'results/tables/HUMAN-GSE159677-UP32-READINESS-01_v1_gene_mapping.csv',
 'ifn_cache':'results/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01_v1/tables/cell_IFN_raw_counts.csv.gz',
 'metadata':'results/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01_v1/tables/cell_metadata.csv',
 'tissue_counts':'results/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01_v1/tables/data_access_and_composition.csv',
 'frozen_sets':'results/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01_v1/inputs/FROZEN_SIX_SETS.json',
 'transfer_code':'scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py',
 'transfer_spec':'results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_design_spec_v1.json',
 'original_lock':'reports/tasks/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_method_lock_v1.md',
 'original_code':'scripts/atlas/HUMAN_GSE253903_PhaseCD_v1.py',
 'recent_summary_code':'scripts/governance/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01.py',
 'AB_audit':'reports/planning/HUMAN_CD8_GSE196943_REFERENCE_SCALE_REVIEW_01_v1/AB_FOUR_LAYER_AUDIT.md',
 'current':'PROJECT_CURRENT.md','status':'STATUS.md'}
before={k:dict(path=v,sha256=sha(ROOT/v),bytes=(ROOT/v).stat().st_size) for k,v in paths.items()}
spec=json.loads((ROOT/paths['transfer_spec']).read_text(encoding='utf-8-sig'))
genes=spec['memory8']+spec['effector4']+spec['cytotoxic4'];assert len(genes)==len(set(genes))==16
d=pd.read_csv(ROOT/paths['definition_cache']);f=pd.read_csv(ROOT/paths['ifn_cache']);meta=pd.read_csv(ROOT/paths['metadata'])
columns=['barcode','patient','tissue','GSM','final_low_level_celltypes','counts_total','nFeature']
assert len(d)==len(f)==len(meta)==6450 and all(x.barcode.is_unique for x in [d,f,meta])
for c in columns:assert np.array_equal(d[c],f[c]) and np.array_equal(d[c],meta[c]),c
assert set(d.patient)=={'Patient_1','Patient_2','Patient_3'} and set(d.tissue)=={'PA','AC'}
for p,a in d.groupby('patient'):assert set(a.tissue)=={'PA','AC'}
mapping=pd.read_csv(ROOT/paths['definition_mapping']).set_index('gene')
assert all(g in d and mapping.loc[g,'n_rows']==1 for g in genes)
raw=d[genes].to_numpy();assert np.isfinite(raw).all() and (raw>=0).all() and np.equal(raw,np.floor(raw)).all()
assert (d.counts_total>0).all() and (raw.sum(axis=1)<=d.counts_total).all()
shared=sorted(set(genes)&set(f.columns))
for g in shared:assert np.array_equal(d[g],f[g])
# Copies of existing values only. No arithmetic normalization or score invocation.
d[columns+genes].to_csv(OUT/'DEFINITION16_COUNTS_EXISTING.csv.gz',index=False,compression='gzip')
bridge=meta.copy();bridge['definition_cache_row_0based']=range(len(d));bridge['ifn_cache_row_0based']=range(len(f))
bridge['AB_label_status']='NOT_PREVIOUSLY_LOCATED_NOT_GENERATED'
bridge.to_csv(OUT/'INPUT_BRIDGE.csv',index=False,encoding='utf-8-sig')
coverage=pd.DataFrame([dict(gene=g,exact_source_rows=int(mapping.loc[g,'n_rows']),cached_column=True,nonzero_CD8_cells=int((d[g]>0).sum()),n_unique_raw_values=int(d[g].nunique()),direct_AB=g in set(spec['memory8']+spec['terminal2']),scoring_performed=False) for g in genes])
coverage.to_csv(OUT/'DEFINITION_GENE_COVERAGE.csv',index=False,encoding='utf-8-sig')
access=pd.read_csv(ROOT/paths['tissue_counts'])
counts=access.pivot(index=['patient','tissue'],columns='state',values='n_cells').reset_index()
counts['A']=pd.NA;counts['B']=pd.NA;counts['AB']=pd.NA;counts['reference_CU']=pd.NA
counts['reason']='NO_EXISTING_AB_LABELS_LOCATED; NOT_ZERO'
counts.to_csv(OUT/'PATIENT_TISSUE_COUNTS.csv',index=False,na_rep='NA',encoding='utf-8-sig')
four=pd.DataFrame([dict(patient=p,all_CD8_both_tissues=len(a),AC_AB=pd.NA,AC_reference=pd.NA,PA_AB=pd.NA,PA_reference=pd.NA,four_cell_coverage='NOT_EVALUATED_NO_LABELS',old_paired_model_eligibility='NOT_ELIGIBLE_COHORT_N3_LT6_REGARDLESS_OF_CELL_COUNTS') for p,a in d.groupby('patient')])
four.to_csv(OUT/'FOUR_CELL_READINESS.csv',index=False,na_rep='NA',encoding='utf-8-sig')
source=(ROOT/paths['transfer_code']).read_text(encoding='utf-8-sig');tree=ast.parse(source)
funcs=[dict(function=n.name,start=n.lineno,end=n.end_lineno,source_sha256=before['transfer_code']['sha256'],executed=False) for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ['z_scores','assign_layers','independent_labels','eligible']]
(OUT/'REUSABLE_FUNCTIONS.json').write_text(json.dumps(funcs,indent=2),encoding='utf-8')
report='''# GSE159677候选状态三问题：接入前核查

2026-10-20。READ-ONLY FEASIBILITY + EXISTING-VALUE INPUT PREPARATION / NO AB ASSIGNMENT / NO MODEL。

**已验证：本轮检索的本地GSE159677任务、完成报告、脚本、结果目录和小表中，未找到已执行冻结A/B规则的标签表或score/AB完成回执。** 已有五个结果目录分别为可测性、记忆程序、UP32准备、UP32组织情境、IFN组织情境，均没有候选标签结果；已有报告明确未转移A/B。不是“AB为0”。本轮没有生成标签。

## 已有输入与计数

- 全部作者CD8=6,450，TEM=5,505、TEFF=945；PA/AC为Patient_1 122/1,312，Patient_2 882/2,904，Patient_3 188/1,042。
- TEM PA/AC=35/1,149、774/2,723、43/781；TEFF=87/163、108/181、145/261。作者标签不是纯中央记忆的证明。
- AB/CU的患者×组织计数、AB/CD8比例及四格资格当前均NA（未赋标签），不能以整体组织>=20替代AB与参照覆盖。
- 旧252基因小缓存已含全部16个ABCU定义基因，每个为原矩阵精确唯一symbol、均有非零记录；AB直接依赖其中10个。不需要再次读完整RDS提取这些基因。
- 已与最新IFN小缓存逐行核对6,450条barcode/患者/组织/GSM/作者状态/全基因UMI/nFeature，完全一致；共同定义基因SELL、CCL5计数一致。INPUT_BRIDGE与DEFINITION16_COUNTS_EXISTING仅复制已有值，未归一化、z-score、算分位数或赋层。
- IFN沿用224联合成员及原缺失：MARCHF1/WARS1无同名行，SOD2多行NA；不新增同义名规则。源raw_counts继承Cell Ranger aggr mapped-depth归一化。

## 规则来源与分组范围必须区分

原253903 PhaseCD method lock按同GSM core计算Q50/Q75；直接把GSE159677六个GSM塞入该旧接口会分别按AC/PA定阈值，和比例问题冲突，不能照搬。

可复用的既有患者迁移实现为scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py：z_scores第54–58行，assign_layers第60–89行，标量核验第91–117行；配套设计明确WITHIN_PATIENT_ALL_FIXED_NONMAIT_ENTRY_NOT_STATE。这是已经在其他队列使用的患者语义，并非本轮发明的按组织重筛规则。

若统筹锁定GSE159677的全部6,450现有作者CD8为入口，应沿用以下语义：

1. 每细胞log1p(10,000×原计数/全部33,538基因总UMI)，分母直接用已有counts_total，不能用16或224基因和。
2. 每基因z均值/样本SD(ddof=1)来自全部6,450入口，等细胞权重；不是每组织、每患者或每TEM/TEFF分别z，也不是等患者标准化。实际数值尚未计算。零方差按原迁移函数停止，不为保证候选出现而改规则。
3. Q50/Q75为每患者两组织合并的全部入口，linear/type7。三患者参考范围分别1,434、3,786、1,230个细胞；不能以GSM、sample_id(P1_H/P1_D等)、组织或TEM/TEFF作分位数group。
4. 先一次固定A/B/C/U，再按AC/PA和已锁定背景展示；不在背景内重定top quartile。由于多条件和ties，AB比例也不是强制25%。

注意：以上是对已存在代码语义的可迁移核查，不是GSE159677已经执行的标准化/标签结果。GSE246315的作者IL7R-naive背景及12,818入口数量不能迁移为GSE159677的细胞背景；原253903的HOLD_C6也不是本队列已有标签。

## 三个问题的最小适配与未决项

|问题|可以立即复用的输入/代码|待锁定或缺失|
|---|---|---|
|AB/CD8的AC−PA比例|现有全部CD8分母、患者组织桥；既有患者语义的AB函数|尚无AB标签；先锁定全入口与一次性迁移执行，不按组织重新定阈值|
|AB内IFN读数及并列参照|已冻结成员、完整逐细胞计数与全基因UMI；原log1p(CP10K)逐基因median/mean/检出率汇总可加固定layer分组|AB/CU条码尚无；参照背景尚未审定；不自动新增IFN程序评分或沿用UP32评分|
|(AB−CU)_AC−(AB−CU)_PA|若四格可评价，可对同一患者、同一成员、同一汇总尺度作差值的差值；不需要伪增患者数|四格数量当前未知；具体背景、描述性资格和任何新推断模型尚未锁定；不是自然实验因果DiD|

旧患者配对AB流程要求每组AB>=5、CU>=10且至少6患者；GSE159677只有3患者，因此无论四格细胞数如何都不能沿用其正式推断资格。原组织全CD8路线的>=20规则不自动变成新AB四格门槛。本轮仅列旧门槛与未知，不放宽、不生成新模型。

参照可比性未获充分确认：全入口C+U将混合TEM/TEFF且组织组成差异大；仅凭TEM标签不能声称纯Tcm或全部记忆成熟度匹配。现有记忆8、terminal/effector定义成员可供背景审阅，但未作新状态筛选。若需限制同标签背景，应先锁定生物学问题/背景，再保持全入口已赋标签不变；不可根据IFN方向或候选数量选择背景。

## 做过与未做过

已做：小文件清点、源代码静态检查、现成标签/列结构核查、16基因覆盖、缓存条码及分母闭合、复制现有输入与未知四格模板。最新IFN结果可复用，未重算旧结果。

未做：真实归一化/标准化、分位数、AB赋层、AB比例、AB内IFN、差值的差值、模型/评分/检验、RDS重读、网络/邮件/上传。文献方法由父任务补充，本核查不声称已用原作者方法。模型/思考/fast未改。

无权限或技术阻断。科学停点是尚无冻结AB标签及本队列参照/四格分析规格；等待统筹结合文献锁定最小适配。本轮不修改PROJECT_CURRENT、STATUS、任何旧结果、第三步或EF。
'''
(OUT/'PRECHECK.md').write_text(report,encoding='utf-8')
for k,r in before.items():assert sha(ROOT/r['path'])==r['sha256'],r['path']
receipt=dict(time=datetime.now(timezone.utc).isoformat(),status='INPUT_PREP_COMPLETE_NO_AB_RUN',n_cells=6450,definition_genes=16,all_definition_genes_exact_unique=True,patient_reference_sizes=d.groupby('patient').size().to_dict(),metadata_identity=True,shared_count_genes=shared,normalization_runs=0,z_score_runs=0,AB_assignment_runs=0,models=0,large_object_reads=0,source_files=before,all_source_hashes_unchanged=True)
(OUT/'RECEIPT.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in receipt.items() if k!='source_files'},ensure_ascii=False,indent=2));print(OUT)
