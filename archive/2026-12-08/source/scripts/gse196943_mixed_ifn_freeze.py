"""Versioned qualitative background adjudication before reading AB allocation.
Reuses R4 membership and R3/R4 descriptive evidence; no new scoring/classifier.
"""
from pathlib import Path
import json,hashlib,datetime,shutil,sys
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
OLD=ROOT/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1'
OUT=ROOT/'results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def js(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
assert not (OUT/'receipts/BACKGROUND_FREEZE.json').exists(),'Frozen run: no repeat adjudication'
for s in ['inputs','receipts','tables','reports','code','logs','preflight','administrative_before']: (OUT/s).mkdir(parents=True,exist_ok=True)
for f in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:
 if not (OUT/'administrative_before'/f).exists():shutil.copy2(ROOT/f,OUT/'administrative_before'/f)
js(OUT/'receipts/AUTHORIZATION.json',dict(time_UTC=now(),user_evidence='Sentinel_d28d458ef83c8191a2eb5db2d7e12e25: 执行',scope='Approved mixed-memory adjudication within frozen8571, reuse R4 labels; AB5/CU10/pairs6/df5; conditional paired edgeR + original41; no IFN6/depth/new labels',settings_changed=False))
# Snapshot every file named by the frozen root/R1-R4 manifests, plus local retained objects.
protected={}
for base in [OLD]+[OLD/f'R{i}' for i in range(1,5)]:
 mf=base/'MANIFEST.json';d=json.loads(mf.read_text(encoding='utf-8-sig'));entries=d if isinstance(d,list) else d.get('files',[])
 for e in entries:
  p=base/e['path']
  if p.is_file():protected[str(p.relative_to(ROOT))]=dict(bytes=p.stat().st_size,sha256=sha(p))
 protected[str(mf.relative_to(ROOT))]=dict(bytes=mf.stat().st_size,sha256=sha(mf))
for e in json.loads((OLD/'R3/local_retention/receipts/COMPLETE.json').read_text(encoding='utf-8'))['files']:
 p=OLD/'R3/local_retention/objects'/e['relative_path']
 if not p.exists():p=OLD/'R3/remote'/e['relative_path']
 s=sha(p);assert s==e['sha256'];protected[str(p.relative_to(ROOT))]=dict(bytes=p.stat().st_size,sha256=s)
source=ROOT/'results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1'
for f in ['code/paired_core.R','code/cai_runGSEA_adapted.R','code/original_paired_v1b.R','inputs/gene_sets41.json','inputs/core17.csv','inputs/GSE246315/definition.csv']:
 p=source/f;protected[str(p.relative_to(ROOT))]=dict(bytes=p.stat().st_size,sha256=sha(p));shutil.copy2(p,OUT/('code' if f.startswith('code') else 'inputs')/p.name)
js(OUT/'inputs/PROTECTED_BEFORE.json',protected)
for f in ['REVISION_DRAFT.md','AB_FOUR_LAYER_AUDIT.md','SOURCE_EVIDENCE.csv']:
 shutil.copy2(ROOT/'reports/planning/HUMAN_CD8_GSE196943_REFERENCE_SCALE_REVIEW_01_v1'/f,OUT/'inputs'/f)
shutil.copy2(Path(__file__),OUT/'code'/Path(__file__).name)
# Decisions are explicit manual assessments of all 31 patient-state units, not numerical cutoffs.
# No AB table or IFN results are read in this program.
D={
('A',1):('INCLUDE','IL7R/LTB/BCL2 memory with S100A4/CXCR4/activation cluster context; GZMK/CCL5 effectors coexist, limited coordinated terminal program; lower CD8 depth confidence retained'),
('A',3):('INCLUDE','TCF7/LEF1/CCR7/SELL plus IL7R/LTB support early-memory overlay within mixed state; sparse local unit, no new cell gate'),
('A',6):('EXCLUDE','FGFBP2/GNLY/NKG7/PRF1 terminal-cytotoxic context dominates; IL7R alone does not establish common memory background'),
('A',7):('EXCLUDE','Coherent GZMB/FGFBP2/NKG7/PRF1 terminal-cytotoxic program; weak homing and memory support relative to effectors'),
('B',1):('PENDING','Only three local members with fragmentary CCR7/IL7R/LTB/MAL and GNLY evidence; no stable local state conclusion, no numerical minimum imposed'),
('B',3):('INCLUDE','IL7R/LTB and GZMK mixed-memory/activation pattern; low terminal FGFBP2/GNLY relative to GZMK; ribosomal/depth bias and sparse early-memory evidence explicitly retained'),
('B',6):('EXCLUDE','Local cytotoxic GZMB/NKG7/PRF1 evidence without memory program; agrees with parent cytotoxic state'),
('C',1):('INCLUDE','TCF7/SELL/IL7R/LTB with GZMK and low terminal evidence; small local unit within memory parent state, no purity claim'),
('C',3):('PENDING','Small heterogeneous unit: memory LTB/SELL/TCF7 with GNLY/GZMB; local state boundary remains uncertain'),
('C',6):('EXCLUDE','GZMB/FGFBP2/NKG7/PRF1 coordinated terminal-cytotoxic state despite some IL7R'),
('C',7):('EXCLUDE','Local GZMB/NKG7/PRF1 without memory support in cytotoxic parent state'),
('D',5):('INCLUDE','TCF7/LEF1/CCR7/SELL/MAL/IL7R/LTB/BCL2 memory with GZMK/PRF1 and activation; terminal FGFBP2/GZMB limited; D-only is not an exclusion; 19 identity-pending cells stay out'),
('D',9):('EXCLUDE','GNLY/GZMB/FGFBP2/NKG7/PRF1 coherent strong terminal-cytotoxic program; SELL alone does not override it'),
('E',0):('EXCLUDE','IL7R/TCF7 present but GZMB/FGFBP2/GNLY/PRF1/NKG7 jointly strong; local terminal-effector state, not rejected for GZMK'),
('E',2):('INCLUDE','TCF7/CCR7/IL7R and GZMK memory-effector pattern, limited terminal GNLY/FGFBP2/GZMB; heterogeneous T/CD8 depth retained'),
('E',4):('EXCLUDE','IL7R mixed with coherent GNLY/GZMB/FGFBP2/PRF1 cytotoxic program; parent descriptive GNLY/activation markers agree'),
('F',0):('INCLUDE','TCF7/CCR7/SELL/IL7R/LTB/BCL2 memory plus GZMK effectors; low FGFBP2/GNLY, not pure Tcm'),
('F',2):('INCLUDE','TCF7/IL7R/LTB/BCL2 and GZMK with KLF2/TXNIP context; terminal program not dominant; existing ambient/immunoglobulin context acknowledged, R4 identity unchanged'),
('F',4):('PENDING','Two local members with memory RNA but missing local TRAC/CD8 evidence and discordance with cytotoxic parent state; identity remains included, background unresolved'),
('G',0):('INCLUDE','TCF7/IL7R/LTB/BCL2 plus GZMK supports mixed memory with intermediate cytotoxic overlay; no coordinated extreme terminal state; mature gradient retained'),
('G',2):('INCLUDE','IL7R/LTB/BCL2 plus GZMK and limited FGFBP2/GNLY support memory-effector background; homing sparse'),
('J',0):('INCLUDE','TCF7/SELL/IL7R/LTB/BCL2 plus GZMK supports mixed-memory continuum with substantial cytotoxic overlay; broader than early Tcm, not made equivalent to D state'),
('J',2):('INCLUDE','TCF7/IL7R/BCL2/GZMK with low FGFBP2/GNLY supports memory-effector state despite GZMB/PRF1'),
('J',4):('INCLUDE','TCF7/IL7R/LTB/BCL2/GZMK local memory evidence, low FGFBP2 and less GNLY than E-C4; local evidence overrides shared cluster number'),
('K',0):('EXCLUDE','Broad GNLY/GZMB/FGFBP2/NKG7/PRF1 terminal-effector evidence and scant early/homing support; IL7R/LTB alone insufficient'),
('K',1):('PENDING','Single cell with CCR7/IL7R/LTB and GNLY/NKG7; cannot establish stable mixed-memory local state'),
('K',2):('INCLUDE','TCF7/IL7R/LTB/BCL2/GZMK memory-effector evidence with absent FGFBP2; local depth and small state uncertainty retained'),
('K',3):('PENDING','No assessed T/CD8/memory panel signal in local member; retains original identity label but background unresolved'),
('K',4):('INCLUDE','IL7R/LTB/BCL2/TCF7/GZMK with limited GZMB/FGFBP2/GNLY supports local mixed-memory state despite parent cytotoxic label'),
('L',0):('INCLUDE','TCF7/CCR7/SELL/IL7R/LTB/BCL2 with GZMK, low FGFBP2/GNLY supports memory-effector mixture'),
('L',2):('INCLUDE','TCF7/LEF1/SELL/IL7R/LTB/BCL2 with GZMK and little terminal program supports memory-effector state')}
ev=pd.read_csv(OLD/'R4/tables/patient_state_evidence.csv');ev=ev[ev.identity_decision=='INCLUDE'].copy()
assert set(zip(ev.patient,ev.cluster))==set(D)
ev['M_decision']=[D[(p,k)][0] for p,k in zip(ev.patient,ev.cluster)]
ev['M_reason']=[D[(p,k)][1] for p,k in zip(ev.patient,ev.cluster)]
ev['decision_basis']='Joint memory/homing/survival and effector/terminal panels + R3 descriptive markers; percentages descriptive, no numeric gate'
ev.to_csv(OUT/'tables/background_adjudication.csv',index=False,encoding='utf-8-sig')
m=pd.read_csv(OLD/'R4/tables/identity_include_members.csv');assert len(m)==8571 and m.cell_key.is_unique
m=m.merge(ev[['patient','cluster','M_decision','M_reason']],on=['patient','cluster'],validate='many_to_one')
m.to_csv(OUT/'tables/all8571_background_ledger.csv',index=False,encoding='utf-8-sig')
mem=m[m.M_decision=='INCLUDE'];mem[['cell_key','patient','cluster','M_decision','M_reason']].to_csv(OUT/'tables/frozen_background_M.csv',index=False,encoding='utf-8-sig')
criteria='''# Mixed-memory共同背景：结果前冻结

批准问题：在同患者预先审定的mixed-memory CD8工作背景内，现成RNA A+B相对C+U的非定义转录程序差异。背景供两arm共同进入，不为CU单独认证阴性身份。

固定8571身份入口及R4标签；按患者×R3既有状态全部31单元人工审阅。联合T/CD8上下文、TCF7/LEF1/CCR7/SELL/IL7R/LTB/MAL/BCL2记忆归巢存活、GZMK/CCL5/NKG7/PRF1效应以及GZMB/FGFBP2/GNLY终末程序判断；R3描述marker提供激活/状态上下文。无检出百分比硬线，无新cluster或逐细胞memory门。低深度、少数局部成员及activation为不确定性说明，不统一排除。

纳入记忆与效应共存但仍有成组记忆支持的工作状态；较成熟J/G状态保留为混合背景的一部分，不声称与D的早期状态等价。排除联合强终末程序占主的局部状态；只有IL7R或GZMK不能充分纳入。局部证据相互冲突或无法建立稳定状态者PENDING。不因数量或IFN结果扩大背景。没有重新打开R4身份139排除/670待决。

本判读未读取逐状态AB数量或新IFN结果。已有R3描述marker表包含IFN相关基因；其存在不用于M决定，无新增AB对比结果可供选择。判读字典先写入代码，M名单及SHA冻结之后才读取R4标签核覆盖。

依据：已核Barcia Duran2024多marker/再分群验证框架、Galletti2020早期记忆可含GZMK程序，详见inputs/SOURCE_EVIDENCE.csv及REVISION_DRAFT.md。Depuydt2020 PMC7641189本次访问返回reCAPTCHA；未绕过/重试，未升级为本次全文核验，不依赖其新增阈值。

5/10/6、满秩且df>=5是项目预设；通过后仅一个主paired edgeR模型及原41GSEA，IFNgamma使用all41 eligible有限P BH；无IFN6、无深度协变量。背景非纯Tcm/Tpex，相关程序、成熟梯度与RNA选择依赖仍存在。
'''
(OUT/'reports/BACKGROUND_CRITERIA.md').write_text(criteria,encoding='utf-8')
js(OUT/'receipts/BACKGROUND_FREEZE.json',dict(time_UTC=now(),status='FROZEN_BEFORE_AB_COVERAGE',entry_n=8571,units=len(ev),M_n=len(mem),decision_counts=m.M_decision.value_counts().to_dict(),membership_sha256=sha(OUT/'tables/frozen_background_M.csv'),adjudication_sha256=sha(OUT/'tables/background_adjudication.csv'),criteria_sha256=sha(OUT/'reports/BACKGROUND_CRITERIA.md'),AB_allocation_read=False,new_IFN_read=False,thresholds=dict(AB=5,CU=10,patients=6,df=5)))
js(OUT/'inputs/CONFIG.json',dict(task=OUT.name,approved=True,background_frozen=True,comparison='AB_minus_CU_within_frozen_M',minimum_AB=5,minimum_CU=10,minimum_patients=6,minimum_df=5,filter=dict(min_count=10,min_total_count=15,large_n=10,min_prop=.7),design='~patient_unit+candidate_status',seed=25390341,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,family='original41 eligible finite P BH; IFNgamma uses all41',IFN6=False,depth_covariate=False,workers=1,internal_threads=1,memory_budget_GiB=4,memory_hard_limit=False,serial_reason='One primary model; sequential dependency and avoid duplicate large object loads',versions=dict(edgeR='4.8.2',limma='3.66.0',statmod='1.5.2',fgsea='1.36.2',BiocParallel='1.44.0')))
print(json.dumps(dict(background_frozen=True,M_n=len(mem),counts=m.M_decision.value_counts().to_dict(),protected_files=len(protected)),ensure_ascii=False))
