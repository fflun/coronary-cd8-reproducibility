"""Seal delivery and append administrative completion; no scientific computation."""
from pathlib import Path
import json,hashlib,datetime,shutil,re
import pandas as pd
R=Path(__file__).resolve().parents[1];O=R/'results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def js(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
assert not (O/'receipts/COMPLETE.json').exists()
qa=json.loads((O/'receipts/ARITHMETIC_QA.json').read_text());assert qa['status']=='PASS'
for f in ['DE_COMPLETE.json','GSEA_COMPLETE.json']:assert json.loads((O/'receipts'/f).read_text())['status']=='PASS'
note='\n补充导出修复：患者IFN长表最初由all-fit delta连接而多含1个已从排序排除的定义相关成员（128）；交付核查按冻结非定义rank过滤为每患者127，并新增一致性检查。修复前表/日志保留，fit、DE、GSEA及P/q未改变，无模型或置换重跑。\n'
with (O/'reports/RESULTS.md').open('a',encoding='utf-8') as f:f.write(note)
with (O/'reports/METHOD_REUSE_AND_CHANGES.md').open('a',encoding='utf-8') as f:f.write(note)
ev=pd.read_csv(O/'tables/background_adjudication.csv')
lines=['# 背景判读中文导读','', '本文件仅展示已冻结判读，不改变名单。原完整marker数值和逐行理由见background_adjudication.csv；百分比均是描述，无新数值门槛。','']
for d,title in [('INCLUDE','纳入mixed-memory共同背景'),('EXCLUDE','不适合该共同背景'),('PENDING','背景证据待决')]:
 z=ev[ev.M_decision==d];lines+=['## '+title,'', '；'.join(f'{x.patient}-C{x.cluster}（{x.n}细胞）' for x in z.itertuples())+'。','']
lines+=['## 判读关键区别','',
'- A-C1、B-C3：IL7R/LTB与GZMK及活化程序并存，保留较低深度/早期归巢证据较少限制；不要求纯naive/Tcm。',
'- D-C5：多个早期记忆/归巢marker与GZMK并存，接受混合背景；其19个原身份待决细胞仍不纳入。',
'- F/G/J/L相关纳入状态：记忆/存活支持与不同程度效应程序共存。J/G较成熟的状态属于本次较宽工作问题，不能声称与D完全等价。',
'- E-C0/E-C4及A/C/D的终末状态：根据GZMB、FGFBP2、GNLY、NKG7、PRF1联合程序排除，并非因GZMK或激活本身。E-C2的记忆效应证据和较少终末程序允许局部纳入。',
'- J-C4/K-C4与E-C4不因同一cluster编号作相同判断；其患者局部记忆/终末证据不同。',
'- A-C3/C-C1具有局部成组记忆证据，尽管少量仍保留。B-C1/C-C3/F-C4/K-C1/K-C3的局部证据碎片或相互冲突，背景待决；没有新增最小状态细胞数门槛。',
'- 所有判读在读取本背景AB分配前固定。随后C/K不够原配对门槛，没有扩大背景救援。','']
(O/'reports/BACKGROUND_REVIEW_ZH.md').write_text('\n'.join(lines),encoding='utf-8')
js(O/'receipts/VISUAL_QA.json',dict(status='PASS',file='figures/coverage_and_IFNgamma.png',checks=['readable axes/title/labels','no clipping','C/K failures marked','same cohort protein limitation','source/units/method/version present'],pdf='same plotting function; not separately rendered'))
admin={}
summary='''## 当前完成：2026-10-19 GSE196943 mixed-memory IFN验证

- 用户“执行”批准的背景修订已完成：原8571身份入口及R4 A228/B724标签不变，先冻结mixed-memory背景5609纳入/2950不适用/12待决，再核覆盖；8患者AB759/CU4825，rank9/df7。C/K数量不足，H/I无冻结入口，未扩池。
- 已验证：原paired edgeR拟合6083，排19个通过过滤的定义相关基因后6064全非定义检验/排序；IFNγ覆盖127/200，NES−1.513434、P0.00448166、原41家族BH q0.01248463。39集合可评、2NA；基因BH77项。未增IFN6或深度模型。
- 已验证：56 leading-edge，三队列共同LE6；8/8患者127成员的描述性中位delta为负。该描述不替代正式患者级检验；低响应不代表IFNγ分泌/因果抑制。背景是混合记忆而非纯Tcm，成熟梯度、深度、同RNA选择及上游身份限制保留。
- 原环境合成预检、1609项算术/哈希检查和PNG目视PASS；1445受保护文件SHA未变。正式AB重算0/DE1/GSEA1/SSH0；UTF-8解析、缺SciPy转现有R Matrix及IFN长表导出范围修复均留证，无科学模型重复。未安装包、未更改模型/思考/fast设置。
- [一页结果](results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1/reports/ONE_PAGE.md) · [完整结果](results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1/reports/RESULTS.md) · [背景判读](results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1/tables/background_adjudication.csv)。EXECUTION COMPLETE / QC PASS / AWAITING CONTROLLER REVIEW；无执行阻断。待验证：功能因果、成熟/深度影响、跨队列背景等价。未启动额外分析。

'''
for f in ['PROJECT_CURRENT.md','STATUS.md']:
 p=R/f;admin[f]=dict(before_final=sha(p),before_task=sha(O/'administrative_before'/f));p.write_bytes(summary.encode('utf-8')+p.read_bytes());admin[f]['after_final']=sha(p)
js(O/'receipts/ADMINISTRATIVE_CHANGES.json',admin)
shutil.copy2(Path(__file__),O/'code'/Path(__file__).name)
js(O/'receipts/COMPLETE.json',dict(time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='EXECUTION_COMPLETE_QC_PASS_AWAITING_CONTROLLER_REVIEW',AB_recomputed=0,DE_runs=1,GSEA_runs=1,SSH=0,scientific_entries_unchanged=True,checks=qa['checks'],protected_files=qa['protected_files'],models_or_settings_changed=False,technical_blockers=[],limitations='Mixed-memory state/depth/RNA selection and upstream annotation; no functional causality',outcome='IFNgamma negative NES with all41 BH support'))
# Verify local report links, then seal all delivered files (except manifest itself).
broken=[]
for p in [O/'README.md']+list((O/'reports').glob('*.md')):
 for target in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8')):
  if not target.startswith(('http:','https:','#')) and not (p.parent/target.split('#')[0]).exists():broken.append((str(p),target))
assert not broken,broken
files=[dict(path=str(p.relative_to(O)),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(O.rglob('*')) if p.is_file() and p.name!='MANIFEST.json']
js(O/'MANIFEST.json',dict(time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),files=files,file_count=len(files),all_local_report_links='PASS'))
print(json.dumps(dict(status='COMPLETE',files=len(files),manifest_sha256=sha(O/'MANIFEST.json'),checks=qa['checks']),ensure_ascii=False))
