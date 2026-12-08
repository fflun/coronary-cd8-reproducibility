from common import *
import shutil,re,datetime
import pandas as pd
assert not CONDITIONAL
cond=RUN/'conditional_CD8';ctab=TAB/'conditional_CD8';cfig=FIG/'conditional_CD8'
assert json.loads((RUN/'independent_R_verification.json').read_text())['pass']
assert json.loads((cond/'independent_R_verification.json').read_text())['pass']
checks=[]
for row in pd.read_csv(RUN/'input_manifest.csv').to_dict('records'):
 checks.append(dict(path=row['path'],sha256=sha(row['path']),unchanged=sha(row['path'])==row['sha256']))
prior=ROOT/'reports/C2身份与生信论文定位_20261208_v1/evidence/source_manifest.json'
for row in json.loads(prior.read_text(encoding='utf-8')):
 if 'M1_pure_cells_6state' in row['path'] or 'M1_four_definitions' in row['path']:
  p=ROOT/row['path'];checks.append(dict(path=str(p),sha256=sha(p),unchanged=sha(p)==row['sha256']))
ex=json.loads((RUN/'inputs/export_done.json').read_text());assert sha(RUN/'inputs/reference_counts.rds')==ex['counts_sha256'];assert sha(RUN/'inputs/reference_metadata.csv')==ex['metadata_sha256']
for r,t in [(RUN,TAB),(cond,ctab)]:
 idn=json.loads((r/'identity_frozen.json').read_text());assert sha(t/'T08_cell_RNA_identity_and_old_rule.csv.gz')==idn['identity_sha256']
assert all(c['unchanged'] for c in checks)
pd.DataFrame(checks).to_csv(RUN/'protected_sources_after.csv',index=False,encoding='utf-8-sig')
prot=json.loads((cond/'protein_done.json').read_text());identity=json.loads((cond/'identity_frozen.json').read_text());main=prot['primary']
assert main['n']==4 and main['positive_patients']==4
pathfig='../../results/figures/GSE253902_C2_CD127_20261208_v1/conditional_CD8/'
html='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>六人颈动脉C2与CD127</title><style>body{max-width:1200px;margin:36px auto;padding:0 24px;font:17px/1.75 "Microsoft YaHei",sans-serif;color:#172b3a}h1{font-size:30px}img{width:100%;height:auto;border:1px solid #dde3e8;margin:18px 0}a{color:#1a5a85}.lead{background:#edf4f9;padding:20px;border-left:4px solid #265c8a}.note{color:#526372;font-size:15px}</style><h1>六人颈动脉：C2对应群的CD127蛋白更高</h1><p class="note">GSE253902 · 2026-12-08 · 独立版本 · 已完成两分支和独立统计复算</p><div class="lead">6位患者、1,326个冻结CD8中识别到81个C2对应细胞。4位患者的细胞数足以比较，4/4患者均为C2的CD127高于同患者GZMK状态。患者级平均差+1.18 CLR，95% CI 0.48～1.89，配对t P=0.013。</div><p>这支持外部蛋白表型一致性；尚未复现“心衰相关下降”。另2人分别没有C2预测、仅1个C2，保留描述。符号翻转P=0.125，留一人4/4同方向、3/4名义P&lt;0.05。</p><p><a href="结果与解释.md">完整结果与解释</a> · <a href="方法与执行记录.md">发表方法、参数与适配</a> · <a href="../../results/tables/GSE253902_C2_CD127_20261208_v1/conditional_CD8/T15_per_patient_CD127_comparison.csv">逐患者蛋白表</a></p>'''
for name in ['Fig01_C2_identity_and_patient_CD127','Fig02_old_rule_and_reference_comparison']:
 html+=f'<a href="{pathfig}{name}.png"><img src="{pathfig}{name}.png" alt="{name}"></a>'
html+='<p class="note">原全T/NK结果、旧RNA规则、原细胞名单和正式注释均保留。参考映射用于状态对应，不证明功能性干性；8/81个对应保留谱系竞争标记。</p></html>'
(REP/'00_结果入口.html').write_text(html,encoding='utf-8')
broken=[]
for p in REP.glob('*.md'):
 for a in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8')):
  if not a.startswith(('https://','http://')) and not (p.parent/a.split('#')[0]).exists():broken.append((p.name,a))
assert not broken,broken
for p in [RUN/'plan.json',cond/'plan.json']:
 shutil.copy2(p,REP/('主方案.json' if p.parent==RUN else '已批准适配方案.json'))
delivery=[]
for folder in [SCRIPT,TAB,FIG,REP]:
 for p in folder.rglob('*'):
  if p.is_file() and '__pycache__' not in str(p):delivery.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
dump(RUN/'delivery_manifest.json',delivery)
dump(RUN/'delivery_QA.json',dict(pass_=True,scope='Completed six-patient existing-cohort mapping and protein phenotype comparison; user-approved conditional reference branch',source_hashes_pass=True,protected_source_files=len(checks),remote_parent_hash=ex['source_sha256'],both_R_verifications=True,identity_frozen_before_protein=True,patient_n=4,C2_total=81,main_effect=main,low_n_patients_preserved=['carotid_5','carotid_12'],frozen_original_annotations_not_written=True,no_new_GSE=True,figures_visual_review='Both PNG previews viewed; corrected initial main-panel D text overlap and re-viewed final.',local_links_pass=True,technical_repairs=['base Python lacks scipy: reused existing private environment','R absolute Unicode working-directory argument: switched to relative working directory','independent verifier parsed Python True/False strings explicitly; scientific values unchanged']))
entry='''## 2026-12-08 GSE253902六人C2对齐与CD127：两分支完成，外部表型支持

已验证：沿用1326个冻结颈动脉CD8、13762共有基因，实测ADT配对与旧CLR一致。直接使用Seurat PCA-anchor流程。原全T/NK参考回测C2召回40.9%，出现CD4/混合记忆标签竞争；用户明确批准新增固定CD8内部参考分支，保留原版。适配版参考内留出供者召回88.2%、精确率97.5%，非外部真值。

已验证：适配版81个C2对应细胞（各患者0/24/17/14/25/1），其中4人足以比较；4/4患者C2的CD127高于同患者GZMK，平均差+1.181 CLR，95%CI[0.476,1.887]，配对t P=0.01293，精确符号翻转P=0.125。留一人4/4方向正、3/4名义P<0.05；>=8细胞门槛结果相同。原全T/NK高置信版仅2人可比，P=0.1246，完整保留。两个分支base R复算通过，原来源SHA保全；已生成2组PNG/SVG/PDF和中文报告。

解释：这是参照罗人源逻辑、以冻结冠脉C2为参考的外部转录组/蛋白表型一致性，不是独立冠脉心衰相关下降的复现。旧逐细胞RNA候选98、新对应81、交集37，不能沿用旧6/6说成现有C2六人验证。8/81保留全T/NK非CD8竞争提示；低细胞患者原样描述，未改正式入口或注释。

待验证：外部逐细胞真实状态、独立冠脉疾病蛋白关联和功能。计划：将此图作为论文外部表型验证，继续核查合格冠脉蛋白队列；没有启动新GSE、进一步临床重算或实验。

[结果入口](reports/颈动脉六人C2对齐与CD127_20261208_v1/00_结果入口.html) · [完整结果](reports/颈动脉六人C2对齐与CD127_20261208_v1/结果与解释.md) · [方法记录](reports/颈动脉六人C2对齐与CD127_20261208_v1/方法与执行记录.md) · [交付核验](results/GSE253902_C2_CD127_20261208_v1/run01/delivery_QA.json)

'''
snap=RUN/'source_snapshot/close';snap.mkdir(exist_ok=False);rec=[]
for n in ['PROJECT_CURRENT.md','STATUS.md']:
 p=ROOT/n;b=p.read_bytes();shutil.copy2(p,snap/n)
 if n=='PROJECT_CURRENT.md':p.write_bytes(entry.encode('utf-8')+b)
 else:
  with p.open('ab') as f:f.write(('\n\n'+entry).encode('utf-8'))
 rec.append(dict(path=n,before=sha(snap/n),after=sha(p),administrative_only=True))
dump(RUN/'close_administrative_receipt.json',rec)
print(json.dumps(dict(status='DELIVERED',protected_sources=len(checks),main=main,report=str(REP)),ensure_ascii=False,indent=2))
