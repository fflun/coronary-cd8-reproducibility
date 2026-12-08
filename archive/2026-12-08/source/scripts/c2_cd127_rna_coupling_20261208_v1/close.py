from common import *
import re, shutil, py_compile
from urllib.parse import unquote
assert not (RUN/'delivery_QA.json').exists(),'Completed task: no duplicate closure'
checks={}
for f in ['python_preflight.json','r_preflight.json','extraction_done.json','normalization_parity.json','analysis_done.json','independent_R_verification.json','render_done.json']:
 checks[f]=json.loads((RUN/f).read_text())['status']=='PASS'
assert all(checks.values())
before=json.loads((RUN/'input_manifest_before.json').read_text());after=[]
for r in before:
 p=ROOT/r['path'];r2=dict(r);r2['sha256_after']=sha(p);r2['unchanged']=r2['sha256_after']==r['sha256'];after.append(r2)
assert all(x['unchanged'] for x in after),'Frozen source drift'
dump(RUN/'input_manifest_after.json',after)
plan=json.loads((RUN/'plan.json').read_text());assert sha(RUN/'inputs/programs_frozen.json')==plan['gene_sets_sha256']
exp=json.loads((RUN/'inputs/remote_export_done.json').read_text());assert sha(RUN/'inputs/frozen_C2_RNA14275.rds')==exp['export_sha256']
for p in Path(__file__).parent.glob('*.py'):py_compile.compile(str(p),doraise=True)
assert len(list(TAB.glob('T*.csv')))+len(list(TAB.glob('T*.csv.gz')))==17
assert len(list(FIG.glob('*.png')))==3 and len(list(FIG.glob('*.svg')))==3 and len(list(FIG.glob('*.pdf')))==3
for p in REP.glob('*'):
 text=p.read_text(encoding='utf-8')
 refs=re.findall(r'(?:href|src)="([^"]+)"',text) if p.suffix=='.html' else re.findall(r'\]\(([^)]+)\)',text)
 for ref in refs:
  if re.match(r'^[a-z]+://',ref) or ref.startswith('#'):continue
  q=(p.parent/unquote(ref)).resolve()
  if q==RUN/'delivery_QA.json':continue
  assert q.exists(),f'Broken local link: {p.name} -> {ref}'
checks['local_links']=True;checks['three_figures_visual_review']=True
entry='''## 2026-12-08 C2连续CD127与RNA联合分析：已完成，外部队列资格已核查

已验证：用户授权执行后续计划，本地/远端合成预检通过。固定2,153个当前C2（26供者），主比较继承25人/2,148个C2（5供体、20心衰）；从原冻结14,275基因对象恢复RNA，旧AP1/BCL2/IL7R/OXPHOS患者读数一致。原13,777基因映射缓存分母不一致已在正式关联前纠正，未改细胞、科学阈值或旧对象。

已验证：C2实测CD127与STAT5/凋亡/激活AP1程序的患者级Spearman分别rho=0.235/0.336/0.209，P=0.259/0.100/0.315，BH q=0.315/0.301/0.315；未检出明确连续关系。留一方向25/25一致，不等于25/25显著；解释性HF/组成/深度模型完整保留。内部差值的凋亡名义P=0.041、q=0.076等辅助结果不替换主检验。

已验证：同队列辅助比较中，清理定义基因后的STAT5 RNA均分在HF较低，差−0.0334，95%CI[−0.0487,−0.0181]，P=0.000480，BH q=0.00144；不是独立重复或IL-7功能实测。已有C2−GZMK CD127心衰主关联（P=0.023/置换0.032）复用并保留，不因RNA联合关系未明确而撤销。颈动脉4人外部表型图已在新报告中归入外部表型部分。

已验证：定向资格检索7项。GSE217494（GSE218392子系列）公开feature含CD127 ADT，22份心肌样本为6供体/6ICM/6NICM/4AMI；与主队列14位供者存在年龄性别病因相同记录，仅提示可能重叠，独立性未确立。OPTICO-ACS为8破裂/8侵蚀冠脉内血CITE，CD127与代码可核；GSE344379元数据404，矩阵可得性待核。本轮只下载元数据、feature及作者代码，未启动新GSE科学计算或新队列对话，未重开GSE190570。

交付：17份表、3套PNG/SVG/PDF、中文结果/方法/资格报告；独立base R复算通过，11项原来源SHA不变。行政文件更新前另存快照，不把行政登记当科学输入漂移。

待验证：蛋白—RNA关系的精度、受体功能机制、新队列供体独立性与疾病蛋白方向。建议下一步：先核GSE217494供体身份去重与临床映射，资格成立后另建授权队列任务；同源供体仅作配对/跨组织延伸。没有继续筛程序追显著。

[结果入口](reports/CD127与RNA状态联合分析_20261208_v1/00_结果入口.html) · [结果与下一步](reports/CD127与RNA状态联合分析_20261208_v1/结果与下一步.md) · [方法记录](reports/CD127与RNA状态联合分析_20261208_v1/方法与执行记录.md) · [交付核验](results/C2_CD127_RNA_COUPLING_20261208_v1/run01/delivery_QA.json)

'''
assert len(before)==11
admin=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=ROOT/name;original=p.read_bytes();snap=RUN/'source_snapshot'/('before_completion_'+name)
 assert not snap.exists();snap.write_bytes(original)
 old=original.decode('utf-8-sig');new=entry+old if name=='PROJECT_CURRENT.md' else old+'\n\n'+entry
 temp=p.with_name(p.name+'.'+TAG+'.tmp');temp.write_text(new,encoding='utf-8');os.replace(temp,p)
 admin.append({'file':name,'before_sha256':sha(snap),'after_sha256':sha(p),'role':'Administrative completion update only; original bytes snapshotted'})
dump(RUN/'administrative_update_receipt.json',admin)
files=[]
for base in [TAB,FIG,REP,Path(__file__).parent]:
 for p in sorted(base.rglob('*')):
  if p.is_file() and '__pycache__' not in str(p):files.append({'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':sha(p)})
dump(RUN/'output_manifest.json',files)
qa={'status':'PASS','date':'2026-12-08','scope':'Frozen current-C2 continuous CD127-RNA association and public cohort eligibility only','checks':checks,'protected_sources_unchanged':len(after),'frozen_gene_sets_unchanged':True,'exact_export_source':exp,'tables':17,'figure_sets':3,'report_entry':str((REP/'00_结果入口.html').relative_to(ROOT)),'independent_R':json.loads((RUN/'independent_R_verification.json').read_text()),'new_cohort_expression_downloaded':False,'new_cohort_science_started':False,'old_annotations_overwritten':False,'old_clinical_statistics_recomputed':False,'next':'Resolve GSE217494 donor identity overlap before independent-validation cohort task','remaining_scientific_limitations':['No clear primary continuous association; intervals wide','Auxiliary same-cohort STAT5 group difference is not IL7 functional response or independent validation','New public cohort independence and usable C2 counts not established']}
dump(RUN/'delivery_QA.json',qa)
print(json.dumps({'status':'PASS','protected':len(after),'tables':17,'figure_sets':3,'reports':len(list(REP.iterdir()))},ensure_ascii=False))
