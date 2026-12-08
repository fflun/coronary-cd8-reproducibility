"""Archive completed Pauli results and refresh the clinical index; no scientific calculation."""
from pathlib import Path
import csv, hashlib, json, re, shutil, subprocess, sys
from datetime import datetime, timezone
from urllib.parse import unquote, urlparse

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/HUMAN_PAULI_CLINICAL_01_v1'
RUN=BASE/'run01'
OV=ROOT/'reports/clinical_overview/CLINICAL_RESULTS_REVIEW_20261017_v1'
UTC=datetime.now(timezone.utc).isoformat()
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,s): p.write_text(s,encoding='utf-8')
def js(p,x): write(p,json.dumps(x,ensure_ascii=False,indent=2)+'\n')
def rows(p): return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def csvout(p,rs):
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)

assert json.loads((RUN/'receipts/verification.json').read_text())['checks']==483
assert len(rows(RUN/'tables/all_8_tests_with_BH.csv'))==8
archive=RUN/'administrative_before/clinical_overview_before'
index_script=ROOT/'scripts/governance/clinical_overview_20261017.py'
if archive.exists():
 assert '--resume-format-repair' in sys.argv
 assert sha(index_script)==sha(RUN/'administrative_before/clinical_overview_20261017.py')
 assert not (RUN/'receipts/completion.json').exists()
else:
 originals=[p for p in OV.rglob('*') if p.is_file()]
 for p in originals:
  q=archive/p.relative_to(OV);q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,q)
 shutil.copyfile(index_script,RUN/'administrative_before/clinical_overview_20261017.py')
 shutil.copyfile(BASE/'DELIVERY_MANIFEST.csv',RUN/'administrative_before/DELIVERY_MANIFEST_before_run01.csv')

js(RUN/'receipts/visual_QA.json',{'utc':UTC,'status':'PASS','review':'Three final PNG files inspected visually using view_image; readable patient IDs, statistical annotations outside data region, no observed clipping or obstructed points.','figures':['01_AB_proportions_v2.png','02_six_programs_v2.png','03_patient_coverage.png'],'PDF':'Exported from the same plotting figures; separate PDF rendering review not claimed.','scientific_recalculation':False})
write(BASE/'README.md','''# HUMAN-PAULI-CLINICAL-01

2026-10-17：**EXECUTION COMPLETE / INDEPENDENT ARITHMETIC QC PASS / AWAITING CONTROLLER REVIEW / STOPPED**。

用户最终明确批准：752个Plaque宽入口CD8用于身份入口、比例分母、z及患者内程序参考；不施加198 strict-core。实际17位患者（稳定7/不稳定10），A9/B41/C435/U267。比例17人可评；六程序9人可评（稳定4/不稳定5），其余8人因无A+B保留NA。全部8项原P及BH q均≥0.05，尚未确立斑块稳定性关联，也不能据此证明无关联。

- [完整结果与解释](run01/reports/RESULTS.md)、[全部8项统计](run01/tables/all_8_tests_with_BH.csv)。
- [17位患者宽表](run01/tables/patient_endpoints.csv)、[136行端点长表及缺失原因](run01/tables/patient_endpoints_long.csv)、[752细胞分型/评分](run01/tables/cell_ABCU_program_scores.csv)。
- [比例图](run01/figures/01_AB_proportions_v2.png)、[六程序图](run01/figures/02_six_programs_v2.png)、[患者覆盖图](run01/figures/03_patient_coverage.png)；同名PDF可用。
- [沿用方法与适配](run01/reports/METHODS_AND_ADAPTATIONS.md)、[最终授权](run01/inputs/AUTHORIZATION_752.md)、[执行配置](run01/inputs/config.json)。配置中的未启动字段是冻结时快照，当前执行状态以完成回执为准。
- [16项完整合成预检](run01/receipts/preflight.json)、[483项独立算术复核](run01/receipts/verification.json)、[交付回执](run01/receipts/completion.json)。复核由同一执行者以不同算术路径完成，不冒称外部独立审计。

原始H5AD与11项受保护输入前后SHA一致。未安装/升级共享环境；未新增回归、DGE、轨迹、TCR或ATAC。本任务无剩余执行阻碍，等待统筹审阅。

本目录原inputs/config.json、ENTRY_GATE、DENOMINATOR_RECOMMENDATION及部分预检是此前入口待明确阶段的历史证据，均保留；其中“未启动/待明确/推荐198”不是当前状态。旧README、项目状态及临床总览已在run01/administrative_before保全。正式执行依据为run01的752授权与配置。
''')

s=index_script.read_text('utf-8')
addition='''  pauli='results/HUMAN_PAULI_CLINICAL_01_v1/run01/'
  pauli_rows=read(pauli+'tables/all_8_tests_with_BH.csv')
  for family,title,n,method,fig in [
   ('proportions','Pauli斑块稳定性：A与B比例','17：稳定7/不稳定10','双侧Mann–Whitney U；auto实际渐近＋ties/连续性校正；BH m=2','01_AB_proportions_v2.png'),
   ('programs','Pauli斑块稳定性：A+B内六程序','9：稳定4/不稳定5；其余8人无A+B','双侧Mann–Whitney U；auto实际exact；BH m=6','02_six_programs_v2.png')]:
   m=add('pauli_'+family,title,'Pauli / GSE247238+GSE294291',n,'患者',method,'752个Plaque宽入口；A9/B41/C435/U267。无A+B的程序为NA；未套用小细胞数门槛。效应为不稳定−稳定中位数差，MWU并非专门检验中位数。',pauli+'reports/RESULTS.md',pauli+'tables/all_8_tests_with_BH.csv',[pauli+'figures/'+fig,pauli+'figures/03_patient_coverage.png'],[pauli+'tables/patient_endpoints.csv',pauli+'tables/patient_endpoints_long.csv',pauli+'reports/METHODS_AND_ADAPTATIONS.md'])
   for x in pauli_rows:
    if x['family']==family:row(m,x['endpoint'],x['n_stable']+'/'+x['n_unstable']+'（稳定/不稳定）',fmt(x['median_difference'])+' '+x['effect_unit']+'；不稳定−稳定；rank-biserial='+fmt(x['rank_biserial']),x['p'],x['q'],ci='NA（预定方案未计算）')
  assert len(pauli_rows)==8 and not any(float(x['p'])<.05 or float(x['q'])<.05 for x in pauli_rows)

'''
addition='\n'.join(line[1:] if line.startswith(' ') else line for line in addition.split('\n'))
assert ' assert len(rr)==24' in s
s=s.replace(' assert len(rr)==24',addition+' assert len(rr)==24')
s=s.replace('Pauli：已获执行授权，输入门核验已启动；正式CD8分母用途待明确，尚未运行真实A/B、程序或临床统计。没有运行中的科学计算。','Pauli已完成：752细胞，A9/B41；比例17人、程序9人可评。8项原P及BH q均未达0.05。科学计算已停止，等待统筹审阅。')
s=s.replace("   '这些阴性/不确定结果应完整保留。", "   'Pauli：752个Plaque宽入口、17位患者；A9/B41。比例两项BH q均0.274571，六程序9人可评、BH均1。Tpex不稳定−稳定中位数差−0.020217、P=0.285714；无A+B的8人程序保留NA，不能填0。',\n   '这些阴性/不确定结果应完整保留。")
s=s.replace('未完成的临床问题与待数据事项','后续状态与待数据事项').replace('Pauli稳定性：已授权，入口分母用途待明确；没有真实临床结果。','Pauli稳定性：已完成并等待统筹审阅；8项原P及BH均未达0.05。')
s=s.replace("'results/HUMAN_PAULI_CLINICAL_01_v1/reports/DENOMINATOR_RECOMMENDATION.md','五入口对照与推荐'","'results/HUMAN_PAULI_CLINICAL_01_v1/run01/reports/METHODS_AND_ADAPTATIONS.md','实际沿用与适配'")
s=s.replace('原任务v1图件；样本单位、方法及版本见原报告。','原任务图件；样本单位、方法及具体图件版本见原报告。')
s=s.replace("'Pauli':'authorized; entry gate blocked; no real statistics running'","'Pauli':'completed: 752 cells, 17 proportion patients, 9 program patients; 8 tests, none P or BH q below .05; stopped'")
write(index_script,s)

p=OV/'INITIAL_ASSESSMENT.md';s=p.read_text('utf-8')
old=next(l for l in s.splitlines() if l.startswith('- Pauli：'))
s=s.replace(old,'')
section='''## Pauli：斑块稳定性分析已完成，未确立临床关联

最终授权使用752个Plaque宽入口CD8，17位患者（稳定7/不稳定10）；真实分型A9/B41/C435/U267。比例两项保留全部17人：不稳定−稳定中位数差，A为+0.367647个百分点（P=0.274571），B为−5.882353个百分点（P=0.224294）；两项BH q均0.274571。

六程序仅9人有A+B（稳定4/不稳定5），其余8人的程序为NA、比例为真实0；没有新增≥5等细胞数门槛。memory、cytotoxic、exhaustion、MYC、central-memory、Tpex的原P依次0.555556、1、0.730159、0.730159、0.904762、0.285714，BH均1。Tpex中位数差−0.020217，rank-biserial −0.5；不能将小样本下的方向或效应值当作显著关联。

8项均未达到原P或BH q<0.05，不能据此证明无关联。患者等权；A细胞稀少、部分患者CD8分母或A+B只有1–2细胞，精度有限。全752入口用于z和患者内midrank参考，不与其他队列绝对评分直接合并。46个作者标签冲突提示另存，未施加198严格筛选。16项合成预检和483项独立算术复核通过；同一执行者的不同实现复核不等于外部审计。[完整结果](../../../results/HUMAN_PAULI_CLINICAL_01_v1/run01/reports/RESULTS.md)、[8项统计](../../../results/HUMAN_PAULI_CLINICAL_01_v1/run01/tables/all_8_tests_with_BH.csv)、[全部患者](../../../results/HUMAN_PAULI_CLINICAL_01_v1/run01/tables/patient_endpoints.csv)。

'''
s=s.replace('## 待验证与计划，不能计作完成结果',section+'## 待验证与计划，不能计作完成结果')
write(p,s)
p=OV/'AUTHORIZATION.md'
write(p,p.read_text('utf-8')+'''\n## 2026-10-17 后续授权与本次状态更新

此前暂停/分母待明确为历史阶段。统筹随后传达用户明确接受752个Plaque宽入口用于身份、比例分母、z与程序参考，并确认“那就可以开始执行了。”本次已按该范围完成HUMAN-PAULI-CLINICAL-01，计算与复核回执在run01。依同一派发要求，把本总览的Pauli待做条目更新为真实结果；总览整理脚本本身不执行科学检验。修改前全部总览文件保存在该run01/administrative_before/clinical_overview_before，历史授权与冻结科学文件保留。
''')

state='''## 当前完成：2026-10-17 HUMAN-PAULI-CLINICAL-01

- 已验证：依用户最终752宽入口授权完成17位Plaque患者（稳定7/不稳定10）分析，A9/B41/C435/U267；46个原作者标签冲突提示另存，不施加198 strict-core。
- A/B比例全部17人；六程序9人（稳定4/不稳定5）可评，8人无A+B程序NA、比例0。全部8项原P与BH q均≥0.05；比例BH均0.274571，六程序BH均1，Tpex中位数差不稳定−稳定为−0.020217，P0.285714。不显著不能证明无关联，稀疏细胞与小患者数限制保留。
- 16项完整合成预检、483项独立算术/逐值/哈希复核通过；3张最终PNG已目视核验，另有同源PDF。复核为同一执行者不同算术路径，不称外部审计。11项受保护输入SHA前后一致；原H5AD不改、正式读取一次，未新增回归/DGE/轨迹/TCR/ATAC。
- [完整结果](results/HUMAN_PAULI_CLINICAL_01_v1/run01/reports/RESULTS.md)；[任务入口](results/HUMAN_PAULI_CLINICAL_01_v1/README.md)；[更新的临床总览](reports/clinical_overview/CLINICAL_RESULTS_REVIEW_20261017_v1/INDEX.html)。EXECUTION COMPLETE / INDEPENDENT ARITHMETIC QC PASS / AWAITING CONTROLLER REVIEW / STOPPED。无执行阻碍，不自动扩展分析。
- 原入口待明确状态/198推荐/部分预检为保留历史；run01最终752授权与配置及完成回执为本次依据。旧README、状态与总览快照在run01/administrative_before；行政更新不冒称旧文件字节未变。

'''
p=ROOT/'PROJECT_CURRENT.md';write(p,state+p.read_text('utf-8-sig'))
p=ROOT/'STATUS.md';write(p,p.read_text('utf-8-sig')+'\n\n'+state.replace('## 当前完成：','## 阶段完成记录：',1))

proc=subprocess.run([sys.executable,str(index_script)],cwd=ROOT,capture_output=True,text=True,encoding='utf-8')
write(RUN/'receipts/overview_refresh.stdout.txt',proc.stdout);write(RUN/'receipts/overview_refresh.stderr.txt',proc.stderr)
assert proc.returncode==0,proc.stderr
rec=json.loads((OV/'READ_ONLY_RECEIPT.json').read_text('utf-8'))
assert rec['modules']==19 and rec['existing_effect_rows']==134
write(OV/'README.md',f'''# 临床结果统一审阅

双击 [INDEX.html](INDEX.html) 可离线查看19个已完成模块、134行既有统计/描述端点、原图与报告。[初步判断](INITIAL_ASSESSMENT.md)单独保存。统计原样副本在tables/，本次总览脚本没有重跑检验。

Pauli现已按最终752入口授权完成：17人比例、9人程序，8项原P与BH均未达0.05。已从旧待做条目更新为两个实际模块。GSE246315糖尿病仍未分析，Fan邮件最新状态本轮未查，标待验证。

本次核验{rec['links_checked']}个HTML链接/锚点全部有效；{rec['protected_sources']}项来源在整理期间SHA前后一致。这是路径与来源检查，不冒称网页浏览器渲染或对所有旧图重新视觉审计。原图依赖完整项目目录；不要单独搬走INDEX.html。方法、统计单位与图件版本见原报告；BH/Holm/Bonferroni分别保留，不能跨模块累加患者数。

[授权和更新记录](AUTHORIZATION.md)。旧总览全部文件在Pauli run01/administrative_before/clinical_overview_before保全。Pauli正式计算与总览只读整理分别留有回执；PROJECT_CURRENT/STATUS本轮已获授权更新，旧科学结果未改。
''')

exports=[]
for name in ['all_8_tests_with_BH.csv','patient_endpoints.csv','patient_endpoints_long.csv','cell_ABCU_program_scores.csv','program_patient_eligibility.csv','gene_mapping.csv','isolated_46_conflict_evidence.csv']:
 src=RUN/'tables'/name;dst=ROOT/'results/tables'/('HUMAN-PAULI-CLINICAL-01_'+src.stem+'_v1.csv')
 assert not dst.exists();shutil.copyfile(src,dst);exports.append({'source':str(src.relative_to(ROOT)),'export':str(dst.relative_to(ROOT)),'sha256':sha(dst),'same':sha(src)==sha(dst)})
for name in ['01_AB_proportions_v2','02_six_programs_v2','03_patient_coverage']:
 for ext in ['png','pdf']:
  src=RUN/'figures'/f'{name}.{ext}';dst=ROOT/'results/figures'/f'HUMAN-PAULI-CLINICAL-01_{name}.{ext}'
  assert not dst.exists();shutil.copyfile(src,dst);exports.append({'source':str(src.relative_to(ROOT)),'export':str(dst.relative_to(ROOT)),'sha256':sha(dst),'same':sha(src)==sha(dst)})
csvout(RUN/'receipts/standard_exports.csv',exports)

mdchecks=[]
for p in [BASE/'README.md',RUN/'reports/RESULTS.md',OV/'README.md',OV/'INITIAL_ASSESSMENT.md']:
 for target in re.findall(r'\]\(([^)]+)\)',p.read_text('utf-8')):
  if urlparse(target).scheme or target.startswith('#'):continue
  q=(p.parent/unquote(target.split('#')[0])).resolve()
  mdchecks.append({'document':str(p.relative_to(ROOT)),'target':target,'exists':q.is_file()})
# Completion receipt is generated immediately below; all other linked files must already exist.
assert all(x['exists'] or x['target']=='run01/receipts/completion.json' for x in mdchecks)
for x in mdchecks:
 if x['target']=='run01/receipts/completion.json':x['exists']=True
js(OV/'MARKDOWN_LINK_CHECKS.json',{'utc':UTC,'checks':mdchecks,'all_valid':True})
admin=[]
for n in ['PROJECT_CURRENT.md','STATUS.md','README.md']:
 current=ROOT/n if n!='README.md' else BASE/n
 before=RUN/'administrative_before'/n
 admin.append({'file':str(current.relative_to(ROOT)),'before_sha256':sha(before),'after_sha256':sha(current),'changed':sha(before)!=sha(current),'authorized_administrative_update':True})
csvout(RUN/'receipts/administrative_changes.csv',admin)
js(RUN/'receipts/completion.json',{'utc':UTC,'status':'EXECUTION COMPLETE / INDEPENDENT ARITHMETIC QC PASS / AWAITING CONTROLLER REVIEW / STOPPED','entry_cells':752,'patients':17,'stable':7,'unstable':10,'ABCU':{'A':9,'B':41,'C':435,'U':267},'program_patients':9,'program_stable':4,'program_unstable':5,'program_missing_no_AB':8,'tests':8,'raw_P_lt_05':0,'BH_q_lt_05':0,'BH_families':[2,6],'synthetic_preflight_checks':16,'independent_arithmetic_checks':483,'same_executor_not_external_auditor':True,'protected_input_hashes_unchanged':11,'final_PNG_visually_reviewed':3,'standard_exports':len(exports),'overview_modules':19,'overview_rows':134,'overview_links':rec['links_checked'],'pending_execution_blockers':[],'no_additional_models':True})

def seal(folder,target,exclude=()):
 rs=[]
 for p in sorted(folder.rglob('*')):
  if not p.is_file() or p==target or any(e in p.parts for e in exclude):continue
  rs.append({'path':p.relative_to(folder).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)})
 csvout(target,rs);return len(rs)
ovcount=seal(OV,OV/'DELIVERY_MANIFEST.csv')
runcount=seal(RUN,RUN/'DELIVERY_MANIFEST.csv')
basecount=seal(BASE,BASE/'DELIVERY_MANIFEST.csv')
print(json.dumps({'status':'PASS','overview':rec,'manifest_counts':{'overview':ovcount,'run':runcount,'base':basecount},'exports':len(exports)},ensure_ascii=False))
