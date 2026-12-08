"""Delivery integrity checks and administrative completion; no biological analysis."""
from pathlib import Path
import csv, hashlib, json, re, shutil, datetime

R = Path(__file__).resolve().parents[1]
W = R / 'results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p, obj): p.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding='utf-8')

checks = []
def check(name, passed):
    checks.append({'check': name, 'passed': bool(passed)})
    assert passed, name

for row in csv.DictReader((W/'tables/SOURCE_MANIFEST.csv').open(encoding='utf-8-sig')):
    p = R / row['path']
    check('source SHA ' + row['path'], p.is_file() and sha(p) == row['sha256'])
for name in ['QA_CHECKS.csv', 'REPORT_QA.csv', 'FINAL_SOURCE_VALUE_QA.csv']:
    rows = list(csv.DictReader((W/'tables'/name).open(encoding='utf-8-sig')))
    check('prior checks all pass ' + name, all(r['passed'] == 'True' for r in rows))
for name in ['ifn_function_inventory01.py', 'ifn_function_inventory01_report.py', 'ifn_function_inventory01_literature.py']:
    check('code archive ' + name, sha(R/'scripts'/name) == sha(W/'code'/name))

p = W/'README.md'
t = p.read_text(encoding='utf-8')
if '复现顺序' not in t:
    t += '\n复现顺序（项目根目录）：`python scripts/ifn_function_inventory01.py` → `python scripts/ifn_function_inventory01_report.py` → `python scripts/ifn_function_inventory01_literature.py`。第三个步骤只合入已保存的文献交接；前两个步骤只读取既有结果，均不拟合模型。完成交付后不要覆盖冻结目录，重新整理应使用新版本目录。\n\n交付核查为来源SHA、原数值/缺失语义与本地链接检查；未进行浏览器视觉验收。蛋白背景所有RNA系数仍是RNA效应，不是ADT蛋白差异模型。\n'
    p.write_text(t, encoding='utf-8')
p = W/'reports/VALIDATION_DRAFT.md'
t = p.read_text(encoding='utf-8').replace('本轮后续只等审阅/来源补齐，不自动启动其他分析。', '最终文献交接已并入；本轮后续只等审阅，不自动启动其他分析。')
p.write_text(t, encoding='utf-8')
p = W/'reports/ONE_PAGE.md'
t = p.read_text(encoding='utf-8').replace('**蛋白补充支持的边界：** 蛋白背景10基因', '**蛋白补充支持的边界：** 这里是蛋白定义背景内的RNA效应，并非ADT差异。蛋白背景10基因')
p.write_text(t, encoding='utf-8')

for p in [W/'INDEX.html', W/'README.md', *list((W/'reports').glob('*.md'))]:
    t = p.read_text(encoding='utf-8')
    check('UTF8 replacement free ' + p.name, '\ufffd' not in t)
    links = re.findall(r'href="([^"]+)"', t) if p.suffix == '.html' else re.findall(r'\]\(([^)]+)\)', t)
    for link in links:
        if link.startswith(('http:', 'https:', '#')): continue
        check('local link ' + p.name + ' -> ' + link, (p.parent/link.split('#')[0]).exists())

now = datetime.datetime.now(datetime.timezone.utc).isoformat()
for name in ['PROJECT_CURRENT.md', 'STATUS.md']:
    dest = W/'inputs'/('ADMIN_BEFORE_' + name)
    check('admin snapshot unused ' + name, not dest.exists())
    shutil.copyfile(R/name, dest)

entry = '''## 当前完成：2026-10-19 第三步IFN功能证据盘点与验证草案

已验证：固定224 IFN成员×10分支共2240位置完整保留，四RNA基线/单D与同队列蛋白背景分列；原41与六集合的P/q/家族及LE可评分母不混用。五背景原患者TMM log2CPM Δ已复用，10528成员×患者位置中3004有数值；缺失不补零，不将重叠背景当独立供体。原41 RNA单D未运行，没有现成深度条件患者Δ。

已验证：HLA-DRB1/CD74/PSMB9/GZMA等方向较一致，CD69/MT2A/PSME2存在不一致；细胞毒相关程序较一致，交叉呈递、蛋白酶体、TCR与记忆程序支持并不同步。蛋白背景仍为RNA效应，原36集合深度q=0.030921与12计划项q=0.057976并列；CD95“未见一致偏向”，不称等效。第二步新增收口记录已保存，旧冻结交付不改写。

父任务最终文献交接已并入并标明来源层级，执行端未重复检索或运行作者仓库。MHC-II、MHC-I结构、PSMB9催化与PSME1/2调节分开，重叠基因不计独立机制。待验证：实际呈递/杀伤/刺激响应、精度和因果；计划：仅验证草案，尚未实施。无新DE/GSEA/评分/检验/归一化/深度模型，EF保持封存。

来源/数值核查与本地链接检查PASS，31个源SHA未变；未做浏览器视觉验收。交付：[一页摘要](results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1/reports/ONE_PAGE.md) · [验证草案](results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1/reports/VALIDATION_DRAFT.md) · [文献边界](results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1/reports/LITERATURE_AND_INTERPRETATION.md)。DESCRIPTIVE INVENTORY COMPLETE / AWAITING REVIEW，不自动启动下一分析。

'''
p = R/'PROJECT_CURRENT.md'
p.write_bytes(entry.encode('utf-8') + p.read_bytes())
with (R/'STATUS.md').open('ab') as f:
    f.write(('\n\n' + entry).encode('utf-8'))
save(W/'receipts/ADMIN_UPDATE.json', {'time_utc':now,'files':[{'path':n,'before_sha256':sha(W/'inputs'/('ADMIN_BEFORE_'+n)),'after_sha256':sha(R/n)} for n in ['PROJECT_CURRENT.md','STATUS.md']], 'scientific_input_changes':0})
save(W/'receipts/DELIVERY_QA.json', {'status':'PASS','time_utc':now,'checks':checks,'new_scientific_computations':0,'source_files':31,'browser_visual_qa':'NOT_PERFORMED','remaining_execution_blockers':[],'remaining_evidence_gaps':['No existing depth-conditional patient delta','No project functional validation','Some individual gene URLs absent from parent handoff; attribution retained']})
shutil.copyfile(Path(__file__), W/'code'/Path(__file__).name)
files = [{'path':p.relative_to(W).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(W.rglob('*')) if p.is_file() and p.name != 'DELIVERY_MANIFEST.json']
save(W/'DELIVERY_MANIFEST.json', {'time_utc':now,'files':files,'excludes':['DELIVERY_MANIFEST.json itself']})
print(json.dumps({'status':'PASS','checks':len(checks),'files':len(files),'manifest_sha256':sha(W/'DELIVERY_MANIFEST.json')},ensure_ascii=False))
