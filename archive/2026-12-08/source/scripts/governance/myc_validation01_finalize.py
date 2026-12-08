"""Seal completed MYC deliverables and append project state, preserving history."""
from pathlib import Path
import json,csv,hashlib,shutil,re
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/HUMAN_CD8_MYC_VALIDATION_01_v1'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
assert not (R/'FINAL_SEAL.json').exists()
qc=json.loads((R/'receipts/independent_QC.json').read_text());assert qc['status']=='PASS'
assert json.loads((R/'receipts/html_render.json').read_text())['exit']==0
for x in json.loads((R/'receipts/baseline_source_manifest.json').read_text(encoding='utf-8')):assert sha(Path(x['source']))==x['sha256']
for x in json.loads((R/'receipts/external_input_manifest.json').read_text(encoding='utf-8')):assert sha(Path(x['path']))==x['sha256']
links=re.findall(r'(?:src|href)="([^"]+)"',(R/'INDEX.html').read_text(encoding='utf-8'));local=[x for x in links if not x.startswith('http')];assert all((R/x).is_file() for x in local)
put(R/'receipts/visual_QA.json',dict(status='PASS',png_figures_visually_inspected=6,formats=['PNG','SVG','PDF'],html_browser_render='headless Chrome isolated profile, exit0; screenshot inspected',local_links=len(local),missing_links=0,plot_layout_fix='Added headroom above decomposition bar labels; final image rechecked',no_remote_content_requests=True))
brief='''# MYC三步执行简明交接

已完成至授权边界，待统筹审阅。原MYC信号与翻译/生物合成关联相容，但对深度调整敏感，外部A/B未复现，不能作为稳定的独立MYC机制或干性证据。

- 拆解：固定200成员＝结构性核糖体14、翻译/RNA处理84、其余102；19个原leading edge＝8/8/3。全部成员、歧义、原统计及患者方向保留。
- 深度：16对、原TMM/539拟合/530检验背景保留，仅加患者内log2中位UMI。MYC NES1.955→1.058，固定41 family q0.009034→0.724160。去结构成员后原NES1.716（四项敏感性BH0.015554），调整后0.902（BH0.611374）。UMI含技术与真实RNA量，不能简单宣布技术伪影。
- Marchingo：按原CD8激活WT/cKO、>2倍且rawP<0.05，保留7601蛋白组/5244可评比较。HCOP唯一映射后完整人RNA匹配背景273；WT较高响应162基因NES1.581、P/BH约0.000675；反向4基因不足minSize5，NA。原19中11可比、10/11符合WT较高阈值；不可比者不当阴性。原方法复核，不冒称作者代码复跑，不证明人MYC因果。
- GSE246315：11对A792/B839，完整1565基因BH、1564唯一symbol排序；MYC103/200可评，NES0.768、q0.927，未重复富集。部分效应记忆/细胞毒较低方向重复。所有41程序和阴性结果保留。
- 限定未做：GSE253903仅4对A44/B72，df3低于原最低df5，未拟合；Tan全文接口两次HTTP500后停止，已有官方摘要用于限定背景解释。没有其他执行阻碍。

入口：[INDEX.html](../INDEX.html)、[完整结果](RESULTS.md)。6图×PNG/SVG/PDF、完整表格/来源/代码/适配/失败日志。274项算术/来源核验PASS，6图及HTML视觉检查PASS；15个基线来源、44个外部输入SHA均未变。仅2个新DE拟合（深度1、外部1），原模型未重跑；服务器仅一次只读检查，无非公开数据上传，无新临床/TCR/ATAC。
'''
(R/'reports/BRIEF.md').write_text(brief,encoding='utf-8')
readme=(R/'README.md').read_text(encoding='utf-8').replace('NUMERIC COMPLETE / ARITHMETIC QC PASS / VISUAL QA PENDING','EXECUTION COMPLETE / ARITHMETIC AND VISUAL QC PASS / AWAITING CONTROLLER REVIEW / STOPPED')
(R/'README.md').write_text(readme+'\n[简明交接](reports/BRIEF.md)；本目录已封存，不在此重启已完成模型。\n',encoding='utf-8')
now=datetime.now(timezone.utc).isoformat()
put(R/'receipts/PROGRESS.json',dict(utc=now,status='EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW_STOPPED',step1='COMPLETE',step2='COMPLETE',step3a='COMPLETE',step3b='GSE246315_COMPLETE_GSE253903_COVERAGE_ONLY_INSUFFICIENT',baseline_models_rerun=0,new_DE_fits=2,checks=274,visual_QA='PASS',remaining_limitations=['GSE253903 four pairs residual df3 below original minimum5; no fit','Tan fulltext HTTP500 twice; stopped; official abstract used'],blocking_execution_errors=[]))
entry='''## 当前完成：2026-10-17 HUMAN-CD8-MYC-VALIDATION-01

- 已验证：200个MYC成员注释拆解完成（结构14/翻译RNA84/其余102），原40可评/19 leading-edge及患者方向完整保留。原信号不完全由结构性核糖体成员贡献；不据此声明独立机制。
- 单一深度敏感性：原TMM与539拟合/530检验背景保留，16对患者仅加中心化log2中位单细胞UMI，rank18/df14。MYC NES1.955→1.058，固定41 family q0.009034→0.724160；去结构集合原NES1.716（四项敏感性BH0.015554），调整后0.902（BH0.611374）。技术与真实RNA量不可简单分离。
- Marchingo原处理表/原阈值复核：7601蛋白组、5244有限CD8 WT/cKO比较；273鼠人匹配完整RNA背景，WT较高162基因响应NES1.581、P/BH约0.000675；反向4基因低于minSize保留NA。支持跨层响应关联，不证明人MYC因果；未找到文章/仓库链接的作者分析脚本，不称原代码复跑。
- GSE246315外部A−B：11对A792/B839，1565基因BH/1564唯一symbol排序，MYC103/200、NES0.768/q0.927未复现；效应记忆/细胞毒等部分方向支持。GSE253903 C1仅4对A44/B72、df3低于原最低5，不拟合。
- 本地环境合成预检PASS；2个新DE模型各一次，原基线不重跑。274项算术/来源核验、6图与HTML视觉检查PASS；15个基线来源/44个外部输入SHA未变。服务器仅一次只读资源检查，无非公开数据上传。Tan全文API两次500后停止，官方摘要用于背景；其余无执行阻碍。
- [离线交付](results/HUMAN_CD8_MYC_VALIDATION_01_v1/INDEX.html) · [完整结果](results/HUMAN_CD8_MYC_VALIDATION_01_v1/reports/RESULTS.md) · [简明交接](results/HUMAN_CD8_MYC_VALIDATION_01_v1/reports/BRIEF.md)。EXECUTION COMPLETE / QC PASS / AWAITING CONTROLLER REVIEW / STOPPED。待验证：人MYC因果、真实翻译/自我更新和普适性；未自动规划或启动临床/TCR/ATAC等新阶段。

'''
state=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=ROOT/name;before=p.read_bytes();snap=R/'administrative_before'/('completion_before_'+name);assert not snap.exists();snap.write_bytes(before)
 text=before.decode('utf-8');assert '## 当前完成：2026-10-17 HUMAN-CD8-MYC-VALIDATION-01' not in text
 after=(entry+text) if name=='PROJECT_CURRENT.md' else (text+'\n\n'+entry)
 p.write_text(after,encoding='utf-8');state.append(dict(path=name,before_sha256=hashlib.sha256(before).hexdigest(),after_sha256=sha(p),change='New completion entry only; historical text retained'))
put(R/'receipts/project_status_update.json',state)
shutil.copy2(Path(__file__),R/'code'/Path(__file__).name)
rows=[]
for p in sorted(R.rglob('*')):
 if p.is_file() and p.name not in ['DELIVERY_MANIFEST.csv','FINAL_SEAL.json']:rows.append(dict(path=p.relative_to(R).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
with (R/'DELIVERY_MANIFEST.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(rows)
put(R/'FINAL_SEAL.json',dict(status='EXECUTION_COMPLETE_QC_PASS_STOPPED',utc=now,files=len(rows),manifest_sha256=sha(R/'DELIVERY_MANIFEST.csv'),new_scientific_DE_models=2,original_model_reruns=0,private_data_uploads=0,checks=274,figures=6,remaining_limitations=['GSE253903 insufficient paired coverage','Tan fulltext API unavailable; abstract evidence only']))
print(json.dumps(dict(status='SEALED',files=len(rows),entry=str(R/'INDEX.html')),ensure_ascii=False))
