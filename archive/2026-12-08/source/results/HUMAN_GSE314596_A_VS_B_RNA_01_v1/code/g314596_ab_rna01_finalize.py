from pathlib import Path
import json,csv,re,hashlib,shutil
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/HUMAN_GSE314596_A_VS_B_RNA_01_v1'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
assert read(R/'receipts/arithmetic_QC.json')['status']=='PASS'
assert read(R/'visual_qa/html_browser_QA.json')['status']=='PASS'
assert read(R/'receipts/final_remote_check.json')['status']=='STOPPED_COMPLETE'
assert read(R/'main/exit.json')['exit']==0
assert all(sha(Path(x['source']))==x['sha256'] for x in read(R/'receipts/source_manifest.json'))
html=(R/'INDEX.html').read_text(encoding='utf-8');links=re.findall(r'(?:href|src)="([^"]+)"',html)
assert all((R/x).exists() for x in links)
assert not re.search(r'(?:src|href)="https?://',html)
dump(R/'receipts/html_link_checks.json',dict(status='PASS',links=[dict(target=x,exists=True) for x in links],network_dependencies=0))
figure_names=['01_coverage_depth','02_gene_effects','03_all41_programs','04_patient_directions','05_existing_protein']
dump(R/'visual_qa/visual_review.json',dict(status='PASS',figures=figure_names,review='All five PNGs visually inspected; initial title overlaps corrected by presentation-only edits. Final HTML top viewed; all five SVGs loaded and table filtering passed browser checks.',PDF_scope='Same-source matplotlib exports; not separately raster-rendered for PDF-specific inspection',model_reruns=0,HTML_links=len(links)))
with (R/'reports/PREPARATION_LOG.md').open('a',encoding='utf-8') as f:f.write('- 最终显示检查修复两张图标题重叠和HTML摘要卡片容器；仅重绘/排版，未改数据或重算模型。首次受限Chrome启动退出2147483651；获准使用隔离临时profile进行本地离线渲染，五图加载及表格搜索/复位检查PASS。\n')
for p in [ROOT/'scripts/governance/g314596_ab_rna01_control.py',ROOT/'scripts/governance/g314596_ab_rna01.R',ROOT/'scripts/governance/g314596_ab_rna01_verify.py',ROOT/'scripts/governance/g314596_ab_rna01_report.py',ROOT/'scripts/governance/g314596_ab_rna01_htmlqa.py',Path(__file__)]:shutil.copy2(p,R/'code'/p.name)
proj=ROOT/'PROJECT_CURRENT.md';old=proj.read_text(encoding='utf-8')
head='## 当前执行：2026-10-17 HUMAN-GSE314596-A-VS-B-RNA-01'
assert old.startswith(head)
nextpos=old.index('\n## ',len(head))
new='''## 当前完成：2026-10-17 HUMAN-GSE314596-A-VS-B-RNA-01

- 已验证：冻结cluster6原全入口A/B标签不变，对称各≥5，16患者A671/B215；33538原始基因新聚合32文库。539表达过滤通过，排除其中9个定义marker后530非定义基因统一BH；75项q<0.05（A高35/A低40），旧853/19仅注记。
- 固定41集合用完整530 logFC；32可评、9NA，6项BH显著。A的MYC较高（NES1.955377，q0.009034），效应记忆/细胞毒/TNF-NFκB等较低；Tpex未显著（q0.174392）。共享leading edge不作独立机制或身份判据。
- 15/16患者A单细胞中位UMI较高，A/B细胞数中位30/9；保留深度/组成/同RNA选择边界，不声称新类型、干性或疾病因果。旧蛋白仅引用，n26与本轮RNAn16分开。未新增临床/蛋白/轨迹/TCR/ATAC。
- 实际固定版本、12合成/24执行/878独立算术路径检查PASS（同一执行者，非外部审计）；正式DE和GSEA各一次，原count前后SHA不变。服务器进程已退出，12项暂存文件最终hash不变；1worker×1线程、8GiB上限，正式峰值RSS约967MiB。
- [离线HTML](results/HUMAN_GSE314596_A_VS_B_RNA_01_v1/INDEX.html)；[完整报告](results/HUMAN_GSE314596_A_VS_B_RNA_01_v1/reports/RESULTS.md)。五图PNG/SVG/PDF、全量表格、患者数据、代码、授权、失败修复与校验齐全；HTML浏览器渲染/筛选、图像加载PASS。患者上传拒绝已通过仅传代码、服务器内复用既有同hash数据解决；无未解决技术阻碍。
- 状态：EXECUTION COMPLETE / ARITHMETIC QC PASS / AWAITING CONTROLLER REVIEW / STOPPED。不自动启动下游；行政前快照保留，科学原件未改。

'''
proj.write_text(new+old[nextpos+1:],encoding='utf-8')
with (ROOT/'STATUS.md').open('a',encoding='utf-8') as f:f.write('''

## 2026-10-17 HUMAN-GSE314596-A-VS-B-RNA-01 完成交付

已验证：16对A671/B215，原冻结cluster6及标签不变；完整非定义表达背景530检验，75项BH显著（A高35/A低40），固定41中32可评、6显著。主模型/GSEA各一次，12合成、24执行、878算术核验PASS；原计数SHA前后相同，服务器进程结束。5图和可双击HTML、全量P/q/leading edge/患者方向深度数据及方法适配表保存。A的MYC较高，效应记忆/细胞毒/TNF-NFκB较低，Tpex未显著；深度和已知梯度限制保留。旧蛋白仅并列引用，不作同16患者联合模型。

交付：results/HUMAN_GSE314596_A_VS_B_RNA_01_v1/INDEX.html。状态EXECUTION COMPLETE / ARITHMETIC QC PASS / AWAITING CONTROLLER REVIEW / STOPPED。准备/展示技术失败和修复保留；患者信息未上传，代码在服务器内复用既有数据。无新临床/蛋白/轨迹或下游授权。
''')
dump(R/'receipts/administrative_changes.json',dict(PROJECT_CURRENT_before=sha(R/'administrative_before/PROJECT_CURRENT.md'),PROJECT_CURRENT_after=sha(proj),STATUS_before=sha(R/'administrative_before/STATUS.md'),STATUS_after=sha(ROOT/'STATUS.md'),scientific_source_hashes_unchanged=True))
receipt=dict(utc=datetime.now(timezone.utc).isoformat(),task='HUMAN-GSE314596-A-VS-B-RNA-01',status='EXECUTION_COMPLETE_ARITHMETIC_QC_PASS_AWAITING_CONTROLLER_REVIEW_STOPPED',patients=16,A=671,B=215,genes_tested=530,genes_q05=75,genes_up_q05=35,genes_down_q05=40,programs_total=41,programs_evaluable=32,programs_q05=6,synthetic_checks=12,execution_checks=24,arithmetic_checks=878,arithmetic_audit='same executor independent Python calculations; not external audit',scientific_DE_fits=1,scientific_GSEA_runs=1,raw_count_reads=1,figure_count=5,html_links=len(links),html_functional_checks='PASS',original_inputs_unchanged=True,patient_data_uploaded=False,blocked_initial_upload='Denied before execution; resolved through approved code-only staging and server-internal reuse of SHA-identical existing data',remaining_blockers=[],not_done=['new clinical/protein/trajectory/TCR/ATAC','alternative thresholds','new depth-adjusted model','external cohort validation'])
dump(R/'receipts/DELIVERY_COMPLETE.json',receipt)
files=[]
for p in sorted(R.rglob('*')):
 if not p.is_file() or p.name in ['DELIVERY_MANIFEST.csv','manifest_verification.json'] or 'browser_profile' in p.parts:continue
 files.append(dict(path=p.relative_to(R).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
with (R/'DELIVERY_MANIFEST.csv').open('w',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(files)
assert all(sha(R/x['path'])==x['sha256'] for x in files)
dump(R/'receipts/manifest_verification.json',dict(status='PASS',files=len(files),manifest_sha256=sha(R/'DELIVERY_MANIFEST.csv'),exclusions=['isolated browser profile cache; not a deliverable','manifest and its own verification receipt to avoid circular hashes']))
print(json.dumps(dict(status='DELIVERY_COMPLETE',files=len(files),html_links=len(links),directory=str(R)),ensure_ascii=False))
