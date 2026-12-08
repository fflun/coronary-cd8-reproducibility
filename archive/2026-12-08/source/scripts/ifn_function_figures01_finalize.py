"""Record completed visual review, preserve administrative history, seal delivery."""
from pathlib import Path
import json,hashlib,datetime,shutil,csv,re
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_IFN_FUNCTION_FIGURES_01_v1';S=R/'results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(n,x):(W/n).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
qa=json.loads((W/'receipts/NUMERIC_AND_SOURCE_QA.json').read_text(encoding='utf-8'));assert qa['status']=='PASS'
for z in csv.DictReader((W/'tables/SOURCE_MANIFEST.csv').open(encoding='utf-8-sig')):assert sha(R/z['path'])==z['sha256']
for z in json.loads((S/'DELIVERY_MANIFEST.json').read_text(encoding='utf-8'))['files']:assert sha(S/z['path'])==z['sha256']
figs=sorted((W/'figures').glob('*.png'));assert len(figs)==4
put('receipts/VISUAL_QA.json',{'status':'PASS','time_utc':now,'reviewed':[{'png':p.name,'png_sha256':sha(p),'pdf_sha256':sha(p.with_suffix('.pdf')),'actual_pdf_render':'PDF_RENDER_'+p.stem+'.png'} for p in figs],'observations':['Chinese font and signed values readable','Six functional panels preserved; labels and legends do not overlap after layout repair','Baseline and depth separate; NOT RUN and qNA explicitly visible','Gene logFC and pathway NES use separate labeled scales; no value exceeds the selected bounds','Patient dots and existing median/IQR retained; no CI claimed','Original36 versus planned12 IFN family results visible side by side'],'repairs':'Initial title overlap retained in logs; grid spacing repaired. Near-zero coefficients retain signs. IFN context colorbar added. No biological values changed.','browser_HTML_visual_QA':'NOT_PERFORMED; static HTML structure, UTF8 and local links checked','formal_color_vision_simulation':'NOT_PERFORMED; numeric signs, stars, LE letters and row labels provide redundant encoding'})
# Exact current administrative snapshots, preserving any intervening changes.
before={}
for n in ['PROJECT_CURRENT.md','STATUS.md']:
 p=R/n;before[n]=sha(p);shutil.copyfile(p,W/'inputs'/('ADMIN_BEFORE_FINAL_'+n))
entry='''## 当前完成：2026-10-19 IFN六功能栏图文与ADT名录

用户批准的三项已完成：六功能栏基线/已有depth图、原TMM log2CPM患者Δ分布、原IFN校正家族图，共4套PNG/PDF；分功能中文结果正文；GSE314596/GSE253902冻结ADT名录只读核查。独立目录HUMAN_CD8_IFN_FUNCTION_FIGURES_01_v1，六栏只是排版，不是新集合或评分。

已验证：110条关注基因分支记录（含单列IFN交叉LY6E）、100条对应原41程序记录、517条关注成员患者位置（图中10基因470点），并完整保留2240成员及470程序源表。五baseline背景GZMA/细胞毒程序负向较一致，MHC/加工成员及TCR/AP1/NFAT/CD69不同步；TR_Tcm为同队列补充，不是第五独立队列。RNAdepth原41 NOT_RUN、gene qNA与无depth患者Δ均保留。原36 q0.030921与计划12 q0.057976并列。

已验证：314596面板279=270非同型+9同型，253902面板283=274非同型+9同型；两者均含HLA-DR、pan-HLA-I、CD74、CD69、CD38；B2M只在253902冻结名录找到Beta2-microglobulin_ADT。克隆未记录；重点现成本地目标列只确认旧范围314596 CD38和253902 CD69，不能直接当当前比较验证。无新表达导出、门控或检验。

3592项来源/数值/符号/缺失语义/链接核查PASS，4PNG与4PDF实际渲染目视通过；25读取源及上一交付哈希不变。初版标题重叠只修布局，证据保留；无新安装/模型/归一化/DE/GSEA/统计检验/服务器连接，EF保持封存，未更改模型/思考深度/快速模式。待验证：实际杀伤/呈递/刺激响应及因果，ADT克隆与后续同背景端点；计划：仅下一步可行性审阅，不自动导出。

交付：[可读INDEX](results/HUMAN_CD8_IFN_FUNCTION_FIGURES_01_v1/INDEX.html) · [分功能正文](results/HUMAN_CD8_IFN_FUNCTION_FIGURES_01_v1/reports/RESULTS_BY_FUNCTION.md) · [ADT清单](results/HUMAN_CD8_IFN_FUNCTION_FIGURES_01_v1/reports/ADT_CATALOGUE_REVIEW.md)。FIGURES / NARRATIVE / CATALOGUE COMPLETE，等待审阅。

'''
entry=entry.replace('3592项',str(qa['checks'])+'项')
p=R/'PROJECT_CURRENT.md';p.write_bytes(entry.encode('utf-8')+p.read_bytes())
with (R/'STATUS.md').open('ab') as f:f.write(('\n\n'+entry).encode('utf-8'))
put('receipts/ADMIN_UPDATE.json',{'time_utc':now,'before':before,'after':{n:sha(R/n) for n in before},'scientific_inputs_changed':False,'snapshots':'inputs/ADMIN_BEFORE_FINAL_*.md; task-start snapshots retained separately'})
put('receipts/DELIVERY_COMPLETE.json',{'status':'COMPLETE','time_utc':now,'figures_png':4,'figures_pdf':4,'source_files':25,'numeric_source_encoding_checks':qa['checks'],'visual_qa':'PASS_PNG_AND_ACTUAL_PDF_RENDER','new_statistical_tests':0,'new_models':0,'new_GSEA':0,'new_expression_exports':0,'new_normalization':0,'original_results_unchanged':True,'remaining_execution_blockers':[],'evidence_limits':['No causal or functional validation','No existing depth-conditional patient delta','RNA-depth original41 not run; gene q not calculated','Antibody clones absent from reviewed frozen catalogues','Existing CD38/CD69 exports belong to earlier backgrounds; other current endpoints not exported']})
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
for p in (W/'code').glob('*.py'):assert sha(p)==sha(R/'scripts'/p.name)
p=W/'INDEX.html';t=p.read_text(encoding='utf-8');assert '<pre class="prose">' not in t and '<table>' in t
t=t.replace('</main>','<p><a href="DELIVERY_MANIFEST.json">交付SHA清单</a> · <a href="receipts/DELIVERY_COMPLETE.json">完成回执</a> · <a href="receipts/VISUAL_QA.json">视觉核查</a></p></main>');p.write_text(t,encoding='utf-8')
items=[{'path':p.relative_to(W).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(W.rglob('*')) if p.is_file() and p.name!='DELIVERY_MANIFEST.json']
put('DELIVERY_MANIFEST.json',{'time_utc':now,'files':items,'excluded':'DELIVERY_MANIFEST.json itself'})
for link in re.findall(r'(?:href|src)="([^"]+)"',t):
 if not link.startswith(('http:','https:','#')):assert (W/link).is_file(),link
assert all(sha(W/z['path'])==z['sha256'] for z in items)
print(json.dumps({'status':'COMPLETE','files_in_manifest':len(items),'manifest_sha256':sha(W/'DELIVERY_MANIFEST.json'),'checks':qa['checks']},ensure_ascii=False))
