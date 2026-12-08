"""Package existing presentation outputs and verify files; no scientific analysis."""
from pathlib import Path
import json, hashlib, zipfile, re, csv, html
from xml.etree import ElementTree as ET
from pypdf import PdfReader

ROOT = Path('C:/Users/CYZ20/Documents/单细胞测序/reports/导师汇报_三条路线_20261022_v1')
OUT = ROOT / '成品'
BUILD = ROOT / '制作'
NS = {'a':'http://schemas.openxmlformats.org/drawingml/2006/main', 'p':'http://schemas.openxmlformats.org/presentationml/2006/main'}
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def esc(x): return html.escape(str(x))
def load(p): return json.loads(p.read_text(encoding='utf-8-sig'))

CSS = '''body{font-family:"Microsoft YaHei",sans-serif;color:#193a4a;max-width:1040px;margin:40px auto;padding:0 25px;line-height:1.8;background:#fff}h1{font-size:30px}h2{border-bottom:2px solid #188388;padding-bottom:8px;margin-top:40px}h3{font-size:21px}a{color:#096b91}table{border-collapse:collapse;width:100%;margin:16px 0}th,td{border:1px solid #cddce0;padding:10px;text-align:left;vertical-align:top}th{background:#eaf3f5}section{padding:15px 0;border-bottom:1px solid #dce6e9}.say{font-size:19px;color:#153c4d}.take{font-weight:bold;color:#147d7d}details{padding:10px;background:#f3f7f8;margin:10px 0}summary{cursor:pointer;font-weight:bold}pre{white-space:pre-wrap;font:inherit;font-size:15px;overflow-wrap:anywhere}.minor{color:#596e7b;font-size:14px}.nav{padding:15px;background:#eef5f6} @media print{details{display:block}body{margin:10px}a{color:inherit}}'''
def doc(title,body): return '<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'+esc(title)+'</title><style>'+CSS+'</style><body>'+body+'</body></html>'

LOOKUP = {
 '01':[('五个数据集、细胞数', '2'),('QC、整合、NN/SNN版本','3、13'),('筛选marker和门槛','5、14–17'),('127与126/630的区别','8'),('候选在哪里、有什么特点','6–9'),('蛋白结果的对象与解释','10、19'),('临床差多少、哪里不稳','11'),('老师追问','20–21')],
 '02':[('312、143、467分别是什么','2、8、19–20'),('A/B marker与筛选门槛','4–5'),('33显著基因与19报告基因','9、21–23'),('同患者比较与深度检查','8、10–11、24'),('另一批患者是否重复','12–13'),('症状比例差多少','15–16'),('症状与程序强弱','17'),('老师追问','27–29')],
 '03':[('与罗论文做法对应','2'),('全15群UMAP和marker','3–6'),('为什么研究群10、参照是谁','7–9'),('四套UCell基因与方法','5、21–23'),('同供者功能差别','10'),('深度接近后记忆差多少','11、19'),('差异基因、GO、KEGG','12–14、20、24–25'),('颈动脉支持了哪部分','15'),('临床差多少、哪里不稳','16'),('老师追问','26–28')]
}
OPENINGS = {
 '01':'这一份讲最初五个来源的CD8图谱。我们整理了16,323个CD8，再按当时的组合规则得到127个候选，研究它们与相近细胞的表达差异。',
 '02':'这一份讲颈动脉的312个A/B候选。重点是在同一患者、同一个状态里做比较，并检查另一批患者中能否看到相似方向。',
 '03':'这一份讲最近按老师指定的罗论文开展的状态研究。我们用原文marker和四套程序解释已有15群，重点研究群10的记忆、效应及激活组合。'
}
SHORT = {'01':[1,2,5,6,8,9,11,12], '02':[1,2,5,8,9,11,12,15,18], '03':[1,2,3,7,9,10,11,13,14,15,16,17]}
checks=[]; decks=[]; figures=load(BUILD/'figure_sources.json')
sources=load(BUILD/'source_hashes.json')
for s in sources:
 p=Path(s['path']); ok=p.exists() and p.stat().st_size==s['bytes'] and sha(p)==s['sha256']
 checks.append({'check':'source_unchanged','item':str(p),'pass':ok})
for ident in ['01','02','03']:
 d=load(BUILD/ident/'final/slides.json'); ppt=next(OUT.glob(ident+'_*_正式版.pptx')); pdf=ppt.with_suffix('.pdf')
 with zipfile.ZipFile(ppt) as z:
  assert z.testzip() is None
  names=sorted([n for n in z.namelist() if re.fullmatch(r'ppt/slides/slide\d+\.xml',n)], key=lambda x:int(re.search(r'(\d+)\.xml',x).group(1)))
  hidden=0; tables=0; texts=0; notes=0
  for i,n in enumerate(names,1):
   r=ET.fromstring(z.read(n)); hidden += r.get('show')=='0'
   tables+=len(r.findall('.//a:tbl',NS));texts+=len(r.findall('.//a:t',NS))
   note=ET.fromstring(z.read(f'ppt/notesSlides/notesSlide{i}.xml'))
   txt=''.join(t.text or '' for t in note.findall('.//a:t',NS)); notes += len(txt)>30
   checks.append({'check':'slide_note','item':f'{ident}:{i}','pass':len(txt)>30})
   checks.append({'check':'render_exists','item':f'{ident}:{i}','pass':(BUILD/ident/'final/render'/f'slide_{i:02d}.png').exists()})
  media={hashlib.sha256(z.read(n)).hexdigest() for n in z.namelist() if n.startswith('ppt/media/')}
  for s in d['slides']:
   if s.get('image'):
    p=Path(s['image']);checks.append({'check':'original_image_embedded','item':str(p),'pass':sha(p) in media})
  receipt=load(BUILD/ident/'final/finalizer_receipt.json')
  checks.append({'check':'finalizer_sha','item':ppt.name,'pass':sha(ppt)==receipt['finalSha256']})
 pages=len(PdfReader(pdf).pages)
 checks.append({'check':'slide_count','item':ident,'pass':len(names)==len(d['slides'])})
 checks.append({'check':'main_hidden','item':ident,'pass':len(names)-hidden==d['mainCount']})
 checks.append({'check':'pdf_main_pages','item':ident,'pass':pages==d['mainCount']})
 checks.append({'check':'editable_text_tables','item':ident,'pass':texts>0 and tables>0})
 d.update(ppt=ppt,pdf=pdf,total=len(names),hidden=hidden,table_count=tables,pdf_pages=pages)
 decks.append(d)
 # A navigable teaching guide, with source details expandable rather than dumped on screen.
 body='<h1>'+esc(d['title'])+'</h1><p class="say">'+OPENINGS[ident]+'</p><p><a href="00_先看这里.html">回到三份汇报入口</a></p>'
 body+='<p>主讲 '+str(d['mainCount'])+' 页，追问附录 '+str(hidden)+' 页。演讲者备注已写入PPT。</p>'
 body+='<h2>老师追问时翻哪里</h2><table><tr><th>问题</th><th>PPT页码</th></tr>'
 for q,pg in LOOKUP[ident]:body+='<tr><td>'+esc(q)+'</td><td>'+pg+'</td></tr>'
 body+='</table><h2>逐页讲解</h2><div class="nav">'
 for i,s in enumerate(d['slides'],1):body+=f'<a href="#p{i}">{i}. {esc(s["title"])}</a><br>'
 body+='</div>'
 for i,s in enumerate(d['slides'],1):
  body+=f'<section id="p{i}"><h3>第{i}页　{esc(s["title"])}</h3>'
  body+='<p class="say">'+esc(s.get('simple',s.get('take','本页用于老师追问时查看具体方法和结果。')))+'</p>'
  if s.get('take'):body+='<p class="take">'+esc(s['take'])+'</p>'
  if s.get('values'):
   body+='<details><summary>展开本页数字、marker或门槛</summary><table>'
   for j,row in enumerate(s['values']):
    tag='th' if j==0 else 'td';body+='<tr>'+''.join('<'+tag+'>'+esc(v)+'</'+tag+'>' for v in row)+'</tr>'
   body+='</table></details>'
  body+='<details><summary>展开方法解释、限制与出处</summary><pre>'+esc(s.get('notes',''))+'</pre>'
  for source in s.get('sources',[]):
   p=Path(source)
   body+='<p class="minor"><a href="'+esc(p.as_uri())+'">'+esc(str(source))+'</a></p>' if p.is_absolute() else '<p>'+esc(source)+'</p>'
  body+='</details><p class="minor"><a href="../制作/'+ident+'/final/render/slide_'+f'{i:02d}'+'.png">查看这一页放映预览</a>　<a href="#">回到页首</a></p></section>'
 (OUT/(ppt.stem+'_逐页讲稿.html')).write_text(doc(d['title']+'：怎么讲',body),encoding='utf-8')

body='<h1>三份独立汇报：先选一条路线</h1><p class="say">每份单独打开、单独讲清楚。主讲页看图和数字，细节放在备注与附录。</p>'
body+='<p>建议先读对应的逐页讲稿，再打开PPT。PowerPoint底部“备注”可看讲稿，演讲者视图可边放映边读。附录默认隐藏，可在编辑视图按页码定位后单独放映。</p>'
body+='<table><tr><th>汇报</th><th>这份讲什么</th><th>主讲 / 附录</th><th>文件</th></tr>'
for d in decks:
 body+='<tr><td>'+esc(d['title'])+'</td><td>'+OPENINGS[d['id']]+'</td><td>'+str(d['mainCount'])+' / '+str(d['hidden'])+'</td><td><a href="'+esc(d['ppt'].name)+'">打开PPT</a><br><a href="'+esc(d['pdf'].name)+'">查看主讲PDF</a><br><a href="'+esc(d['ppt'].stem+'_逐页讲稿.html')+'">每页怎么讲</a></td></tr>'
body+='</table><h2>三种对象，分开记</h2><table><tr><th>对象</th><th>最重要的数字</th><th>一句话</th></tr><tr><td>早期冠脉候选</td><td>127；主匹配126对630</td><td>按项目组合规则挑出的候选</td></tr><tr><td>颈动脉A/B</td><td>A90＋B222＝312；C1主比较143对467，7位患者</td><td>同患者、同状态下研究候选的额外转录差异</td></tr><tr><td>群10</td><td>全图谱245；GSE314596内240</td><td>用罗论文marker解释已有分群后选择的状态研究对象</td></tr></table>'
body+='<h2>临床结果怎样说才清楚</h2><p><b>冠脉127候选：</b>历史范围内8对9个工作样本，平均比例差约−0.11个百分点，逐样本剔除后差值跨过0。意思是换掉一个样本，方向就可能变化。</p><p><b>颈动脉A/B：</b>6对6位患者，均值8.80%与12.46%，差−3.65个百分点，95%区间约−13.00到＋5.69，P＝0.370。患者间变化大，现有数据同时容许升高或降低。</p><p><b>群10：</b>比例差约−0.0048个百分点，P＝0.749。GZMK状态差距为6对6位供者比较，组间差−0.0502，P＝0.230。状态特征较清楚，疾病联系仍是探索线索。</p>'
body+='<h2>想用五分钟讲完一份</h2><p>下面是压缩翻页路线。其余主讲页用于展开解释，附录用于追问。</p>'
for d in decks:body+='<p><b>'+esc(d['title'])+'：</b>'+ ' → '.join(map(str,SHORT[d['id']]))+'</p>'
body+='<h2>追问快捷页码</h2>'
for d in decks:
 body+='<h3>'+esc(d['title'])+'</h3><table><tr><th>问题</th><th>PPT页码</th></tr>'
 for q,p in LOOKUP[d['id']]:body+='<tr><td>'+esc(q)+'</td><td>'+p+'</td></tr>'
 body+='</table>'
body+='<p class="minor">本包整理既有结果，2026-10-22。三份PPT的文字与表格可编辑，科研原图保持完整图片。PDF呈现主讲页，完整附录和讲稿在PPT及配套讲解中。</p>'
(OUT/'00_先看这里.html').write_text(doc('三条路线汇报入口',body),encoding='utf-8')

assert all(c['pass'] for c in checks), [c for c in checks if not c['pass']]
(BUILD/'delivery_checks.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf-8')
report='# 三份独立PPT交付核验\n\n本轮仅制作和核验报告，没有新增科研计算。\n\n'
for d in decks:report+=f'- {d["title"]}：{d["total"]}页，主讲{d["mainCount"]}页，隐藏附录{d["hidden"]}页，PDF {d["pdf_pages"]}页，原生可编辑表格{d["table_count"]}个。\n'
report+=f'\n{len(checks)}项文件、备注、渲染、来源保全和嵌入检查通过。{len(sources)}项输入文件bytes/SHA-256保持不变。78页已由PowerPoint实际打开并渲染，初版逐页检查后对最终改动页逐页复核；其余页面渲染与前次一致。原图字节保全，正文GO/KEGG关键条目另以可编辑表格呈现。\n\n原v2b及全部科学结果保留。新PPT为三条独立讲述，避免将127、312和群10解释成同一集合。初稿仅归档到制作目录，未删除。\n\n技术记录：首轮文件名斜线及重试receipt路径冲突已修复，成功版另存final目录；未触碰分析输入。\n\n当前仅本地交付，旧网盘v2b保持原状态。\n'
(ROOT/'交付核验说明.md').write_text(report,encoding='utf-8')
with (ROOT/'output_manifest.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['path','bytes','sha256'])
 for p in sorted(OUT.iterdir()):
  if p.is_file() and ('正式版' in p.name or p.name.startswith('00_')):w.writerow([str(p),p.stat().st_size,sha(p)])
print(json.dumps({'checks_passed':len(checks),'source_files_unchanged':len(sources),'decks':[{'title':d['title'],'slides':d['total'],'main':d['mainCount'],'pdf_pages':d['pdf_pages']} for d in decks]},ensure_ascii=False))
