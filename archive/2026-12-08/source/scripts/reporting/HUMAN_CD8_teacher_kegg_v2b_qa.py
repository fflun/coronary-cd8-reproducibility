from pathlib import Path
import csv,hashlib,json,re,zipfile,xml.etree.ElementTree as ET,html
from PIL import Image,ImageChops,ImageDraw
import fitz
ROOT=Path('C:/Users/CYZ20/Documents/单细胞测序')
D=ROOT/'reports/导师汇报_20261022_v2b'; O=D/'成品'; W=D/'制作'
OLD=ROOT/'reports/导师汇报_20261021_v2a'
P=O/'01_人源动脉CD8_导师汇报_v2b_KEGG已补齐.pptx'
ns={'a':'http://schemas.openxmlformats.org/drawingml/2006/main','p':'http://schemas.openxmlformats.org/presentationml/2006/main'}
checks=[]
def ck(n,v,detail=''): checks.append({'check':n,'pass':bool(v),'detail':str(detail)})
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
with zipfile.ZipFile(P) as z,zipfile.ZipFile(OLD/'成品/人源动脉CD8_导师汇报_v2a_含五分钟备注.pptx') as old:
 slides=[n for n in z.namelist() if re.fullmatch(r'ppt/slides/slide\d+.xml',n)]
 ck('48 slides',len(slides)==48,len(slides))
 alltexts=[]; allnotes=[]; tables=0
 for i in range(1,49):
  e=ET.fromstring(z.read(f'ppt/slides/slide{i}.xml'))
  t='\n'.join(x.text or '' for x in e.findall('.//a:t',ns));alltexts.append(t)
  n=ET.fromstring(z.read(f'ppt/notesSlides/notesSlide{i}.xml'))
  nt='\n'.join(x.text or '' for x in n.findall('.//a:t',ns));allnotes.append(nt)
  ck(f'notes {i}',len(nt)>100)
  ck(f'hidden state {i}',(e.get('show')=='0')==(i>18),e.get('show'))
  ck(f'render {i}',(W/f'render/slide_{i:02}.png').is_file())
  tables+=len(e.findall('.//a:tbl',ns))
  ck(f'no stale current KEGG {i}',not re.search('KEGG(?:尚未完成|还未完成|因资源不可用未评价)',t+'\n'+nt))
 ck('34 editable tables',tables==34,tables)
 ck('new KEGG summary',all(x in alltexts[46] for x in ['24 / 203','0 / 117','2,343','4.04','7.72']))
 media={hashlib.sha256(z.read(n)).hexdigest() for n in z.namelist() if n.startswith('ppt/media/')}
 oldmedia={hashlib.sha256(old.read(n)).hexdigest() for n in old.namelist() if n.startswith('ppt/media/')}
 ck('all original images preserved',oldmedia.issubset(media))
 ck('KEGG original embedded',sha(ROOT/'results/figures/HUMAN_CD8_LUO_KEGG_RESUME_20261022/01_KEGG_context.png') in media)
 e=ET.fromstring(z.read('ppt/presentation.xml'))
 show=e.find('.//p:custShow',ns)
 ck('custom show',show is not None and show.get('name')=='5分钟汇报')
 # Detect unexpected text changes on all unedited slides (date update allowed).
 for i in range(1,47):
  if i in [2,3,13,17]:continue
  ot='\n'.join(x.text or '' for x in ET.fromstring(old.read(f'ppt/slides/slide{i}.xml')).findall('.//a:t',ns))
  ck(f'unchanged text except date {i}',ot.replace('2026-10-21  阶段汇报','2026-10-22  阶段汇报')==alltexts[i-1])
  a=Image.open(OLD/f'制作/render/slide_{i:02}.png').convert('RGB').crop((0,0,1600,840))
  b=Image.open(W/f'render/slide_{i:02}.png').convert('RGB').crop((0,0,1600,840))
  ck(f'unchanged visual body {i}',ImageChops.difference(a,b).getbbox() is None)
for x in json.loads((W/'sources_pre.json').read_text('utf-8')):
 if x['role']=='preserve':ck('source preserved '+Path(x['path']).name,sha(Path(x['path']))==x['sha256'])
faq=(O/'03_老师追问_先短答再讲细节.md').read_text('utf-8')
ck('40 current questions',len(re.findall(r'^### \d+\.',faq,re.M))==40)
ck('all short and detailed',faq.count('**先答：**')==40 and faq.count('**追问再说：**')==40)
pdf=fitz.open(O/'04_主讲18页_KEGG已补齐.pdf');ck('18 page PDF',len(pdf)==18,len(pdf))
ck('PDF KEGG updated','24' in pdf[12].get_text() and 'KEGG' in pdf[12].get_text())
for i,p in enumerate(pdf):p.get_pixmap(matrix=fitz.Matrix(0.65,0.65)).save(W/f'pdf_{i+1:02}.png')
pdf.close()
def inline(t):
 t=html.escape(t);return re.sub(r'\*\*(.*?)\*\*',r'<strong>\1</strong>',t)
def render_md(t):
 out=[];intable=False
 for line in t.splitlines():
  if line.startswith('|'):
   if re.fullmatch(r'[|:\- ]+',line):continue
   if not intable:out.append('<table>');intable=True
   out.append('<tr>'+''.join('<td>'+inline(c.strip())+'</td>' for c in line.strip('|').split('|'))+'</tr>');continue
  if intable:out.append('</table>');intable=False
  if not line.strip():continue
  m=re.match(r'^(#{1,3}) (.*)',line)
  if m:out.append(f'<h{len(m[1])}>'+inline(m[2])+f'</h{len(m[1])}>')
  else:out.append('<p>'+inline(line)+'</p>')
 if intable:out.append('</table>')
 return '\n'.join(out)
css='body{font:18px/1.8 "Microsoft YaHei",sans-serif;max-width:960px;margin:32px auto;padding:0 24px;color:#173043}h1{font-size:30px}h2{margin-top:48px;color:#14636c}h3{margin-top:32px;border-top:1px solid #d9e1e6;padding-top:22px}table{border-collapse:collapse;width:100%;font-size:16px}td{border:1px solid #cad6dd;padding:9px}nav{padding:16px;background:#eef4f5}a{color:#14636c}@media print{body{font-size:12pt}h3{break-after:avoid}p{orphans:3;widows:3}}'
for stem in ['00_先看这里','02_五分钟口头汇报_翻页版','03_老师追问_先短答再讲细节']:
 t=(O/(stem+'.md')).read_text('utf-8')
 (O/(stem+'.txt')).write_text(t,encoding='utf-8')
 (O/(stem+'.html')).write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>'+html.escape(stem)+'</title><style>'+css+'</style><nav>本版KEGG已补齐。先看五分钟稿，再查40问细节。</nav>'+render_md(t)+'</html>',encoding='utf-8')
# Contact sheets are QA-only, not scientific figures.
for start in [1,13,25,37]:
 canvas=Image.new('RGB',(1200,4*188),'#d5dde1');draw=ImageDraw.Draw(canvas)
 for j,i in enumerate(range(start,min(start+12,49))):
  im=Image.open(W/f'render/slide_{i:02}.png').convert('RGB');im.thumbnail((392,220))
  # Three per row, four rows, preserve 16:9 at 300x169.
  im.thumbnail((300,169));x=(j%3)*400;y=(j//3)*188
  canvas.paste(im,(x,y+18));draw.text((x,y),str(i),fill='black')
 canvas.save(W/f'contact_{start}.jpg')
(W/'qa_checks.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf-8')
with (W/'qa_checks.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['check','pass','detail']);w.writeheader();w.writerows(checks)
with (O/'output_manifest.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['file','bytes','sha256']);w.writeheader()
 for p in sorted(O.iterdir()):
  if p.is_file() and p.name!='output_manifest.csv':w.writerow({'file':p.name,'bytes':p.stat().st_size,'sha256':sha(p)})
print(json.dumps({'checks':len(checks),'fail':[c for c in checks if not c['pass']]},ensure_ascii=False))
assert all(c['pass'] for c in checks)
