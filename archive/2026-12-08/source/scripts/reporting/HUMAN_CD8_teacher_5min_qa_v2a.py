"""Presentation text, notes, routing, source preservation and rendered pixel QA only."""
from pathlib import Path
import json,hashlib,zipfile,csv,posixpath
from xml.etree import ElementTree as ET
from PIL import Image,ImageChops
ROOT=Path(r'C:\Users\CYZ20\Documents\单细胞测序')
DIR=ROOT/'reports/导师汇报_20261021_v2a'; WORK=DIR/'制作'; OUT=DIR/'成品'
OLD=ROOT/'reports/导师汇报_20261021_v2'
source=OLD/'成品/人源动脉CD8_导师进展汇报_v2.pptx'
final=OUT/'人源动脉CD8_导师汇报_v2a_含五分钟备注.pptx'
ns={'p':'http://schemas.openxmlformats.org/presentationml/2006/main','a':'http://schemas.openxmlformats.org/drawingml/2006/main','r':'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
text=lambda root:''.join(n.text or '' for n in root.findall('.//a:t',ns))
checks=[]
def add(name,ok,**details):checks.append(dict(check=name,pass_=bool(ok),**details))
segments=json.loads((WORK/'segments_timed.json').read_text('utf-8'))
original_notes=json.loads((WORK/'notes_before.json').read_text('utf-8'))
with zipfile.ZipFile(source) as a,zipfile.ZipFile(final) as b:
    ar=ET.fromstring(a.read('ppt/presentation.xml')); br=ET.fromstring(b.read('ppt/presentation.xml'))
    add('46 slides retained',len(br.findall('p:sldIdLst/p:sldId',ns))==46)
    add('slide dimensions unchanged',ar.find('p:sldSz',ns).attrib==br.find('p:sldSz',ns).attrib)
    native=0
    for i in range(1,47):
        s1=ET.fromstring(a.read(f'ppt/slides/slide{i}.xml'));s2=ET.fromstring(b.read(f'ppt/slides/slide{i}.xml'))
        add(f'slide {i} content unchanged',text(s1)==text(s2))
        add(f'slide {i} visibility unchanged',s1.get('show','1')==s2.get('show','1'))
        native+=len(s2.findall('.//a:tbl',ns))
        note=text(ET.fromstring(b.read(f'ppt/notesSlides/notesSlide{i}.xml')))
        add(f'slide {i} retains detailed notes',original_notes[i-1].replace('\n','').replace('\r','') in note.replace('\n','').replace('\r',''))
        seg=next((s for s in segments if s['page']==i),None)
        if seg:
            add(f'slide {i} short script present',seg['speech'] in note)
            add(f'slide {i} next-page cue',f"第{seg['next']}页" in note if seg['next'] else '本段结束后停下' in note)
        else:add(f'slide {i} skip cue','本页跳过' in note)
    add('native tables preserved',native==33,count=native)
    oldmedia={hashlib.sha256(a.read(n)).hexdigest() for n in a.namelist() if n.startswith('ppt/media/')}
    newmedia={hashlib.sha256(b.read(n)).hexdigest() for n in b.namelist() if n.startswith('ppt/media/')}
    add('all source media preserved',oldmedia<=newmedia)
    shows=br.findall('p:custShowLst/p:custShow',ns)
    show=next(s for s in shows if s.get('name')=='5分钟汇报')
    ordered=br.findall('p:sldIdLst/p:sldId',ns)
    rid_to_page={s.get('{'+ns['r']+'}id'):i+1 for i,s in enumerate(ordered)}
    actual=[rid_to_page[s.get('{'+ns['r']+'}id')] for s in show.findall('p:sldLst/p:sld',ns)]
    add('12-stop custom show order',actual==[s['page'] for s in segments],route=actual)
    props=ET.fromstring(b.read('ppt/presProps.xml'))
    default=props.find('p:showPr/p:custShow',ns)
    add('default show is 5 minute route',default is not None and default.get('id')==show.get('id'))
    add('manual advancement',props.find('p:showPr',ns).get('useTimings','1')=='0')
pixel_diff=[]
for i in range(1,47):
    old=Image.open(OLD/f'制作/render/slide_{i:02}.png').convert('RGB')
    new=Image.open(WORK/f'render/slide_{i:02}.png').convert('RGB')
    same=old.size==new.size and ImageChops.difference(old,new).getbbox() is None
    if not same:pixel_diff.append(i)
    add(f'slide {i} rendered unchanged',same)
for r in json.loads((WORK/'sources_pre.json').read_text('utf-8')):
    add('source unchanged '+r['path'],sha(Path(r['path']))==r['sha256'])
guide=(OUT/'五分钟口头汇报_翻页版.md').read_text('utf-8')
for s in segments:add('guide matches short script '+str(s['page']),s['speech'] in guide)
report={'status':'PASS' if all(x['pass_'] for x in checks) else 'RETURN','checks':checks,'changed_render_pages':pixel_diff,'note':'This checks presentation artifacts only, not new scientific analysis.'}
(WORK/'delivery_qa.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
with (OUT/'output_manifest.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['file','bytes','sha256']);w.writeheader()
    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.name!='output_manifest.csv':w.writerow(dict(file=p.name,bytes=p.stat().st_size,sha256=sha(p)))
print(json.dumps({'status':report['status'],'checks':len(checks),'changed_render_pages':pixel_diff},ensure_ascii=False))
for c in checks:
    if not c['pass_']:print('CHECK',c)
