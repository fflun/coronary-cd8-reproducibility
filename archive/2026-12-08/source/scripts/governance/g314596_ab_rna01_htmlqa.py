from pathlib import Path
import subprocess,json,tempfile,html,re
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/HUMAN_GSE314596_A_VS_B_RNA_01_v1';Q=R/'visual_qa'
Q.mkdir(exist_ok=True)
chrome='C:/Program Files/Google/Chrome/Application/chrome.exe'
profile=Path(tempfile.mkdtemp(prefix='g314596_ab_htmlqa_'))
common=[chrome,'--headless=new','--disable-gpu','--disable-background-networking','--disable-extensions','--no-first-run','--no-default-browser-check','--hide-scrollbars','--user-data-dir='+str(profile),'--window-size=1440,1100','--virtual-time-budget=2000']
args=common+['--screenshot='+str(Q/'INDEX_top.png'),(R/'INDEX.html').as_uri()]
p=subprocess.run(args,capture_output=True,timeout=40,creationflags=subprocess.CREATE_NO_WINDOW)
(Q/'render2.stdout').write_bytes(p.stdout);(Q/'render2.stderr').write_bytes(p.stderr)
assert p.returncode==0 and (Q/'INDEX_top.png').exists(),f'Headless render exit={p.returncode}'
script='''<script>window.addEventListener('load',()=>{let checks={geneRows:document.querySelectorAll('#genes tbody tr').length,programRows:document.querySelectorAll('#programs tbody tr').length,imagesLoaded:[...document.images].every(i=>i.complete&&i.naturalWidth>0)};filterRows({value:'CST7'},'genes');checks.filteredCST7=[...document.querySelectorAll('#genes tbody tr')].filter(r=>!r.hidden).length;filterRows({value:''},'genes');checks.resetGenes=[...document.querySelectorAll('#genes tbody tr')].filter(r=>!r.hidden).length;let e=document.createElement('pre');e.id='qa_receipt';e.textContent=JSON.stringify(checks);document.body.append(e);});</script>'''
text=(R/'INDEX.html').read_text(encoding='utf-8').replace('<meta charset="utf-8">','<meta charset="utf-8"><base href="../">').replace('</html>',script+'</html>')
page=Q/'INDEX_functional_check.html';page.write_text(text,encoding='utf-8')
p=subprocess.run(common+['--dump-dom',page.as_uri()],capture_output=True,timeout=40,creationflags=subprocess.CREATE_NO_WINDOW)
(Q/'functional.stderr').write_bytes(p.stderr)
dom=p.stdout.decode('utf-8',errors='replace');m=re.search(r'<pre id="qa_receipt">(.*?)</pre>',dom,re.S);assert m
checks=json.loads(html.unescape(m.group(1)));assert checks==dict(geneRows=530,programRows=41,imagesLoaded=True,filteredCST7=1,resetGenes=530)
rec=dict(status='PASS',render_exit=0,functional_exit=p.returncode,checks=checks,browser='Chrome headless; isolated temporary profile; no user browser profile',page=str(R/'INDEX.html'),screenshot=str(Q/'INDEX_top.png'))
(Q/'html_browser_QA.json').write_text(json.dumps(rec,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(rec,ensure_ascii=False))
