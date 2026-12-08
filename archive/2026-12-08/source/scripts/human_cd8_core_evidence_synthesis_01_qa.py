from pathlib import Path
import json,hashlib,subprocess,tempfile
from html.parser import HTMLParser
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
out=ROOT/'results/HUMAN_CD8_CORE_EVIDENCE_SYNTHESIS_01_v1'
print('QA start',flush=True)
class Links(HTMLParser):
 def __init__(self):super().__init__();self.links=[]
 def handle_starttag(self,tag,attrs):
  for k,v in attrs:
   if k in ['href','src'] and not v.startswith(('http','#')):self.links.append(v)
parser=Links();parser.feed((out/'INDEX.html').read_text('utf-8'))
missing=[s for s in parser.links if not (out/s).exists()]
result={'local_missing_links':missing,'static_links_checked':len(parser.links)}
for f,n in [('clinical_GSE314596_all48_original.csv',48),('clinical_GSE314596_all24_regressions_original.csv',24),('clinical_Pauli_all8_original.csv',8)]:
 d=pd.read_csv(out/'tables'/f);assert len(d)==n and not (d.q<.05).any()
 if n==24:assert not (d.p<.05).any()
 result[f]={'rows':len(d),'q_lt05':int((d.q<.05).sum())}
assert not missing
print('static checks complete',flush=True)
try:
 exe=next((Path.home()/'AppData/Local/ms-playwright/chromium-1234').rglob('chrome.exe'))
 profile=Path(tempfile.mkdtemp(prefix='cd8_synthesis_render_'))
 args=[str(exe),'--headless','--disable-gpu','--no-first-run','--no-default-browser-check','--disable-background-networking','--user-data-dir='+str(profile),'--window-size=1440,1050','--screenshot='+str(out/'receipts/html_top.png'),(out/'INDEX.html').as_uri()]
 proc=subprocess.run(args,capture_output=True,timeout=25,creationflags=subprocess.CREATE_NO_WINDOW)
 (out/'receipts/browser_stdout.txt').write_bytes(proc.stdout)
 (out/'receipts/browser_stderr.txt').write_bytes(proc.stderr)
 result['browser_exit_code']=proc.returncode
 result['browser_status']='SCREENSHOT_CREATED' if (out/'receipts/html_top.png').exists() else 'INCOMPLETE'
 result['interactive_search_test']='NOT_RUN; Playwright driver startup stalled and was stopped; CLI static render only'
except Exception as exc:
 result['browser_status']='INCOMPLETE';result['browser_error']=str(exc)
(out/'receipts/HTML_QA.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(result,ensure_ascii=False,indent=2),flush=True)
