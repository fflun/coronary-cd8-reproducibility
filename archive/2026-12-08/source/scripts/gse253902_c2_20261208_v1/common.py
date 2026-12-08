from pathlib import Path
import os,json,hashlib,sys
ROOT=Path(__file__).resolve().parents[2]
TAG='GSE253902_C2_CD127_20261208_v1'
RUN=ROOT/'results'/TAG/'run01'
TAB=ROOT/'results/tables'/TAG
FIG=ROOT/'results/figures'/TAG
REP=ROOT/'reports/颈动脉六人C2对齐与CD127_20261208_v1'
SCRIPT=Path(__file__).parent
CONDITIONAL='--conditional' in sys.argv
if CONDITIONAL:
 RUN=RUN/'conditional_CD8';TAB=TAB/'conditional_CD8';FIG=FIG/'conditional_CD8'
for p in [RUN,TAB,FIG,REP,RUN/'inputs',RUN/'logs',RUN/'source_snapshot']:p.mkdir(parents=True,exist_ok=True)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
