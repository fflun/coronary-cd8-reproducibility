from pathlib import Path
import json,hashlib,datetime,os
os.environ['PYTHONUTF8']='1'
ROOT=Path(__file__).resolve().parents[2]
TAG='GSE253903_C2_STAGE_B_20261208_v1'
RUN=ROOT/'results'/TAG/'run01'; TAB=ROOT/'results/tables'/TAG; FIG=ROOT/'results/figures'/TAG
REP=ROOT/'reports/GSE253903_C2阶段B身份与覆盖_20261208_v1'; SCRIPT=Path(__file__).parent
for p in [RUN,TAB,FIG,REP,RUN/'inputs',RUN/'logs',RUN/'source_snapshot',RUN/'isolated_keys']:p.mkdir(parents=True,exist_ok=True)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
def now():return datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat()
