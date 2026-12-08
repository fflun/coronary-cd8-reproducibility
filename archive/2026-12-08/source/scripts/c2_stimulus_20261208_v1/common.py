from pathlib import Path
import os,json,hashlib
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
ROOT=Path(__file__).resolve().parents[2]
TAG='C2_STIMULUS_REFERENCE_20261208_v1'
RUN=ROOT/'results'/TAG/'run01'
TAB=ROOT/'results/tables'/TAG
FIG=ROOT/'results/figures'/TAG
REP=ROOT/'reports/C2刺激反应参考比较_20261208_v1'
for p in [RUN,RUN/'inputs',RUN/'sources',RUN/'logs',RUN/'source_snapshot',TAB,FIG,REP]:p.mkdir(parents=True,exist_ok=True)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str,allow_nan=False),encoding='utf8')
