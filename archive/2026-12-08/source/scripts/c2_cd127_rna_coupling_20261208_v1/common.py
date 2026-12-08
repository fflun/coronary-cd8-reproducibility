from pathlib import Path
import os, json, hashlib, sys
for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[name]='1'
ROOT=Path(__file__).resolve().parents[2]
TAG='C2_CD127_RNA_COUPLING_20261208_v1'
RUN=ROOT/'results'/TAG/'run01'
TAB=ROOT/'results/tables'/TAG
FIG=ROOT/'results/figures'/TAG
REP=ROOT/'reports/CD127与RNA状态联合分析_20261208_v1'
for p in [RUN,TAB,FIG,REP,RUN/'logs',RUN/'inputs',RUN/'source_snapshot',RUN/'literature']:p.mkdir(parents=True,exist_ok=True)
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def dump(p,x): Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str,allow_nan=False),encoding='utf-8')

