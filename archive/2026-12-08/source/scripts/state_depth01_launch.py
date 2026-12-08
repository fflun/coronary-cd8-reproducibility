"""Launch one explicit local stage with persistent stdout/stderr and exit receipt."""
from pathlib import Path
import subprocess,sys,json,datetime,shutil
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_STATE_DEPTH_01_v1'
mode=sys.argv[1];assert mode in ['preflight','prepare','fit']
existing=list((W/'logs').glob(mode+'_attempt*_receipt.json'));n=len(existing)+1
prefix=W/'logs'/f'{mode}_attempt{n:02d}'
cmd=['C:/Program Files/R/R-4.6.1/bin/Rscript.exe',str(R/'scripts/state_depth01_model.R'),mode,str(R)]
receipt=dict(mode=mode,command=cmd,started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),timeout_seconds=180)
with Path(str(prefix)+'_stdout.txt').open('wb') as out,Path(str(prefix)+'_stderr.txt').open('wb') as err:
    try:ret=subprocess.run(cmd,cwd=R,stdout=out,stderr=err,timeout=180);receipt['exit_code']=ret.returncode
    except subprocess.TimeoutExpired:receipt.update(exit_code=None,status='TIMEOUT_STOP_INSPECT_DO_NOT_RESTART')
receipt['ended_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat()
Path(str(prefix)+'_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
for suffix in ['stdout','stderr']:
    print(suffix+':');print(Path(str(prefix)+'_'+suffix+'.txt').read_text(encoding='utf-8',errors='replace')[-6000:])
for p in [Path(__file__),R/'scripts/state_depth01_model.R']:shutil.copyfile(p,W/'code'/p.name)
print(json.dumps(receipt,ensure_ascii=False));sys.exit(receipt.get('exit_code') if receipt.get('exit_code') is not None else 1)
