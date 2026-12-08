"""One bounded public HTTP range probe; no alternate research input or expression read."""
import json,sys,time,urllib.request
from pathlib import Path
ROOT=Path(sys.argv[1]);OUT=Path.cwd()
base='https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8029nnn/GSM8029962/suppl/GSM8029962_RPE007_matrix.mtx.gz'
r=dict(start=time.time(),url=base,method='GET_RANGE',range='bytes=0-262143')
try:
 req=urllib.request.Request(base,headers={'Range':'bytes=0-262143'})
 with urllib.request.urlopen(req,timeout=20) as resp:
  r['status']=resp.status;r['headers']=dict(resp.headers);b=resp.read(262144)
 (OUT/'matrix_first256KiB.transport_only').write_bytes(b);r.update(bytes=len(b),ok=True)
except Exception as e:r.update(ok=False,error=str(e))
r['end']=time.time();r['seconds']=r['end']-r['start'];(OUT/'receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r),flush=True)
