"""Single bounded probe of the official anonymous FTP service."""
import ftplib,hashlib,json,sys,time
from pathlib import Path
OUT=Path.cwd();r=dict(start=time.time(),host='ftp.ncbi.nlm.nih.gov',protocol='official_anonymous_FTP',expression_read=False)
f=None
try:
 f=ftplib.FTP(timeout=20);f.connect(r['host']);f.login();f.voidcmd('TYPE I')
 path='/geo/samples/GSM8029nnn/GSM8029962/suppl/GSM8029962_RPE007_matrix.mtx.gz';r['remote_path']=path;r['remote_size']=f.size(path)
 p=OUT/'ftp_prefix.transport_only';n=[0]
 class LimitReached(Exception):pass
 with p.open('xb') as o:
  def block(b):
   o.write(b);n[0]+=len(b)
   if n[0]>=262144:raise LimitReached()
  try:f.retrbinary('RETR '+path,block,blocksize=65536)
  except LimitReached:pass
 r.update(ok=True,bytes=n[0],sha256=hashlib.sha256(p.read_bytes()).hexdigest())
except Exception as e:r.update(ok=False,error=str(e))
finally:
 if f:
  try:f.close()
  except:pass
 r.update(end=time.time(),seconds=time.time()-r['start']);(OUT/'receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r),flush=True)
