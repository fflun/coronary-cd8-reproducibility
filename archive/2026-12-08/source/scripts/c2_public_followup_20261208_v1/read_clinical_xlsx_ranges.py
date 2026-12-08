"""Read only selected XML members from the public publisher XLSX, with HTTP ranges."""
from pathlib import Path
import io,zipfile,urllib.request,time,json,hashlib
from audit_sources import SRC,dump
URL='https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08008-5/MediaObjects/41586_2024_8008_MOESM4_ESM.xlsx'
SIZE=25383040
class Remote(io.RawIOBase):
 def __init__(self):self.pos=0;self.logs=[];self.n=0;self.start=time.time()
 def seekable(self):return True
 def readable(self):return True
 def tell(self):return self.pos
 def seek(self,off,whence=0):
  self.pos=off if whence==0 else self.pos+off if whence==1 else SIZE+off
  return self.pos
 def read(self,n=-1):
  if n<0:n=SIZE-self.pos
  if n==0:return b''
  if n>8*1024*1024 or self.n+n>12*1024*1024 or time.time()-self.start>180:raise RuntimeError('Metadata read budget reached')
  a=self.pos;b=min(SIZE-1,a+n-1)
  key=SRC/f'HF_range_{a}_{b}.bin'
  if key.exists():d=key.read_bytes()
  else:
   req=urllib.request.Request(URL,headers={'Range':f'bytes={a}-{b}','User-Agent':'C2-clinical-metadata-audit/1.0'})
   with urllib.request.urlopen(req,timeout=25) as r:
    if r.status!=206:raise RuntimeError(f'Range unsupported: {r.status}')
    d=r.read(n+1)
   if len(d)!=b-a+1:raise RuntimeError('Unexpected range length')
   key.write_bytes(d)
  self.pos+=len(d);self.n+=len(d)
  self.logs.append({'start':a,'end':b,'bytes':len(d),'sha256':hashlib.sha256(d).hexdigest()})
  return d
if __name__=='__main__':
 import sys
 remote=Remote()
 try:
  with zipfile.ZipFile(remote) as z:
   dump(SRC/'HF_xlsx_member_inventory.json',[{'path':i.filename,'bytes':i.file_size,'compressed':i.compress_size} for i in z.infolist()])
   names=sys.argv[1:] or ['xl/workbook.xml','xl/_rels/workbook.xml.rels']
   for name in names:
    data=z.read(name);p=SRC/('HF_xlsx_'+name.replace('/','_'))
    p.write_bytes(data);print(name,len(data),flush=True)
 finally:
  dump(SRC/('HF_range_receipt_'+str(int(time.time()))+'.json'),{'url':URL,'size':SIZE,'reads':remote.logs,'wall_seconds':time.time()-remote.start})
