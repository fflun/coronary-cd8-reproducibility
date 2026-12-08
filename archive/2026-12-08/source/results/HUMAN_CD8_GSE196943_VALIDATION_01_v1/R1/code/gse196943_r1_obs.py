from pathlib import Path
import sys,io,json,time,hashlib,collections,traceback,os
from datetime import datetime,timezone
sys.path.insert(0,str(Path(__file__).resolve().parent))
from gse196943_r1_sources import D,log,now
sys.path.insert(0,str(D/'python_lib'))
import h5py,numpy as np,pandas as pd,requests
BLOCK=1048576
class RangeFile(io.RawIOBase):
 def __init__(self,url,size):
  self.url=url;self.size=size;self.pos=0;self.begin=time.monotonic();self.cache=D/'sources/h5ad_ranges';self.cache.mkdir(exist_ok=True);self.etag=None;self.transferred=0;self.requests=0
 def readable(self):return True
 def seekable(self):return True
 def tell(self):return self.pos
 def seek(self,offset,whence=0):
  self.pos=offset if whence==0 else self.pos+offset if whence==1 else self.size+offset
  return self.pos
 def block(self,i):
  p=self.cache/f'{i:06d}.bin'
  if p.exists():return p.read_bytes()
  assert not (D/'receipts/NETWORK_STOP.json').exists(),'Network stop in force'
  assert time.monotonic()-self.begin<600,'600 second metadata range phase limit'
  assert self.transferred+BLOCK<=512*1024**2,'512 MiB transfer limit'
  start=i*BLOCK;end=min(start+BLOCK,self.size)-1
  for attempt in [1,2]:
   begin=now();status=None
   try:
    with requests.get(self.url,headers={'Range':f'bytes={start}-{end}'},stream=True,timeout=(15,45)) as r:
     status=r.status_code
     if status!=206:raise RuntimeError('Expected HTTP206, received '+str(status))
     assert r.headers.get('Content-Range')==f'bytes {start}-{end}/{self.size}','Content-Range mismatch'
     etag=r.headers.get('ETag')
     if self.etag is None:self.etag=etag
     assert etag==self.etag,'Remote ETag changed'
     b=r.content;assert len(b)==end-start+1,'Range length mismatch'
    p.write_bytes(b);self.transferred+=len(b);self.requests+=1
    log(dict(event='H5AD_RANGE',url=self.url,start=start,end=end,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),ETag=etag,status=status,attempt=attempt,begin=begin,finish=now()));return b
   except Exception as e:
    rec=dict(event='H5AD_RANGE_FAILURE',url=self.url,start=start,end=end,status=status,attempt=attempt,error=type(e).__name__+': '+str(e),begin=begin,finish=now());log(rec)
    if attempt==1 and (isinstance(e,(requests.Timeout,requests.ConnectionError)) or status in [408,429,500,502,503,504]):log(dict(event='RETRY_WAIT',seconds=60));time.sleep(60);continue
    (D/'receipts/NETWORK_STOP.json').write_text(json.dumps(rec,indent=2));raise
 def read(self,size=-1):
  size=self.size-self.pos if size<0 else min(size,self.size-self.pos)
  if size<=0:return b''
  end=self.pos+size;out=[]
  while self.pos<end:
   i=self.pos//BLOCK;b=self.block(i);off=self.pos%BLOCK;n=min(end-self.pos,len(b)-off);out.append(b[off:off+n]);self.pos+=n
  return b''.join(out)
 def readinto(self,b):
  data=self.read(len(b));b[:len(data)]=data;return len(data)
def val(x):
 if isinstance(x,h5py.Dataset):return x.asstr()[:] if h5py.check_string_dtype(x.dtype) else x[:]
 if x.attrs.get('encoding-type')=='categorical':
  cats=val(x['categories']);codes=x['codes'][:];return pd.Categorical.from_codes(codes,categories=cats)
 if 'values' in x and 'mask' in x:
  v=val(x['values']).astype(object);v[x['mask'][:]]=None;return v
 raise RuntimeError('Unsupported obs encoding '+str(dict(x.attrs)))
def main():
 collection=json.loads((D/'sources/collection.json').read_text());ds=collection['datasets'][0];asset=ds['assets'][0]
 f=RangeFile(asset['url'],asset['filesize']);schema={};frames={}
 with h5py.File(f,'r') as h:
  (D/'receipts/HDF5_ROOT.json').write_text(json.dumps(dict(keys=list(h.keys()),attrs={k:str(v) for k,v in h.attrs.items()},obs_keys=list(h['obs'].keys()),obs_attrs={k:str(v) for k,v in h['obs'].attrs.items()}),indent=2))
  obs=h['obs'];donor=val(obs['donor_id']);mask=np.array(['Chowdhury' in str(x) for x in donor]);assert mask.any()
  for n,x in obs.items():
   v=val(x);schema[n]=dict(kind=type(x).__name__,attrs={k:str(a) for k,a in x.attrs.items()},categories=[str(z) for z in v.categories] if isinstance(v,pd.Categorical) else None)
   frames[n]=np.asarray(v)[mask]
  df=pd.DataFrame(frames);df.to_csv(D/'sources/Chowdhury_obs_original.csv',index=False)
  pd.Series(donor).value_counts().to_csv(D/'tables/atlas_donor_counts.csv')
 (D/'sources/OBS_SCHEMA.json').write_text(json.dumps(schema,ensure_ascii=False,indent=2),encoding='utf-8')
 result=dict(status='OFFICIAL_OBS_EXTRACTED',dataset_id=ds['dataset_id'],dataset_version_id=ds['dataset_version_id'],collection_version_id=collection['collection_version_id'],revised_at=ds['revised_at'],asset=asset,rows=len(df),columns=list(df),donors=df['donor_id'].value_counts().to_dict(),bytes_transferred=f.transferred,range_requests=f.requests,ETag=f.etag,expression_datasets_read=False,full_asset_sha256='NOT_COMPUTED_PARTIAL_METADATA_ACCESS_ONLY')
 (D/'receipts/OBS_COMPLETE.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(result,ensure_ascii=False,indent=2))
if __name__=='__main__':
 try:main()
 except Exception:
  (D/'receipts/OBS_FAILURE.txt').write_text(traceback.format_exc());raise
