"""Retrieve only the needed initial shared-string entries from public XLSX ZIP."""
import urllib.request,zlib,hashlib
from audit_sources import SRC,dump
from read_clinical_xlsx_ranges import URL
a=20985824;b=a+32767
p=SRC/'HF_sharedStrings_prefix.deflate'
if p.exists():raw=p.read_bytes()
else:
 with urllib.request.urlopen(urllib.request.Request(URL,headers={'Range':f'bytes={a}-{b}'}),timeout=25) as r:
  assert r.status==206
  raw=r.read(32768)
 assert len(raw)==32768
 p.write_bytes(raw)
out=zlib.decompressobj(-15).decompress(raw)
(SRC/'HF_sharedStrings_prefix.xmlpart').write_bytes(out)
dump(SRC/'HF_sharedStrings_prefix_receipt.json',{'url':URL,'range':[a,b],'compressed_bytes':len(raw),'partial_xml_bytes':len(out),'sha256':hashlib.sha256(raw).hexdigest(),'complete_file':False})
print('Shared-string prefix ready; clinical extraction asserts all needed data cells resolve.')
