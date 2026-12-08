from pathlib import Path
import tarfile,json,re
root=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1');out={}
for p in (root/'sources/package_cache').glob('gypsum_*.tar.gz'):
 with tarfile.open(p)as t:
  for m in t.getmembers():
   if '/R/'in m.name and m.isfile():
    s=t.extractfile(m).read().decode()
    if any(x in s for x in ['req_retry','download.file','curl_download','req_timeout']):out[m.name]=s[:16000]
print(json.dumps(out))
