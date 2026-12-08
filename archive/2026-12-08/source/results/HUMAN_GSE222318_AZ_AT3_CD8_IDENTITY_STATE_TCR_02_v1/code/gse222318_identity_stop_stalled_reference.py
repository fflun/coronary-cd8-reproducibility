from pathlib import Path
import os,signal,json,time,hashlib,datetime,shutil
root=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1');pid=2357013
cmd=(Path('/proc')/str(pid)/'cmdline').read_bytes();assert b'gse222318_identity_reference_cache.R'in cmd
src=root/'public_reference_cache/bucket/celldex/monaco_immune/2024-02-26/assays/0/file23f715104966ca'
assert src.is_file() and src.stat().st_size<24050007
partial=root/'sources/MONACO_attempt1.partial';assert not partial.exists();shutil.copy2(src,partial)
os.kill(pid,signal.SIGTERM)
for i in range(20):
 st=Path('/proc')/str(pid)/'stat'
 if not st.exists() or st.read_text().split()[2]=='Z':break
 time.sleep(.25)
else:raise RuntimeError('Original downloader outcome uncertain; do not retry')
# Preserve a final snapshot if the source survived termination.
if src.exists() and src.stat().st_size>partial.stat().st_size:shutil.copy2(src,partial)
r={'status':'REFERENCE_CACHE_FAILED','reason':'operator-enforced low-throughput timeout after about 32KB in >2 minutes; not SSH/auth failure','pid':pid,'old_process_stopped':True,'partial_bytes':partial.stat().st_size,'partial_sha256':hashlib.sha256(partial.read_bytes()).hexdigest(),'time_UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'retry_budget_remaining':1}
assert not (root/'receipts/REFERENCE_CACHE.json').exists()
(root/'receipts/REFERENCE_CACHE.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
