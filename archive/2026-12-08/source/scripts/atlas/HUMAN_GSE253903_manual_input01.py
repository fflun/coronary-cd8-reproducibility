"""Verify manual transfer, reuse complete small inputs and stage exact missing matrices."""
import csv,gzip,hashlib,io,json,sys,tarfile,time
from pathlib import Path
root=Path(sys.argv[1]);out=Path.cwd();dest=root/'input/GSE253903'
archive=root/'input/GSE253903_RAW.tar.manual_attempt1.uploading'
expected_sha='688d00054b572a9cb65c4ba80227c99bea01e7dd5238e695804d44f613bc31ec'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert archive.stat().st_size==415416320 and sha(archive)==expected_sha
design=list(csv.DictReader((root/'prepare/sample_design.csv').open()))
expected={f for row in design for f in row['files'].split(';')}
previous={r['file']:r for r in json.loads((root/'small_inputs/small_input_manifest.json').read_text())}
rows=[]
with tarfile.open(archive,'r:') as tf:
 members=tf.getmembers();assert len(members)==36 and {m.name for m in members}==expected
 for m in members:
  assert m.isfile() and '/' not in m.name and '\\' not in m.name
  b=tf.extractfile(m).read();assert len(b)==m.size;h=hashlib.sha256(b).hexdigest()
  with gzip.GzipFile(fileobj=io.BytesIO(b)) as f:
   while f.read(1024*1024):pass
  p=dest/m.name
  if p.exists():assert p.stat().st_size==m.size and sha(p)==h;action='REUSED_IDENTICAL_COMPLETE_FILE'
  else:
   with p.open('xb') as f:f.write(b)
   action='STAGED_FROM_VERIFIED_MANUAL_ARCHIVE'
  if m.name in previous:assert previous[m.name]['sha256']==h
  rows.append(dict(file=m.name,bytes=m.size,sha256=h,gzip_integrity=True,action=action))
with (out/'input_manifest.json').open('x') as f:json.dump(rows,f,indent=2)
r=dict(status='TRIPLES_INTEGRITY_PASS',time=time.time(),source='USER_PROVIDED_OFFICIAL_ARCHIVE',archive=str(archive),archive_sha256=expected_sha,archive_bytes=415416320,n_complete=36,n_required=36,prior_small_matches=24,reused=sum(x['action'].startswith('REUSED') for x in rows),count_values_read=False,prior_failed_receipts_overwritten=False)
with (out/'receipt.json').open('x') as f:json.dump(r,f,indent=2)
print(json.dumps(r),flush=True)
