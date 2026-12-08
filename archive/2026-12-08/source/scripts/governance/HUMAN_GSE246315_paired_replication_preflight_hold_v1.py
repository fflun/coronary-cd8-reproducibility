"""Close the failed synthetic preflight honestly, without scientific execution."""
import sys,json,base64,hashlib
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE246315_paired_replication_control_v1 as c
payload='root='+repr(c.REMOTE)+'\n'+r'''
from pathlib import Path
import json,base64,hashlib,os
r=Path(root);active=[]
for p in Path('/proc').glob('[0-9]*'):
 try:
  if p.stat().st_uid!=os.getuid():continue
  cmd=(p/'cmdline').read_bytes().decode(errors='replace').replace('\x00',' ')
  if str(r) in cmd and ('Rscript' in cmd or '--file=' in cmd or 'supervisor.py' in cmd):active.append(dict(pid=p.name,command=cmd))
 except (FileNotFoundError,PermissionError,ProcessLookupError):pass
files=[]
for p in r.rglob('*'):
 if p.is_file():
  b=p.read_bytes();files.append(dict(path=str(p.relative_to(r)),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode()))
print(json.dumps(dict(active=active,analysis_directory_exists=(r/'analysis').exists(),input_directory_exists=(r/'input').exists(),M0_PASS_exists=(r/'M0/receipt.json').exists(),files=files)))
'''
r=json.loads(c.t.request('ssh01d_stop_receipt',payload));rows=r.pop('files')
assert not r['active'] and not r['analysis_directory_exists'] and not r['input_directory_exists'] and not r['M0_PASS_exists']
dest=c.RUN/'remote_preflight_evidence';dest.mkdir(exist_ok=False)
for x in rows:
 p=(dest/x['path']).resolve();assert p.is_relative_to(dest.resolve());p.parent.mkdir(parents=True,exist_ok=True)
 b=base64.b64decode(x['data']);assert len(b)==x['bytes'] and hashlib.sha256(b).hexdigest()==x['sha256'];p.write_bytes(b)
inputs=c.check_inputs();c.put(c.RUN/'input_post.json',inputs)
assert c.sha(ROOT/'STATUS.md')==c.sha(c.RUN/'STATUS.md.before')
c.put(c.RUN/'preflight_hold_receipt.json',dict(at=datetime.now(timezone.utc).isoformat(),status='HOLD / FROZEN_QL_TEST_SUBSETTING_CONFLICT',remote=r,input_protection_count=len(inputs),frozen_inputs_unchanged=True,real_expression_read=False,real_DE_started=False,depth_aggregation_started=False,counts_uploaded=False,scientific_rules_changed=False,technical_repair_completed='Name attributes removed from equality check only',requires_decision='Preserve full-fit official QL testing context then restrict outputs and BH to frozen853, instead of subsetting DGEGLM before QL test. Frozen taskbook wording needs explicit amendment.'))
c.t.log('PREFLIGHT_HOLD',reason='Synthetic QL subset changes df.residual.total cap; frozen method wording conflict',real_DE_started=False,remote_active=0,inputs_unchanged=len(inputs))
print(json.dumps(r,indent=2));print('INPUT PROTECTION',len(inputs),'PASS; REAL MODELS NOT STARTED')
