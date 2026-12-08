"""Bind all adapter/base/wrapper/reader/config bytes to passed I0 before I1."""
import json,csv
from pathlib import Path
from HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_local_lock import ROOT,RUN,sha,save,now
if __name__=='__main__':
 r=RUN/'interface_revision02/staging/remote';p=json.loads((r/'I0/I0_PASS.json').read_text(encoding='utf-8'))
 ex=json.loads((r/'I0/exit_receipt.json').read_text(encoding='utf-8'));assert p['status']=='I0_PASS' and p['all_passed'] and p['checks']==18 and ex['exit_code']==0
 stderr=(r/'I0/stderr.log').read_text(encoding='utf-8');assert 'invalid connection' not in stderr and 'closing unused connection' not in stderr
 bindings={'adapter.R':'adapter_v2.R','adapter_base.R':'adapter.R','preflight.R':'preflight_v3.R','preflight_base.R':'preflight.R','reader.R':'reader.R','supervisor.py':'supervisor.py'}
 hashes={}
 for remote,local in bindings.items():
  path=ROOT/'scripts/atlas'/('HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_'+local);assert sha(path)==sha(r/remote);hashes[remote]=sha(path)
 for n in ['expected.csv','genes.txt']:hashes[n]=sha(r/n)
 assert hashes['adapter.R']==p['adapter_sha256'] and hashes['preflight.R']==p['preflight_sha256']
 save(RUN/'I0_production_implementation_lock.json',dict(time=now(),status='I0_ACCEPTED_FOR_SINGLE_I1',runtime_files=hashes,I0_PASS_sha256=sha(r/'I0/I0_PASS.json'),I0_exit_sha256=sha(r/'I0/exit_receipt.json'),scope='Assay and Assay5; 18 synthetic lifecycle tests; project data never consumed by toy',additional_RDS_limit=1,base_scripts_included=True))
 print('I0 implementation lock complete: 8 runtime inputs, 18 checks, 0 project RDS reads so far.')
