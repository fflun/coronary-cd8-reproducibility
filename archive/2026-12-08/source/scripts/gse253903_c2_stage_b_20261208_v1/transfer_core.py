from bootstrap import *
import time
r=json.loads((RUN/'input_recovery_receipt.json').read_text());dest=RUN/'inputs/frozen_core_original_features.zip';assert not dest.exists()
cmd=['scp','-P','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=15','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn:'+r['archive'],str(dest)]
start=now();p=subprocess.run(cmd,capture_output=True,timeout=240)
(RUN/'logs/core_transfer.stdout').write_bytes(p.stdout);(RUN/'logs/core_transfer.stderr').write_bytes(p.stderr)
dump(RUN/'core_transfer_execution.json',dict(start=start,end=now(),command='scp existing frozen core extraction to task-local inputs',exit=p.returncode,timeout=False,protocol='SFTP over SSH',automatic_retry=False))
assert p.returncode==0 and dest.stat().st_size==r['bytes'] and sha(dest)==r['sha256']
print('LOCAL FROZEN CORE TRANSFER SHA PASS',flush=True)
