"""Seal completed descriptive sensitivity artifacts; no scientific recomputation."""
import csv
import hashlib
import json
from pathlib import Path
from datetime import datetime, timezone

root=Path(__file__).resolve().parents[2]
prefix='HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01_v1'
out=root/'results/HUMAN_CORONARY_IFN_DEPTH_SENSITIVITY_01_v1'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
receipt=json.loads((out/'verification_receipt.json').read_text(encoding='utf-8'))
assert receipt['status']=='PASS'
admin=[]
for name,anchor in [('PROJECT_CURRENT.md','## 当前完成｜2026-10-14 冠脉两状态单位内程序比较'),('STATUS.md','## 2026-10-14 冠脉现成两状态程序限定比较完成')]:
    before=out/(name+'.before');after=root/name
    a=before.read_text(encoding='utf-8-sig');b=after.read_text(encoding='utf-8-sig')
    assert a[a.index(anchor):]==b[b.index(anchor):]
    admin.append(dict(file=name,before_sha256=sha(before),after_sha256=sha(after),historical_tail_unchanged=True))
(out/'administrative_update_receipt.json').write_text(json.dumps(admin,indent=2),encoding='utf-8')
log=root/'logs'/(prefix+'.log')
with log.open('a',encoding='utf-8') as f:
    f.write(datetime.now(timezone.utc).isoformat()+' REVIEW REPAIR: first review stopped with OSError Errno22 on non-ASCII frozen path decoded using Windows default encoding; explicit UTF-8 repaired reviewer only. Failed reviewer retained; no scientific matching rerun. See review_utf8_repair.md.\n')
    f.write(datetime.now(timezone.utc).isoformat()+' CLOSEOUT: report and tables complete, administrative histories preserved, no downstream analysis.\n')
sealed=Path(str(log)+'.sealed')
assert not sealed.exists()
sealed.write_bytes(log.read_bytes())
paths=list(out.iterdir())+list((root/'results/tables').glob(prefix+'_*.csv'))
paths+=list((root/'scripts/atlas').glob('human_coronary_ifn_depth_sensitivity01*.py'))
paths+=[root/'reports/HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01_completion_v1.md',root/'reports/tasks/HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01_plan_v1.md',log,sealed]
paths=sorted(set(p for p in paths if p.is_file()))
manifest=root/'results/tables'/(prefix+'_output_manifest.csv')
assert not manifest.exists()
with manifest.open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader()
    for p in paths:w.writerow(dict(path=str(p.relative_to(root)),bytes=p.stat().st_size,sha256=sha(p)))
with manifest.open(encoding='utf-8-sig',newline='') as f:
    for r in csv.DictReader(f):
        p=root/r['path'];assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256']
print(json.dumps(dict(status='SEALED',artifacts=len(paths),manifest_sha256=sha(manifest),review_checks=receipt['checks'])))
