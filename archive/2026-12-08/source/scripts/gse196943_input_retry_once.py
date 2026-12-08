"""The one allowed retry of the first DNS failure; no retry loop."""
from pathlib import Path
import sys,subprocess,json,time,datetime,ast,hashlib
B=Path(__file__).resolve().parents[1];R=B/'results/HUMAN_CD8_GSE196943_INPUT_AUDIT_01_v1';d=R/'ssh01_existing_counts_probe'
assert not (d/'attempt2.json').exists()
first=json.loads((d/'attempt1.json').read_text(encoding='utf-8'));assert first['exit']==255
assert b'Could not resolve hostname' in (d/'attempt1.stderr').read_bytes()
elapsed=(datetime.datetime.now(datetime.timezone.utc)-datetime.datetime.fromisoformat(first['end'])).total_seconds()
if elapsed<60:time.sleep(60-elapsed)
s=(B/'scripts/gse196943_input_probe.py').read_text(encoding='utf-8');tree=ast.parse(s)
payload=next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='payload' for t in n.targets))
sys.path.insert(0,str(B/'scripts/atlas'));import HUMAN_GSE253903_feasibility_transport as t
begin=datetime.datetime.now(datetime.timezone.utc).isoformat();timedout=False
try:p=subprocess.run(t.SSH,input=payload.encode(),capture_output=True,timeout=55);out,err,rc=p.stdout,p.stderr,p.returncode
except subprocess.TimeoutExpired as e:out,err,rc=e.stdout or b'',e.stderr or b'',None;timedout=True
(d/'attempt2.stdout').write_bytes(out);(d/'attempt2.stderr').write_bytes(err)
rec={'start':begin,'end':datetime.datetime.now(datetime.timezone.utc).isoformat(),'exit':rc,'timeout':timedout,'argv':t.SSH,'payload_sha256':hashlib.sha256(payload.encode()).hexdigest(),'attempt_number_total':2,'retry_budget_remaining':0,'reason':'First attempt known not executed; DNS failure; original helper omitted DNS from temporary classification. One retry only after >=60 sec.'}
(d/'attempt2.json').write_text(json.dumps(rec,ensure_ascii=False,indent=2),encoding='utf-8')
if rc==0:
 (R/'receipts/REMOTE_ASSET_PROBE.json').write_bytes(out)
 (R/'receipts/CONNECTION_RECOVERED.json').write_text(json.dumps(rec,indent=2),encoding='utf-8')
 print(out.decode())
else:print('STOP_SECOND_FAILURE',err.decode(errors='replace')[-2000:])
