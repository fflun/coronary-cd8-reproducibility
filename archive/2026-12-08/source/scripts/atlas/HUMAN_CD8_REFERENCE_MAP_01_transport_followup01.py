"""One newly authorized read-only observation; original three-attempt cycle stays closed."""
from pathlib import Path
import datetime,hashlib
root=Path(__file__).resolve().parents[2]
authorization=root/'reports/tasks/HUMAN-CD8-REFERENCE-MAP-01_transport_followup01_authorization.md'
assert datetime.datetime.now(datetime.timezone.utc)>=datetime.datetime(2026,9,11,7,37,51,tzinfo=datetime.timezone.utc)
source=root/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_reconnect.py'
code=source.read_text(encoding='utf-8')
assert code.count("run01/logs/ssh03'")==1
assert code.count("'attempt':3")==1
code=code.replace("run01/logs/ssh03'","run01/logs/transport_followup01'")
code=code.replace("'attempt':3", "'attempt':1,'cycle':'transport_followup01','automatic_retries':0,'authorization_sha256':"+repr(hashlib.sha256(authorization.read_bytes()).hexdigest()))
code=code.replace("['logs','environment','preflight','mapping']", "['logs','environment','preflight','mapping','input']")
# Capture top-level implementation lock alongside the original read-only collection.
needle="print(json.dumps({'event':'INVENTORY'"
addition="""for p in [run/'implementation_and_input_lock.json']:
 if p.is_file():
  b=p.read_bytes();print(json.dumps({'event':'FILE','path':p.name,'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
"""
assert code.count(needle)==1
code=code.replace(needle,addition+needle)
exec(compile(code,str(source),'exec'))
