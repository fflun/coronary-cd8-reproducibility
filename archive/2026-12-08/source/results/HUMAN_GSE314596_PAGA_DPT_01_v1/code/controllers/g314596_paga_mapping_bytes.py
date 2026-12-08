import base64,json
from g314596_paga_control import W,REMOTE,t,put
b=(W/'inputs/config.json').read_bytes()
payload='root='+repr(REMOTE)+'\ndata='+repr(base64.b64encode(b).decode())+'\n'+r'''
from pathlib import Path
import json,base64,hashlib
r=Path(root);p=r/'inputs/config.json';b=base64.b64decode(data)
assert json.loads(p.read_text())==json.loads(b),'Only line-ending repair allowed'
assert not (r/'analysis').exists();assert not any((r/'export').iterdir()),'Research export already running'
prev=p.read_bytes();(r/'config_newline_before.json').write_bytes(prev);p.write_bytes(b)
print(json.dumps(dict(status='BYTE_TRANSPORT_LINE_ENDINGS_REPAIRED',semantic_config_unchanged=True,sha256=hashlib.sha256(b).hexdigest())))
'''
z=json.loads(t.request('ssh09_config_bytes_repair',payload));put(W/'receipts/config_bytes_repair.json',z);print(z)
