from remote import call,transport
from pathlib import Path
import json, base64, gzip, hashlib, sys
folder=transport.RUN/'exports'
folder.mkdir(exist_ok=True)
files=sys.argv[1:]; attempt='attempt02' if '--repair' in files else '.'; files=[v for v in files if v!='--repair']
for name in files:
    raw=call('collect_'+name.replace('.','_'),f"""
import gzip,base64
v=(d/{attempt!r}/{name!r}).read_bytes()
print(json.dumps(dict(data=base64.b64encode(gzip.compress(v,compresslevel=3)).decode(),sha256=hashlib.sha256(v).hexdigest())))
""",120)
    b=gzip.decompress(base64.b64decode(raw['data']));assert hashlib.sha256(b).hexdigest()==raw['sha256']
    (folder/name).write_bytes(b)

