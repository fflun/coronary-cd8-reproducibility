from remote import call
import sys
print(call('retry_status'+sys.argv[1],"""
a=d/'attempt02'
print(json.dumps(dict(receipts={f.name:json.loads(f.read_text()) for f in a.glob('*_exit.json')}, done=(a/'done.json').exists(),tail=(next((f for f in [a/'compute.log',a/'large_preflight.log',a/'worker.log'] if f.exists())).read_text()[-850:]))))
"""))
