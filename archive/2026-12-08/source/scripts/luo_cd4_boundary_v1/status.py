from remote import call, transport
import sys
print(call('status'+sys.argv[1],"""files=['preflight.json','identity.json','done.json']
print(json.dumps({**{f:json.loads((d/f).read_text()) for f in files if (d/f).exists()},'tail':(d/'compute.log').read_text()[-1300:]}))"""))
