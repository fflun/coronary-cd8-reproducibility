"""Resume environment part of staged preparation independently of slow data transport."""
import hashlib,json,subprocess,sys,time,urllib.request
from pathlib import Path
ROOT=Path(sys.argv[1]);OUT=Path.cwd();venv=ROOT/'private_env'
src=ROOT/'prepare/HUMAN_GSE253903_prepare.py';text=src.read_text()
# Reuse unchanged preflight implementation, not a second scientific pipeline.
prefix=text[:text.index("meta=json.loads")]
envpart=text[text.index('# Private package installation;'):text.index("(OUT/'receipt.json').write_text")]
exec(compile(prefix,str(src),'exec'))
exec(compile(envpart,str(src)+'::environment_only','exec'))
(OUT/'receipt.json').write_text(json.dumps(dict(status='ENVIRONMENT_PASS',synthetic_only=True,expression_read=False,python=str(venv/'bin/python'),source_sha256=hashlib.sha256(src.read_bytes()).hexdigest()),indent=2))
print('ENVIRONMENT PASS',flush=True)
