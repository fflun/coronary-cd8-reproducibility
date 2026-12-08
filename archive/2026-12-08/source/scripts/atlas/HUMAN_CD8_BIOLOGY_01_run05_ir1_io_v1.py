"""Single-attempt audited transport and immutable staging/receipt helpers."""
from pathlib import Path
import subprocess,json,datetime,time,re,hashlib
def sha(p):
    p=Path(p);assert p.suffix.lower()!='.rds','No connector RDS access'
    return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):
    with Path(p).open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def sanitize(x):
    if isinstance(x,bytes):x=x.decode('utf-8',errors='replace')
    x=x or ''
    x=re.sub(r'SHA256:[A-Za-z0-9+/=]+','SHA256:[REDACTED]',x)
    x=re.sub(r'(?im)^.*(?:identity file|Offering public key|Server accepts key|Will attempt key|private key).*$','[KEY_METADATA_REDACTED]',x)
    return x
def call(code,folder,phase,runner=subprocess.run,timeout=90):
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=False)
    argv=['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','-o','ServerAliveInterval=10','t130627@biotrainee.cn','python3 -']
    begin=datetime.datetime.now(datetime.timezone.utc).isoformat();tick=time.monotonic();out=b'';err=b'';rc=None;exc=None;parsed=None;parse='NOT_ATTEMPTED'
    try:
        p=runner(argv,input=code.encode(),capture_output=True,timeout=timeout);out=p.stdout;err=p.stderr;rc=p.returncode
    except subprocess.TimeoutExpired as e:out=e.stdout or b'';err=e.stderr or b'';exc='TimeoutExpired'
    except OSError as e:exc=type(e).__name__;err=str(e).encode()
    if rc==0:
        try:parsed=json.loads(out);parse='VALID_JSON'
        except (ValueError,UnicodeError):parse='INVALID_JSON'
    (folder/'stdout.txt').write_text(sanitize(out),encoding='utf-8');(folder/'stderr_vv.txt').write_text(sanitize(err),encoding='utf-8')
    receipt=dict(phase=phase,utc_start=begin,utc_end=datetime.datetime.now(datetime.timezone.utc).isoformat(),elapsed_seconds=time.monotonic()-tick,argv=argv,exit_code=rc,exception=exc,json_parse=parse,remote_state='ACKNOWLEDGED' if rc==0 and parse=='VALID_JSON' else 'REMOTE_STATE_UNKNOWN',attempts=1)
    save(folder/'transport_receipt.json',receipt)
    if rc!=0 or parse!='VALID_JSON':raise RuntimeError('RETURN / TRANSPORT CONNECTION CONFLICT; no automatic retry; '+str(folder))
    return parsed
def stage_file(path,data,expected):
    p=Path(path);assert hashlib.sha256(data).hexdigest()==expected
    if p.exists():
        assert p.is_file() and sha(p)==expected,'STAGED_HASH_CONFLICT'
        return 'REUSED_IDENTICAL'
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('xb') as f:f.write(data)
    assert sha(p)==expected
    return 'CREATED_MISSING'
def process_identity(receipt,ended):
    fields=['identity_token','pid','start_ticks','command_sha256']
    assert all(k in receipt and receipt[k] is not None and receipt[k]==ended.get(k) for k in fields),'PROCESS_IDENTITY_CONFLICT'
    assert ended.get('exit_code')==0,'PROCESS_EXIT_NONZERO'
    return dict(status='EXIT_CONFIRMED',exit_code=0,identity_token=receipt['identity_token'])
