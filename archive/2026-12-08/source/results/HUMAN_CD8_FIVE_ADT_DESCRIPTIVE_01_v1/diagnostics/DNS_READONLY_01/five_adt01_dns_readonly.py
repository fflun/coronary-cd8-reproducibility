"""One OS resolver call per domain; no SSH, traffic to server, or settings changes."""
from pathlib import Path
import socket,json,datetime,hashlib
R=Path(__file__).resolve().parents[1]
W=R/'results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1'
D=W/'diagnostics/DNS_READONLY_01'
D.mkdir(parents=True,exist_ok=False)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
rows=[]
for host in ['biotrainee.cn','www.microsoft.com']:
    item=dict(host=host,start=now(),method='socket.getaddrinfo(host, None, AF_UNSPEC, SOCK_STREAM); current Windows resolver',calls=1)
    try:
        addresses=socket.getaddrinfo(host,None,socket.AF_UNSPEC,socket.SOCK_STREAM)
        item.update(status='RESOLVED',addresses=sorted(set(t[4][0] for t in addresses)))
    except OSError as e:
        item.update(status='FAILED',error_type=type(e).__name__,error_code=e.errno,error=str(e))
    item['end']=now();rows.append(item)
    (D/'RESOLVER_RESULTS.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(item,ensure_ascii=False),flush=True)
cmd=json.loads((W/'recovery01_prepare/attempt1.json').read_text())['command']
assert cmd[cmd.index('-p')+1]=='8061'
assert 't130627@biotrainee.cn' in cmd and not any('biotrainee.cn:' in a for a in cmd)
info=dict(host_argument='t130627@biotrainee.cn',hostname='biotrainee.cn',port_option=['-p','8061'],colon_in_hostname=False,parameter_check='PASS',ssh_calls=0,scp_calls=0,settings_changed=False)
(D/'PARAMETER_CHECK.json').write_text(json.dumps(info,indent=2),encoding='utf-8')
manifest=json.loads((W/'PARTIAL_DELIVERY_MANIFEST.json').read_text())
assert all(hashlib.sha256((W/v['path']).read_bytes()).hexdigest()==v['sha256'] for v in manifest['files'])
(D/'EXISTING_DELIVERY_HASH_CHECK.json').write_text(json.dumps(dict(status='PASS',unchanged_files=len(manifest['files'])),indent=2),encoding='utf-8')
print('EXISTING_DELIVERY_UNCHANGED',len(manifest['files']),flush=True)
