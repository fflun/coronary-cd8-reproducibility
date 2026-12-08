"""Exactly one authorized fixed-marker SSH call; no remote data or science operations."""
from pathlib import Path
import subprocess,json,hashlib,datetime,time,re
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/diagnostics/2026-09-10_connection_recheck01'
MARKER='HUMAN_CONNECTION_RECHECK_OK'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def record(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def save(p,x):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def clean(raw):
    text=raw.decode('utf-8',errors='replace') if isinstance(raw,bytes) else (raw or '')
    text=re.sub(r'SHA256:[A-Za-z0-9+/=]+','SHA256:[REDACTED]',text)
    text=re.sub(r'(?im)^.*(?:identity file|Offering public key|Server accepts key|Will attempt key|private key).*$','[KEY_METADATA_REDACTED]',text)
    return text
def main():
    assert not OUT.exists(),'EXISTING_RECHECK_NO_REPEAT'
    status=ROOT/'STATUS.md';pre=record(status);OUT.mkdir()
    argv=['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn',"printf 'HUMAN_CONNECTION_RECHECK_OK\\n'"]
    begin=datetime.datetime.now(datetime.timezone.utc).isoformat();tick=time.monotonic();rc=None;exc=None;stdout=b'';stderr=b''
    try:
        p=subprocess.run(argv,stdin=subprocess.DEVNULL,capture_output=True,timeout=30)
        rc=p.returncode;stdout=p.stdout;stderr=p.stderr
    except subprocess.TimeoutExpired as e:exc='TimeoutExpired';stdout=e.stdout or b'';stderr=e.stderr or b''
    except OSError as e:exc=type(e).__name__;stderr=str(e).encode()
    end=datetime.datetime.now(datetime.timezone.utc).isoformat();elapsed=time.monotonic()-tick
    out=clean(stdout);err=clean(stderr)
    (OUT/'stdout.txt').write_text(out,encoding='utf-8');(OUT/'stderr_vv.txt').write_text(err,encoding='utf-8')
    success=rc==0 and out.strip()==MARKER
    receipt=dict(task='HUMAN-CONNECTION-RECHECK-01',scope='SINGLE_FIXED_READONLY_MARKER',attempts=1,utc_start=begin,utc_end=end,elapsed_seconds=elapsed,argv=argv,exit_code=rc,exception=exc,success=success,marker_exact=out.strip()==MARKER,authentication_observed='Authenticated to ' in err,exec_accepted_observed='exec request accepted' in err,MaxStartups_observed='Exceeded MaxStartups' in err,RDS_reads=0,RDS_hashes=0,real_analysis_launches=0,remote_file_writes=0,configuration_changes=0,automatic_retry=False,stop_after_attempt=True)
    save(OUT/'receipt.json',receipt)
    assert sha(status)==pre['sha256'],'STATUS_CHANGED_DURING_RECHECK'
    save(OUT/'STATUS_pre_post.json',dict(pre,post_sha256=sha(status),unchanged=True,administrative_current_not_historical_snapshot=True))
    result='SUCCESS / FIXED MARKER VERIFIED' if success else 'FAILED OR TIMED OUT / STOPPED'
    report=f'''# HUMAN-CONNECTION-RECHECK-01

{result}

仅一次SSH调用，既有入口/端口/身份，串行固定printf标记后退出。
UTC：{begin} 至 {end}；耗时{elapsed:.3f}秒；exit={rc}；exception={exc}。
认证可见={receipt['authentication_observed']}；exec accepted可见={receipt['exec_accepted_observed']}；固定stdout完全符合={receipt['marker_exact']}；Exceeded MaxStartups可见={receipt['MaxStartups_observed']}。

本次仅说明这一连接及固定命令的实际结果，不证明长期稳定，不恢复原Human任务，不产生科学结果。
RDS读取/hash=0；真实分析启动=0；远端文件写入=0；配置修改=0。没有检查表达、启动器、远端进程或RDS路径，没有第二次连接，成功也已停止。STATUS与旧包不改。

receipt.json记录精确argv/UTC/exit/异常；stdout.txt及脱敏stderr_vv.txt保留实际协议与输出。manifest.json登记产物和本次脚本；seal.json绑定manifest，自引用文件单独排除。

建议下一步指令：统筹者接收本次单次连接验证，不自动续行科学计算。
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    files=[p for p in OUT.iterdir() if p.is_file()]+[Path(__file__).resolve()]
    save(OUT/'manifest.json',[record(p) for p in sorted(files)])
    save(OUT/'seal.json',dict(manifest=record(OUT/'manifest.json'),self_reference_exclusions=['manifest.json','seal.json'],status=result))
    print(json.dumps(receipt));print('manifest_sha256='+sha(OUT/'manifest.json'))
if __name__=='__main__':main()
