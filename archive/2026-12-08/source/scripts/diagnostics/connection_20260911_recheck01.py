"""One explicitly requested SSH probe; immutable output guard; no analysis."""
from pathlib import Path
import datetime, hashlib, json, re, subprocess, time

root = Path(__file__).resolve().parents[2]
out = root / 'reports/diagnostics/2026-09-11_connection_recheck01'
out.mkdir(parents=True, exist_ok=False)
record = json.loads((root / 'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight/transport_final.json').read_text(encoding='utf-8-sig'))
known = record['argv']
target = known[-2]
port = known[known.index('-p') + 1]
username, hostname = target.split('@', 1)
argv = [r'C:\WINDOWS\System32\OpenSSH\ssh.exe', '-vv', '-p', port,
        '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=12',
        '-o', 'ConnectionAttempts=1', '-o', 'StrictHostKeyChecking=yes',
        '-o', 'UpdateHostKeys=no', target, 'hostname']

def safe(value):
    for old, new in [(target, '[EXISTING_TARGET]'), (hostname, '[HOST]'),
                     (username, '[REMOTE_USER]'), (port, '[PORT]')]:
        value = value.replace(old, new)
    value = re.sub(r'\b(?:\d{1,3}\.){3}\d{1,3}\b', '[IP]', value)
    value = re.sub(r'SHA256:[A-Za-z0-9+/=]+', 'SHA256:[FINGERPRINT]', value)
    value = value.replace('CYZ20', '[LOCAL_USER]')
    return value

start = datetime.datetime.now(datetime.timezone.utc)
(out / 'attempt_started.json').write_text(json.dumps({
    'utc': start.isoformat(), 'requested_attempts': 1,
    'purpose': 'User-requested original SSH endpoint recheck; hostname only',
    'ssh_argv_sanitized': [safe(a) for a in argv]
}, indent=2), encoding='utf-8')
tick = time.monotonic()
try:
    p = subprocess.run(argv, capture_output=True, timeout=22)
    stdout, stderr, exitcode, timeout = p.stdout, p.stderr, p.returncode, False
except subprocess.TimeoutExpired as e:
    stdout, stderr, exitcode, timeout = e.stdout or b'', e.stderr or b'', None, True
elapsed = time.monotonic() - tick
text = stderr.decode('utf-8', errors='replace')
result = {
    'start_utc': start.isoformat(),
    'start_hong_kong': start.astimezone(datetime.timezone(datetime.timedelta(hours=8))).isoformat(),
    'elapsed_seconds': round(elapsed, 3), 'ssh_exit': exitcode, 'timeout': timeout,
    'tcp_established': 'Connection established.' in text,
    'maxstartups_received': 'Exceeded MaxStartups' in text,
    'authenticated': 'Authenticated to ' in text,
    'exec_accepted': 'exec request accepted' in text,
    'expected_hostname_returned': stdout.strip() == b'staru06-server',
    'stdout': safe(stdout.decode('utf-8', errors='replace')),
    'live_ssh_attempts': 1, 'RDS_reads': 0, 'RDS_hashes': 0,
    'remote_files_written': 0, 'analysis_started': False
}
(out / 'ssh_protocol.log').write_text(safe(text), encoding='utf-8')
(out / 'receipt.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
manifest = [{'path': p.name, 'bytes': p.stat().st_size,
             'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}
            for p in sorted(out.iterdir()) if p.is_file()]
(out / 'manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
print(json.dumps(result, indent=2))
