"""One user-requested SSH recheck; no retry and no scientific command."""
from pathlib import Path
import datetime as dt, hashlib, json, re, subprocess, time

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "reports/diagnostics"
stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
OUT = BASE / f"dialog_recheck_{stamp}"
OUT.mkdir(parents=True, exist_ok=False)
known = json.loads((ROOT / "results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight/transport_final.json").read_text(encoding="utf-8-sig"))["argv"]
target = known[-2]
port = known[known.index("-p") + 1]
user, host = target.split("@", 1)
ssh = r"C:\WINDOWS\System32\OpenSSH\ssh.exe"
argv = [ssh, "-vv", "-p", port, "-o", "BatchMode=yes", "-o", "ConnectionAttempts=1", "-o", "ConnectTimeout=12", "-o", "StrictHostKeyChecking=yes", "-o", "UpdateHostKeys=no", target, "hostname"]

def safe(s):
    for old, new in ((target, "[EXISTING_TARGET]"), (host, "[HOST]"), (user, "[REMOTE_USER]"), ("CYZ20", "[LOCAL_USER]")):
        s = s.replace(old, new)
    s = re.sub(r"\b(?:\d{1,3}\.){3}\d{1,3}\b", "[IP]", s)
    s = re.sub(r"(?<!\d)" + re.escape(port) + r"(?!\d)", "[PORT]", s)
    return re.sub(r"SHA256:[A-Za-z0-9+/=]+", "SHA256:[FINGERPRINT]", s)

def write_json(name, obj):
    (OUT / name).write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")

pre = list(subprocess.run(["powershell.exe", "-NoProfile", "-NonInteractive", "-Command", "@(Get-CimInstance Win32_Process -Filter \"Name='ssh.exe' OR Name='scp.exe' OR Name='sftp.exe'\").Count"], capture_output=True, text=True, timeout=8).stdout.split())
start = dt.datetime.now(dt.timezone.utc)
write_json("started.json", {"start_utc": start.isoformat(), "ssh_argv": [safe(x) for x in argv], "preexisting_ssh_related_process_count": int(pre[-1]) if pre else None, "timeout_seconds": 22, "attempts": 1, "remote_command": "hostname"})
tick = time.monotonic()
try:
    p = subprocess.run(argv, capture_output=True, timeout=22)
    stdout, stderr, code, timed_out = p.stdout, p.stderr, p.returncode, False
except subprocess.TimeoutExpired as exc:
    stdout, stderr, code, timed_out = exc.stdout or b"", exc.stderr or b"", None, True
end = dt.datetime.now(dt.timezone.utc)
out_text, err_text = stdout.decode("utf-8", errors="replace"), stderr.decode("utf-8", errors="replace")
(OUT / "stdout.log").write_text(safe(out_text), encoding="utf-8")
(OUT / "stderr.log").write_text(safe(err_text), encoding="utf-8")
post = list(subprocess.run(["powershell.exe", "-NoProfile", "-NonInteractive", "-Command", "@(Get-CimInstance Win32_Process -Filter \"Name='ssh.exe' OR Name='scp.exe' OR Name='sftp.exe'\").Count"], capture_output=True, text=True, timeout=8).stdout.split())
result = {"start_utc": start.isoformat(), "end_utc": end.isoformat(), "start_hong_kong": start.astimezone(dt.timezone(dt.timedelta(hours=8))).isoformat(), "elapsed_seconds": round(time.monotonic() - tick, 3), "ssh_exit": code, "timeout": timed_out, "tcp_established": "Connection established." in err_text, "maxstartups": "Exceeded MaxStartups" in err_text, "authenticated": "Authenticated to " in err_text, "exec_accepted": "exec request accepted" in err_text, "hostname": safe(out_text.strip()), "post_ssh_related_process_count": int(post[-1]) if post else None, "attempts": 1, "retry_performed": False, "remote_files_written": 0, "RDS_reads": 0, "RDS_hashes": 0, "analysis_started": False}
write_json("receipt.json", result)
manifest = []
for path in sorted(OUT.iterdir()):
    if path.is_file():
        data = path.read_bytes()
        manifest.append({"path": path.name, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()})
(OUT / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(result, ensure_ascii=False, indent=2))
