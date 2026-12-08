#!/usr/bin/env python3
"""SSH 连通性检测。

只检查能不能登录共享服务器。单进程、每次一条 SSH，绝不并发。
不启动 Mouse/Human 分析，不读取 RDS，不改 STATUS。

双击启动器会打开中文窗口，点「开始检测」才连服务器。
命令行默认也可只测 1 次：python ssh_health_probe.py --cli --once
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import threading
import time
from pathlib import Path

PROBE_VERSION = "1.0.1"
MAX_REPEAT = 2
MIN_INTERVAL = 60
REMOTE_TIMEOUT = 30
CONNECT_TIMEOUT = 12
FORBIDDEN_REMOTE_TOKENS = (
    "readRDS",
    "MOUSE_CD8_REFERENCE_MAP_01_M0_env.R",
    "make.projection",
    "cellstate.predict",
    "IR2_v2_CD8.rds",
    "ref_TILAtlas_mouse_v1.rds",
)

REMOTE_PY = r"""
import datetime, json, os, pathlib, socket
uid = os.getuid()
user = None
try:
    import pwd
    user = pwd.getpwuid(uid).pw_name
except Exception:
    user = os.environ.get('USER') or os.environ.get('LOGNAME')
matched = []
scan_error = None
try:
    for p in pathlib.Path('/proc').iterdir():
        if not p.name.isdigit():
            continue
        try:
            if p.stat().st_uid != uid:
                continue
            cmd = (p / 'cmdline').read_bytes().replace(b'\0', b' ').decode('utf-8', errors='replace')
            name = (p / 'comm').read_text(encoding='utf-8', errors='replace').strip()
            blob = (name + ' ' + cmd).lower()
            if any(k in blob for k in ('ssh', 'sshd', 'mouse_cd8_reference_map', 'm0_transport', 'ssh_health_probe')):
                matched.append({'pid': int(p.name), 'name': name, 'cmd': cmd[:240]})
        except (OSError, PermissionError):
            pass
except Exception as e:
    scan_error = type(e).__name__ + ': ' + str(e)
uptime = ''
try:
    uptime = pathlib.Path('/proc/uptime').read_text(encoding='utf-8', errors='replace').strip()
except OSError:
    pass
print(json.dumps({
    'marker': 'SSH_HEALTH_OK',
    'hostname': socket.gethostname(),
    'uid': uid,
    'whoami': user,
    'date_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
    'uptime': uptime,
    'loadavg': os.getloadavg() if hasattr(os, 'getloadavg') else None,
    'own_matching_processes': matched,
    'process_scan_error': scan_error,
    'RDS_reads': 0,
}, separators=(',', ':')))
"""


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat()


def redact(text: str, host: str | None, user: str | None, port: str | None) -> str:
    s = text
    local = os.environ.get("USERNAME") or os.environ.get("USER") or ""
    if host:
        s = s.replace(host, "[HOST]")
    if user:
        s = s.replace(user, "[REMOTE_USER]")
    if local:
        s = s.replace(local, "[LOCAL_USER]")
    if port:
        s = re.sub(r"(?<!\d)" + re.escape(str(port)) + r"(?!\d)", "[PORT]", s)
    s = re.sub(r"\b(?:\d{1,3}\.){3}\d{1,3}\b", "[IP]", s)
    s = re.sub(r"SHA256:[A-Za-z0-9+/=]+", "SHA256:[FINGERPRINT]", s)
    s = re.sub(r"\b(?:[0-9a-f]{2}:){15,}[0-9a-f]{2}\b", "[FINGERPRINT]", s, flags=re.I)
    return s


def classify_protocol(text: str, exit_code: int | None, timeout: bool) -> dict:
    t = text or ""
    low = t.lower()

    def has(*needles: str) -> bool:
        return any(n.lower() in low for n in needles)

    dns = "FAIL" if has("name or service not known", "could not resolve", "nodename nor servname", "getaddrinfo failed") else (
        "PASS" if has("resolving ", "connecting to ") else "NOT_RUN"
    )
    if has("connection established"):
        tcp = "PASS"
    elif has("connection refused"):
        tcp = "FAIL"
    elif has("no route to host", "network is unreachable"):
        tcp = "FAIL"
    elif timeout and not has("connection established"):
        tcp = "FAIL"
    elif has("connecting to "):
        tcp = "FAIL" if exit_code not in (0, None) and not has("connection established") else "UNKNOWN"
    else:
        tcp = "NOT_RUN"

    if has("exceeded maxstartups"):
        banner = "FAIL"
    elif has("remote protocol version"):
        banner = "PASS"
    elif has("kex_exchange_identification"):
        banner = "FAIL"
    else:
        banner = "NOT_RUN" if tcp != "PASS" else "FAIL"

    if has("authenticated to "):
        auth = "PASS"
    elif has("permission denied"):
        auth = "FAIL"
    elif has("exceeded maxstartups"):
        auth = "NOT_RUN"
    elif tcp != "PASS":
        auth = "NOT_RUN"
    else:
        auth = "FAIL" if exit_code not in (0, None) else "UNKNOWN"

    if has("exec request accepted", "sending command:"):
        if exit_code == 0:
            remote = "PASS"
        elif exit_code is None:
            remote = "UNKNOWN"
        else:
            remote = "FAIL"
    elif auth != "PASS":
        remote = "NOT_RUN"
    else:
        remote = "FAIL" if exit_code not in (0, None) else "UNKNOWN"

    if timeout:
        error_class = "timeout"
    elif has("exceeded maxstartups"):
        error_class = "Exceeded MaxStartups"
    elif has("connection refused"):
        error_class = "connection_refused"
    elif has("connection reset", "kex_exchange_identification: connection reset"):
        error_class = "reset"
    elif has("no route to host", "network is unreachable"):
        error_class = "no_route"
    elif has("permission denied"):
        error_class = "authentication_failed"
    elif has("host key verification failed", "remote host identification has changed"):
        error_class = "host_key_error"
    elif exit_code == 0 or (exit_code is None and has("authenticated to ") and has("exec request accepted")):
        error_class = None
    elif has("authenticated to ") and (has("exec request accepted") or has("sending command:")):
        error_class = "remote_command_error"
    elif has("kex_exchange_identification", "connection closed by remote host"):
        error_class = "sshd_other"
    else:
        error_class = "other"

    if has("exceeded maxstartups"):
        last_stage = "banner/MaxStartups"
    elif has("sending command:") or has("exec request accepted"):
        last_stage = "exec"
    elif has("authenticated to "):
        last_stage = "authentication"
    elif has("remote protocol version"):
        last_stage = "kex"
    elif has("connection established"):
        last_stage = "tcp"
    elif dns == "FAIL":
        last_stage = "dns"
    else:
        last_stage = "unknown"

    return {
        "dns": dns,
        "tcp_22": tcp,
        "ssh_banner": banner,
        "authentication": auth,
        "remote_command": remote,
        "error_class": error_class,
        "last_stage": last_stage,
        "tcp_established": has("connection established"),
        "maxstartups": has("exceeded maxstartups"),
        "authenticated": has("authenticated to "),
        "exec_accepted": has("exec request accepted") or has("sending command:"),
    }


def dns_lookup(host: str) -> dict:
    start = time.monotonic()
    try:
        infos = socket.getaddrinfo(host, None, type=socket.SOCK_STREAM)
        addrs = sorted({item[4][0] for item in infos})
        return {"status": "PASS", "addresses_redacted": ["[IP]"] * len(addrs), "address_count": len(addrs), "latency_ms": round((time.monotonic() - start) * 1000, 1)}
    except socket.gaierror as exc:
        return {"status": "FAIL", "error": type(exc).__name__, "latency_ms": round((time.monotonic() - start) * 1000, 1)}


STATUS_ZH = {
    "PASS": "通过",
    "FAIL": "失败",
    "NOT_RUN": "未检测",
    "UNKNOWN": "不确定",
    None: "无",
}
ERROR_ZH = {
    None: "无",
    "Exceeded MaxStartups": "服务器入口排队满了（Exceeded MaxStartups）",
    "timeout": "超时",
    "connection_refused": "连接被拒绝",
    "reset": "连接被重置",
    "no_route": "网络不可达",
    "authentication_failed": "登录失败（账号或密钥）",
    "host_key_error": "主机密钥不匹配",
    "sshd_other": "SSH 服务返回了未分类的关闭/握手错误",
    "remote_command_error": "已经登录成功，但登录后的检查命令自己出错了",
    "other": "未归类错误（见下方原始报错）",
}
STAGE_ZH = {
    "dns": "域名解析",
    "tcp": "TCP 连接",
    "banner/MaxStartups": "SSH 握手 / 入口排队",
    "kex": "密钥交换",
    "authentication": "登录认证",
    "exec": "远程命令",
    "unknown": "未知阶段",
}


def ssh_binary() -> str:
    found = shutil.which("ssh")
    if found:
        return found
    win = Path(os.environ.get("SystemRoot", r"C:\Windows")) / "System32" / "OpenSSH" / "ssh.exe"
    if win.exists():
        return str(win)
    raise FileNotFoundError("找不到本机 ssh 程序")


def zh_status(value: str | None) -> str:
    return STATUS_ZH.get(value, str(value) if value is not None else "无")


def apply_remote_error(classified: dict, remote_error: str | None) -> dict:
    if not remote_error:
        return classified
    if classified.get("authenticated") and re.search(r"(Error|Exception):", remote_error):
        classified["error_class"] = "remote_command_error"
        classified["remote_command"] = "FAIL"
    return classified


def extract_remote_error(text: str) -> str | None:
    kept: list[str] = []
    for line in (text or "").splitlines():
        s = line.rstrip()
        if s.startswith(("debug1:", "debug2:", "debug3:", "OpenSSH_")):
            continue
        low = s.lower()
        if "exceeded maxstartups" in low or "kex_exchange_identification" in low:
            kept.append(s)
            continue
        if s.startswith(("Traceback", "  File ", "    ")):
            kept.append(s)
            continue
        if re.match(r"^[A-Za-z_][\w.]*((Error)|(Exception)|(Warning)):", s):
            kept.append(s)
            continue
        if s.startswith(("Connection closed", "Permission denied", "ssh:", "Connection reset", "Disconnected from")):
            kept.append(s)
    if not kept:
        return None
    return "\n".join(kept[-30:])


def conclusion_from(row: dict) -> str:
    detail = (row.get("remote_error") or "").strip()
    if row.get("error_class") == "Exceeded MaxStartups":
        return "连不上。原因：服务器 SSH 入口排队满了，在核对密码/密钥之前就把连接拒了。不是分析任务把连接开爆，也不是 R 包或数据文件出错。"
    if row.get("error_class") == "remote_command_error" or (
        row.get("authentication") == "PASS" and row.get("remote_command") == "FAIL"
    ):
        msg = "SSH 已经登录成功，不是又连不上。失败的是登录之后的检查命令。"
        if detail:
            msg += " 原始报错：" + detail.replace("\n", " | ")
        return msg
    if row.get("authentication") == "PASS" and row.get("remote_command") in ("PASS", "UNKNOWN") and not row.get("error_class"):
        return "连上了。已经登录成功，并执行了极轻量的只读检查。"
    if row.get("error_class") == "timeout":
        return "连不上。原因：等待超时。请看停在哪一步，不要当成分析程序失败。"
    if row.get("error_class"):
        stage = STAGE_ZH.get(row.get("last_stage"), row.get("last_stage"))
        err = ERROR_ZH.get(row.get("error_class"), row.get("error_class"))
        msg = f"连不上。停在「{stage}」。原因：{err}。"
        if detail:
            msg += " 原始报错：" + detail.replace("\n", " | ")
        return msg
    return "结果不完整，请查看保存的日志。"


def format_report(summary: dict, out_dir: Path | None = None) -> str:
    last = summary
    attempts = summary.get("attempts") or [summary]
    if attempts:
        last = attempts[-1]
    lines = [
        "SSH 连通性检测",
        "只检查能不能登录服务器，不会启动 Mouse/Human 分析，不会读取数据。",
        "",
        "总结果：",
        "  " + (last.get("conclusion") or summary.get("conclusion") or ""),
        "",
        "分项：",
        f"  域名解析：{zh_status(summary.get('dns') or last.get('dns'))}",
        f"  端口连通：{zh_status(summary.get('tcp_22') or last.get('tcp_22'))}（实际端口不是 22，是 8061）",
        f"  SSH 握手：{zh_status(summary.get('ssh_banner') or last.get('ssh_banner'))}",
        f"  登录认证：{zh_status(summary.get('authentication') or last.get('authentication'))}",
        f"  远程命令：{zh_status(summary.get('remote_command') or last.get('remote_command'))}",
        f"  错误类型：{ERROR_ZH.get(summary.get('error_class') if 'error_class' in summary else last.get('error_class'), last.get('error_class'))}",
        f"  停在哪步：{STAGE_ZH.get(last.get('last_stage'), last.get('last_stage') or '无')}",
        f"  耗时毫秒：{summary.get('latency_ms') if summary.get('latency_ms') is not None else last.get('latency_ms')}",
        f"  服务器名：{summary.get('server_hostname') or last.get('server_hostname') or '未取得'}",
        f"  本次连接次数：{summary.get('attempt_count') or len(attempts)}（不会并发）",
    ]
    raw = last.get("remote_error") or summary.get("remote_error")
    if raw:
        lines.extend(["", "原始报错：", *[("  " + x) for x in str(raw).splitlines()]])
    if out_dir:
        lines.extend(["", f"详细日志：{out_dir}"])
    return "\n".join(lines) + "\n"


def parse_remote_stdout(raw: str) -> dict | None:
    for line in reversed((raw or "").splitlines()):
        line = line.strip()
        if not line.startswith("{"):
            continue
        try:
            obj = json.loads(line)
        except json.JSONDecodeError:
            continue
        if obj.get("marker") == "SSH_HEALTH_OK":
            return obj
    return None


def write_json(path: Path, obj: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def classify_files(paths: list[Path], out_dir: Path | None, host: str | None, user: str | None, port: str | None) -> dict:
    results = []
    for path in paths:
        text = path.read_text(encoding="utf-8", errors="replace")
        classified = classify_protocol(text, exit_code=None, timeout=False)
        remote_error = extract_remote_error(text)
        classified = apply_remote_error(classified, remote_error)
        row = {
            "timestamp": utc_now(),
            "mode": "classify-file",
            "source": str(path),
            **classified,
            "remote_error": remote_error,
            "latency_ms": None,
            "server_hostname": None,
            "probe_version": PROBE_VERSION,
        }
        row["conclusion"] = conclusion_from(row)
        results.append(row)
    payload = {
        "timestamp": utc_now(),
        "dns": results[-1]["dns"] if results else "NOT_RUN",
        "tcp_22": results[-1]["tcp_22"] if results else "NOT_RUN",
        "ssh_banner": results[-1]["ssh_banner"] if results else "NOT_RUN",
        "authentication": results[-1]["authentication"] if results else "NOT_RUN",
        "remote_command": results[-1]["remote_command"] if results else "NOT_RUN",
        "error_class": results[-1]["error_class"] if results else None,
        "remote_error": results[-1].get("remote_error") if results else None,
        "latency_ms": None,
        "server_hostname": None,
        "conclusion": results[-1]["conclusion"] if results else "没有可分类的日志",
        "attempts": results,
        "attempt_count": len(results),
        "network_calls": 0,
        "RDS_reads": 0,
    }
    if out_dir:
        write_json(out_dir / "result.json", payload)
        (out_dir / "结果.txt").write_text(format_report(payload, out_dir), encoding="utf-8-sig")
        for i, path in enumerate(paths, 1):
            (out_dir / f"classified_{i}_redacted.log").write_text(
                redact(path.read_text(encoding="utf-8", errors="replace"), host, user, port),
                encoding="utf-8",
            )
    return payload


def live_attempt(args: argparse.Namespace, attempt: int, out_dir: Path) -> dict:
    ssh = ssh_binary()
    d = out_dir / f"attempt{attempt}"
    d.mkdir(parents=True, exist_ok=False)
    cmd = [
        ssh, "-vv",
        "-p", str(args.port),
        "-o", "BatchMode=yes",
        "-o", "ConnectionAttempts=1",
        "-o", "ConnectTimeout=" + str(CONNECT_TIMEOUT),
        "-o", "StrictHostKeyChecking=yes",
        "-o", "UpdateHostKeys=no",
        f"{args.user}@{args.host}",
        "python3", "-",
    ]
    started = utc_now()
    tick = time.monotonic()
    timeout = False
    try:
        proc = subprocess.run(
            cmd,
            input=REMOTE_PY.encode("utf-8"),
            capture_output=True,
            timeout=REMOTE_TIMEOUT,
        )
        stdout, stderr, rc = proc.stdout, proc.stderr, proc.returncode
    except subprocess.TimeoutExpired as exc:
        stdout, stderr, rc, timeout = exc.stdout or b"", exc.stderr or b"", None, True
    elapsed_ms = round((time.monotonic() - tick) * 1000, 1)
    ended = utc_now()
    stdout_text = stdout.decode("utf-8", errors="replace")
    stderr_text = stderr.decode("utf-8", errors="replace")
    (d / "stdout_redacted.log").write_text(redact(stdout_text, args.host, args.user, str(args.port)), encoding="utf-8")
    (d / "stderr_redacted.log").write_text(redact(stderr_text, args.host, args.user, str(args.port)), encoding="utf-8")
    classified = classify_protocol(stderr_text, rc, timeout)
    remote_error = extract_remote_error(stderr_text)
    classified = apply_remote_error(classified, remote_error)
    remote = parse_remote_stdout(stdout_text) if rc == 0 else None
    row = {
        "timestamp": started,
        "end": ended,
        "attempt": attempt,
        "mode": "live",
        "dns": "PASS" if args._dns["status"] == "PASS" else "FAIL",
        "tcp_22": classified["tcp_22"],
        "ssh_banner": classified["ssh_banner"],
        "authentication": classified["authentication"],
        "remote_command": "PASS" if remote and remote.get("marker") == "SSH_HEALTH_OK" else classified["remote_command"],
        "error_class": classified["error_class"],
        "last_stage": classified["last_stage"],
        "latency_ms": elapsed_ms,
        "exit_code": rc,
        "timeout": timeout,
        "tcp_established": classified["tcp_established"],
        "maxstartups": classified["maxstartups"],
        "server_hostname": remote.get("hostname") if remote else None,
        "whoami": remote.get("whoami") if remote else None,
        "remote_marker": remote.get("marker") if remote else None,
        "own_matching_process_count": len(remote.get("own_matching_processes") or []) if remote else None,
        "remote_error": remote_error,
        "RDS_reads": 0,
        "probe_version": PROBE_VERSION,
    }
    row["conclusion"] = conclusion_from(row)
    write_json(d / "receipt.json", {
        **row,
        "argv_redacted": redact(json.dumps(cmd), args.host, args.user, str(args.port)),
        "remote": remote,
    })
    return row


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="SSH 连通性检测：只检查能不能登录，不启动分析任务。",
        epilog="默认只测 1 次。禁止并发、循环轰炸和压力测试。",
    )
    p.add_argument("--host", default="biotrainee.cn", help="服务器主机名")
    p.add_argument("--port", default="8061", help="SSH 端口")
    p.add_argument("--user", default="t130627", help="登录用户名")
    p.add_argument("--once", action="store_true", help="只测 1 次（默认）")
    p.add_argument("--repeat", type=int, default=1, help="次数，只能是 1 或 2")
    p.add_argument("--interval", type=int, default=MIN_INTERVAL, help="两次之间的间隔秒数；若测 2 次，至少 60 秒")
    p.add_argument("--classify-file", action="append", default=[], help="离线解读已有 ssh -vv 日志，不联网")
    p.add_argument("--out", default=None, help="结果保存目录")
    p.add_argument("--gui", action="store_true", help="打开中文窗口")
    p.add_argument("--cli", action="store_true", help="命令行输出，不打开窗口")
    return p


def validate_args(args: argparse.Namespace) -> None:
    if args.once:
        args.repeat = 1
    if args.repeat < 1 or args.repeat > MAX_REPEAT:
        raise SystemExit(f"次数只能是 1 或 2，现在是 {args.repeat}")
    if args.repeat == 2 and args.interval < MIN_INTERVAL:
        raise SystemExit(f"测 2 次时，间隔必须至少 {MIN_INTERVAL} 秒")
    for token in FORBIDDEN_REMOTE_TOKENS:
        if token in REMOTE_PY:
            raise SystemExit("内部探测命令包含禁止的科研操作，已中止")


def default_out(project_root: Path) -> Path:
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    return project_root / "reports" / "diagnostics" / "ssh_health_probe" / stamp


def configure_stdio() -> None:
    if sys.platform != "win32":
        return
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8")
        except Exception:
            pass


def pid_is_running(pid: int) -> bool:
    if pid <= 0:
        return False
    if sys.platform == "win32":
        try:
            import ctypes
            kernel = ctypes.windll.kernel32
            handle = kernel.OpenProcess(0x1000, False, pid)
            if handle:
                kernel.CloseHandle(handle)
                return True
        except Exception:
            return False
        return False
    try:
        os.kill(pid, 0)
        return True
    except OSError:
        return False


def acquire_live_lock(project_root: Path) -> Path:
    lock = project_root / "reports" / "diagnostics" / "ssh_health_probe" / "LIVE.lock"
    lock.parent.mkdir(parents=True, exist_ok=True)
    if lock.exists():
        try:
            old = int(lock.read_text(encoding="utf-8").strip().split()[0])
        except (ValueError, OSError):
            old = 0
        if pid_is_running(old) and old != os.getpid():
            raise SystemExit("已经有一次检测在进行，不要连点。等当前窗口出结果后再测。")
    lock.write_text(str(os.getpid()), encoding="utf-8")
    return lock


def run_probe(args: argparse.Namespace) -> tuple[int, dict, Path]:
    here = Path(__file__).resolve()
    project_root = here.parents[1]
    live_lock = None if args.classify_file else acquire_live_lock(project_root)
    try:
        return _run_probe_body(args, project_root)
    finally:
        if live_lock and live_lock.exists():
            try:
                live_lock.unlink()
            except OSError:
                pass


def _run_probe_body(args: argparse.Namespace, project_root: Path) -> tuple[int, dict, Path]:
    out_dir = Path(args.out) if args.out else default_out(project_root)
    if out_dir.exists():
        raise SystemExit(f"结果目录已存在，拒绝覆盖：{out_dir}")
    out_dir.mkdir(parents=True, exist_ok=False)
    (out_dir / "LOCK").write_text(str(os.getpid()), encoding="utf-8")

    if args.classify_file:
        payload = classify_files([Path(x) for x in args.classify_file], out_dir, args.host, args.user, str(args.port))
        write_json(out_dir / "result.json", payload)
        return 0, payload, out_dir

    args._dns = dns_lookup(args.host)
    attempts = []
    for n in range(1, args.repeat + 1):
        if n == 2:
            time.sleep(args.interval)
        row = live_attempt(args, n, out_dir)
        row["dns_lookup"] = args._dns
        attempts.append(row)
        if row.get("authentication") == "PASS" or row.get("error_class") not in (
            "Exceeded MaxStartups", "timeout", "connection_refused", "reset", "no_route", "sshd_other",
        ):
            break
        if n == 1 and args.repeat == 1:
            break

    summary = {
        "timestamp": utc_now(),
        "dns": args._dns["status"],
        "tcp_22": attempts[-1]["tcp_22"],
        "ssh_banner": attempts[-1]["ssh_banner"],
        "authentication": attempts[-1]["authentication"],
        "remote_command": attempts[-1]["remote_command"],
        "error_class": attempts[-1]["error_class"],
        "remote_error": attempts[-1].get("remote_error"),
        "latency_ms": attempts[-1]["latency_ms"],
        "server_hostname": attempts[-1]["server_hostname"],
        "conclusion": attempts[-1]["conclusion"],
        "attempts": attempts,
        "attempt_count": len(attempts),
        "max_concurrent_connections": 1,
        "network_calls": len(attempts),
        "RDS_reads": 0,
        "probe_version": PROBE_VERSION,
    }
    redacted = json.loads(redact(json.dumps(summary), args.host, args.user, str(args.port)))
    write_json(out_dir / "result.json", redacted)
    (out_dir / "结果.txt").write_text(format_report(redacted, out_dir), encoding="utf-8-sig")
    code = 0 if attempts[-1].get("authentication") == "PASS" else 2
    return code, redacted, out_dir


def launch_gui(argv: list[str] | None = None) -> int:
    import tkinter as tk
    from tkinter import font as tkfont
    from tkinter.scrolledtext import ScrolledText

    root = tk.Tk()
    root.title("SSH 连通性检测")
    root.geometry("720x560")
    root.minsize(560, 420)
    family = "Microsoft YaHei UI" if sys.platform == "win32" else "sans-serif"
    ui = tkfont.Font(family=family, size=11)
    title_font = tkfont.Font(family=family, size=16, weight="bold")
    body = tkfont.Font(family=family, size=12)

    last_dir: list[Path | None] = [None]
    busy = {"on": False}

    tk.Label(root, text="SSH 连通性检测", font=title_font, anchor="w").pack(fill="x", padx=18, pady=(16, 4))
    tk.Label(
        root,
        text="点「开始检测」后，只测 1 次能不能登录共享服务器。\n不会启动 Mouse/Human 分析，不会读取 RDS，也不会改科学结果。",
        font=ui,
        justify="left",
        anchor="w",
    ).pack(fill="x", padx=18, pady=(0, 10))

    btn_row = tk.Frame(root)
    btn_row.pack(fill="x", padx=18, pady=4)
    start_btn = tk.Button(btn_row, text="开始检测", font=body, width=12)
    start_btn.pack(side="left")
    open_btn = tk.Button(btn_row, text="打开结果文件夹", font=body, width=14, state="disabled")
    open_btn.pack(side="left", padx=(10, 0))

    status = tk.StringVar(value="还没开始。打开窗口不会自动连接。")
    tk.Label(root, textvariable=status, font=ui, anchor="w", fg="#333333").pack(fill="x", padx=18, pady=(8, 4))

    text = ScrolledText(root, font=ui, wrap="word", height=18)
    text.pack(fill="both", expand=True, padx=18, pady=(0, 16))
    text.insert("1.0", "检测结果会显示在这里。\n\n如果失败提示「入口排队满了」，请等几分钟再点一次，不要连续狂点。")
    text.configure(state="disabled")

    def show(msg: str) -> None:
        text.configure(state="normal")
        text.delete("1.0", "end")
        text.insert("1.0", msg)
        text.configure(state="disabled")

    def open_folder() -> None:
        if last_dir[0] and last_dir[0].exists():
            os.startfile(last_dir[0])  # type: ignore[attr-defined]

    def finished(ok: bool, report: str, out_dir: Path | None, err: str | None) -> None:
        busy["on"] = False
        start_btn.configure(state="normal")
        if out_dir:
            last_dir[0] = out_dir
            open_btn.configure(state="normal")
        if err:
            status.set("检测出错")
            show(err)
            return
        status.set("检测完成：已连上" if ok else "检测完成：没连上")
        show(report)

    def worker() -> None:
        try:
            args = build_parser().parse_args(["--once"] + (argv or []))
            validate_args(args)
            code, summary, out_dir = run_probe(args)
            report = format_report(summary, out_dir)
            root.after(0, lambda: finished(code == 0, report, out_dir, None))
        except Exception as exc:
            err = f"检测失败：{exc}"
            root.after(0, lambda e=err: finished(False, "", None, e))

    def start() -> None:
        if busy["on"]:
            return
        busy["on"] = True
        start_btn.configure(state="disabled")
        open_btn.configure(state="disabled")
        status.set("正在检测，请稍候（只测 1 次）…")
        show("正在连接，请不要再点。")
        threading.Thread(target=worker, daemon=True).start()

    start_btn.configure(command=start)
    open_btn.configure(command=open_folder)
    root.mainloop()
    return 0


def should_open_gui(args: argparse.Namespace, argv: list[str] | None) -> bool:
    if args.cli or args.classify_file:
        return False
    if args.gui:
        return True
    raw = list(sys.argv[1:] if argv is None else argv)
    return sys.platform == "win32" and raw == []


def main(argv: list[str] | None = None) -> int:
    configure_stdio()
    args = build_parser().parse_args(argv)
    if should_open_gui(args, argv):
        return launch_gui(argv)
    validate_args(args)
    code, summary, out_dir = run_probe(args)
    print(format_report(summary, out_dir))
    return code


if __name__ == "__main__":
    sys.exit(main())

