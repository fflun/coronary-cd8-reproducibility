"""Bounded read-only follow-up: normal software/module locations, no credentials."""
from pathlib import Path
import json
import subprocess
import time

roots = ["/software", "/apps", "/share", "/shared", "/public", "/biosoft",
         "/opt/software", "/opt/biosoft", "/opt/apps", "/opt/modulefiles",
         "/usr/local/apps", "/usr/local/software", "/usr/local/modulefiles",
         "/usr/share/modules", "/usr/share/lmod", "/etc/modulefiles",
         "/etc/environment-modules", "/home/data/software", "/home/data/biosoft",
         "/home/data/shared", "/home/data/public", "/home/data/modulefiles",
         "/home/data/t130627/software", "/home/data/t130627/apps",
         "/home/data/t130627/.local/bin", "/home/data/t130627/.local/share",
         "/home/data/t130627/.conda/envs", "/home/data/t130627/miniconda3/envs",
         "/home/data/t130627/anaconda3/envs"]
existing = [p for p in roots if Path(p).is_dir()]
seen, errors, hits = set(), [], []
stack = [(Path(p), 0) for p in existing]
started = time.monotonic()
while stack and len(seen) < 1500 and time.monotonic() - started < 15:
    path, depth = stack.pop()
    if str(path) in seen:
        continue
    seen.add(str(path))
    try:
        children = list(path.iterdir())
    except OSError as exc:
        errors.append({"path": str(path), "error": type(exc).__name__})
        continue
    for child in children:
        name = child.name.lower()
        if "cellranger" in name or "refdata" in name:
            hits.append({"path": str(child), "resolved": str(child.resolve()),
                         "is_dir": child.is_dir()})
        if (child.is_dir() and not child.is_symlink() and depth < 4
                and not name.startswith(".")
                and name not in ["node_modules", "pkgs", "site-packages", "share",
                                 "man", "doc", "include", "cache"]):
            stack.append((child, depth + 1))
command = ("printf 'CELLRANGER_PATH\\n'; command -v cellranger || true; "
           "printf 'MODULE_INTERFACE\\n'; "
           "if type module >/dev/null 2>&1; then module -t avail 2>&1; "
           "else printf 'MODULE_NOT_DEFINED\\n'; fi; "
           "printf 'LMOD_MODULECMD_PATH\\n'; command -v lmod || true; command -v modulecmd || true")
try:
    run = subprocess.run(["bash", "-lc", command], capture_output=True, text=True, timeout=10)
    module_result = {"exit": run.returncode, "stdout": run.stdout[:15000],
                     "stderr": run.stderr[:1000], "truncated": len(run.stdout) > 15000}
except Exception as exc:
    module_result = {"error": type(exc).__name__ + ": " + str(exc)}
print(json.dumps({"roots_requested": roots, "roots_existing": existing,
                  "directories_scanned": len(seen), "scan_truncated": bool(stack),
                  "hits": hits, "errors": errors, "module_query": module_result,
                  "license_entitlement_checked": False,
                  "note": "A discovered installation alone would not prove license entitlement."}))
