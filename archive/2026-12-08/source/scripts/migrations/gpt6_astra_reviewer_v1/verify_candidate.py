"""Offline verification only. Does not import a model client into any review run."""
from pathlib import Path
import datetime
import difflib
import hashlib
import json
import subprocess
import shutil

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
EVIDENCE = OUT / "evidence"
EVIDENCE.mkdir(exist_ok=True)

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def write(p, data):
    with p.open("x", encoding="utf-8", newline="\n") as f:
        f.write(data)

def jsave(p, data):
    write(p, json.dumps(data, ensure_ascii=False, indent=2) + "\n")

def run(name, args, cwd=ROOT):
    result = subprocess.run(args, cwd=cwd, capture_output=True, text=True,
                            encoding="utf-8", errors="replace", timeout=45,
                            creationflags=subprocess.CREATE_NO_WINDOW)
    write(EVIDENCE / f"{name}.log", result.stdout + result.stderr)
    return {"name": name, "argv": list(map(str, args)), "cwd": str(cwd),
            "exit_code": result.returncode, "log": str(EVIDENCE / f"{name}.log")}

baseline = json.loads((OUT / "baseline.json").read_text(encoding="utf-8"))
changed = []
patch = []
for before in sorted((OUT / "baseline/scripts/llm_supervisor").iterdir()):
    rel = "scripts/llm_supervisor/" + before.name
    after = OUT / "candidate" / rel
    a = before.read_text(encoding="utf-8").splitlines(keepends=True)
    b = after.read_text(encoding="utf-8").splitlines(keepends=True)
    if a != b:
        patch.extend(difflib.unified_diff(a, b, fromfile="a/"+rel, tofile="b/"+rel))
        changed.append(rel)
write(OUT / "candidate.patch", "".join(patch))
node = shutil.which("node")
checks = [run("baseline_tests", [node, "--test", str(OUT / "baseline/scripts/llm_supervisor/supervisor.test.mjs")]),
          run("candidate_syntax", [node, "--check", str(OUT / "candidate/scripts/llm_supervisor/supervisor.mjs")]),
          run("candidate_tests", [node, "--test", str(OUT / "candidate/scripts/llm_supervisor/supervisor.test.mjs")])]
sdk_uri = (ROOT / "scripts/llm_supervisor/node_modules/@openai/codex-sdk/dist/index.js").as_uri()
checks.append(run("installed_sdk_import_only", [node, "--input-type=module", "-e",
  'const m = await import(process.argv[1]); if(typeof m.Codex !== "function") throw new Error("Missing Codex export"); console.log("SDK_IMPORT_PASS; NO_CLIENT_CONSTRUCTION; NO_THREAD; NO_MODEL_CALL");', sdk_uri]))

# Reconstruct only inside this new isolated verification tree.
scratch = OUT / "patch-check"
for before in (OUT / "baseline/scripts/llm_supervisor").iterdir():
    target = scratch / "scripts/llm_supervisor" / before.name
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("xb") as f:
        f.write(before.read_bytes())
directory = scratch.relative_to(ROOT).as_posix()
checks.append(run("patch_apply_check", ["git", "apply", "--check", "--directory="+directory, str(OUT / "candidate.patch")]))
if checks[-1]["exit_code"] == 0:
    checks.append(run("patch_reconstruct", ["git", "apply", "--directory="+directory, str(OUT / "candidate.patch")]))
reconstruction = [{"path": rel,
                   "exact_bytes_match": (scratch / rel).read_bytes() == (OUT / "candidate" / rel).read_bytes(),
                   "normalized_text_match": (scratch / rel).read_text(encoding="utf-8") == (OUT / "candidate" / rel).read_text(encoding="utf-8")}
                  for rel in changed]
integrity = [{"path": r["path"], "before_sha256": r["sha256"],
              "after_sha256": sha(ROOT / r["path"]), "unchanged": r["sha256"] == sha(ROOT / r["path"])}
             for r in baseline["files"] + baseline["sdk_files"]]
result = {
 "checked_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
 "candidate_status": "CANDIDATE_READY_FOR_REVIEW" if
    all(c["exit_code"] == 0 for c in checks) and all(r["normalized_text_match"] for r in reconstruction)
    and all(r["unchanged"] for r in integrity) else "REVIEW_REQUIRED",
 "changed_paths_in_candidate": changed, "checks": checks,
 "patch_reconstruction": reconstruction, "source_and_control_integrity": integrity,
 "live_model_calls": 0, "server_connections": 0, "rds_reads": 0,
 "science_runs": 0, "existing_task_model_changes": 0, "production_entry_adopted": False,
 "astra_runtime_compatibility": "NOT_RUN", "semantic_model_evaluation": "NOT_RUN",
 "sandbox_runtime_enforcement": "NOT_RUN",
 "limits": ["Offline doubles verify wrapper behavior, not model judgment or sandbox enforcement.",
            "Installed SDK import and types do not verify account/model availability.",
            "Only listed small source/control/SDK files were hashed; no RDS or scientific output rehash."]}
jsave(EVIDENCE / "verification.json", result)
print(json.dumps({"status": result["candidate_status"], "checks": [{"name": c["name"], "exit_code": c["exit_code"]} for c in checks], "unchanged": sum(r["unchanged"] for r in integrity), "total": len(integrity)}, ensure_ascii=False))
