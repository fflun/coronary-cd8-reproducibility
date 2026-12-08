"""Seal this candidate-only handoff. No code adoption or model calls."""
from pathlib import Path
import datetime
import hashlib
import json

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
REPORT = ROOT / "reports/migrations/GPT6_ASTRA_REVIEWER_CANDIDATE_v1.md"

def record(p):
    data = p.read_bytes()
    return {"path": p.relative_to(ROOT).as_posix(), "bytes": len(data),
            "sha256": hashlib.sha256(data).hexdigest()}

def save(p, obj):
    with p.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(obj, f, ensure_ascii=False, indent=2)
        f.write("\n")

baseline = json.loads((OUT / "baseline.json").read_text(encoding="utf-8"))
verification = json.loads((OUT / "evidence/verification.json").read_text(encoding="utf-8"))
assert verification["candidate_status"] == "CANDIDATE_READY_FOR_REVIEW"
cases = json.loads((OUT / "acceptance_cases.json").read_text(encoding="utf-8"))
assert len(cases["cases"]) == 6 and len({x["id"] for x in cases["cases"]}) == 6
assert not cases["authorized_for_live_execution_now"]
integrity = [{"path": r["path"], "unchanged": record(ROOT / r["path"])["sha256"] == r["sha256"]}
             for r in baseline["files"] + baseline["sdk_files"]]
assert all(x["unchanged"] for x in integrity)
save(OUT / "evidence/final_integrity.json", {
    "checked_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "items": integrity, "unchanged": len(integrity),
    "production_entry_adopted": False, "root_status_modified_by_this_task": False,
    "live_model_calls": 0, "server_connections": 0, "rds_reads": 0,
    "existing_task_model_changes": 0})
manifest_path = OUT / "artifact_manifest.json"
assert not manifest_path.exists()
files = sorted(p for p in OUT.rglob("*") if p.is_file() and p != manifest_path)
files.append(REPORT)
assert len(files) == len(set(files))
manifest = {"schema_version": 1,
            "status": "CANDIDATE_READY_FOR_REVIEW / NOT_APPLIED",
            "base_path": str(ROOT), "excludes": [manifest_path.relative_to(ROOT).as_posix()],
            "note": "Manifest excludes itself to avoid a recursive hash. Synthetic test outputs are retained; they are not live model or scientific evidence.",
            "artifacts": [record(p) for p in files]}
save(manifest_path, manifest)
assert all(record(ROOT / item["path"]) == item for item in manifest["artifacts"])
print(json.dumps({"artifact_count": len(files), "verified": True,
                  "manifest_sha256": record(manifest_path)["sha256"],
                  "control_files_unchanged": len(integrity)}, ensure_ascii=False))
