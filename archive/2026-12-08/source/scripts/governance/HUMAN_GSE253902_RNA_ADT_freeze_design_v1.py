"""Seal a design only. Hash files and check specifications; never open expression arrays."""
import csv
import hashlib
import itertools
import json
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TASK = "HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01"
OLD = "HUMAN-GSE253902-TPEX-ORTHOGONAL-INPUT-FEASIBILITY-01"
WORK = ROOT / "results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_design_v1"
TABLES = ROOT / "results/tables"
TASKBOOK = ROOT / f"reports/tasks/{TASK}_executor_task_v1.md"
SPEC = ROOT / f"reports/tasks/{TASK}_program_specification_v1.json"
LOG = ROOT / f"logs/{TASK}_design_freeze_v1.log"

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

def record(p, role="DESIGN_ARTIFACT"):
    p = Path(p)
    return {"path": p.relative_to(ROOT).as_posix(), "bytes": p.stat().st_size,
            "sha256": sha(p), "role": role}

def rows(p):
    with Path(p).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def save(p, obj):
    with Path(p).open("x", encoding="utf-8", newline="\n") as f:
        json.dump(obj, f, ensure_ascii=False, indent=2)
        f.write("\n")

def savecsv(p, content):
    with Path(p).open("x", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(content[0]))
        w.writeheader(); w.writerows(content)

def note(message):
    with LOG.open("a", encoding="utf-8") as f:
        f.write(datetime.now(timezone.utc).isoformat() + " " + message + "\n")

def prepare():
    WORK.mkdir(exist_ok=False)
    note("DESIGN ONLY START; no SSH, expression parsing, normalization, scores, or analysis.")
    checks = []
    oldout = rows(TABLES / f"{OLD}_output_manifest_v1.csv")
    for row in oldout:
        p = ROOT / row["path"]
        assert p.is_file() and p.stat().st_size == int(row["bytes"]) and sha(p) == row["sha256"], row
    checks.append({"check": "prior_output_manifest", "result": "PASS", "detail": f"{len(oldout)}/{len(oldout)} bytes and SHA256; no matrix parsing"})
    scientific = json.loads((ROOT / "results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1/protected_pre.json").read_text(encoding="utf-8-sig"))
    for row in scientific:
        p = ROOT / row["path"]
        assert p.stat().st_size == row["bytes"] and sha(p) == row["sha256"], row
    checks.append({"check": "prior_protected_inputs", "result": "PASS", "detail": "10/10 before administrative update"})
    for name in ("PROJECT_CURRENT.md", "STATUS.md"):
        shutil.copy2(ROOT / name, WORK / (name + ".before"))
    inputs = []
    for row in rows(TABLES / f"{OLD}_input_manifest_v1.csv"):
        inputs.append(record(ROOT / row["path"], "SCIENCE_INPUT_RAW_READ_ONLY"))
    for name in ("patient_coverage", "actual_ADT_panel", "protein_presence", "matrix_QC", "checks", "input_manifest", "output_manifest"):
        inputs.append(record(TABLES / f"{OLD}_{name}_v1.csv", "PRIOR_EVIDENCE_READ_ONLY"))
    inputs += [record(ROOT / f"reports/{OLD}_controller_report_v1.md", "PRIOR_EVIDENCE_READ_ONLY"),
               record(ROOT / "results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1/sample_mapping.json", "SCIENCE_SAMPLE_MAPPING")]
    for row in scientific:
        if row["path"] not in ("STATUS.md", "PROJECT_CURRENT.md"):
            inputs.append(record(ROOT / row["path"], "PROTECTED_PRIOR_SCIENCE"))
    for name in ("primary_all_gene_effects", "gene_patient_consistency_sensitivity_summary", "cell_analysis_eligibility"):
        inputs.append(record(TABLES / f"HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_{name}_v1.csv", "PROTECTED_PRIOR_SCIENCE"))
    for name in ("PROJECT_CURRENT.md", "STATUS.md"):
        inputs.append(record(WORK / (name + ".before"), "ADMIN_SNAPSHOT_ONLY"))
    dedup = {x["path"]: x for x in inputs}
    inputs = list(dedup.values())
    savecsv(TABLES / f"{TASK}_design_input_manifest_v1.csv", inputs)
    save(WORK / "protected_before.json", scientific)
    save(WORK / "prepared_checks.json", checks)
    note(f"PREPARE PASS: {len(oldout)} prior artifacts; {len(inputs)} design inputs; administrative snapshots saved.")
    print(json.dumps({"prepared": True, "prior_manifest_verified": len(oldout), "design_inputs": len(inputs)}))

def seal():
    checks = json.loads((WORK / "prepared_checks.json").read_text(encoding="utf-8"))
    spec = json.loads(SPEC.read_text(encoding="utf-8"))
    panel = rows(TABLES / f"{OLD}_protein_presence_v1.csv")
    actual = {r["marker"]: r["exact_symbol"] for r in panel}
    assert len(spec["ADT_biological_panel"]) == 21
    assert all(actual[k] == v for k, v in spec["ADT_biological_panel"].items())
    assert sum(spec["expected_P_AB"]) == 1732 and sum(spec["expected_P_B"]) == 2115
    assert len(spec["RNA_programs"]) == 10
    assert all(len(x) == len(set(x)) and len(x) >= 3 for x in spec["RNA_programs"].values())
    assert not spec["analysis_authorized_now"] and not spec["RNA_reference_anchors"]["new_Tpex_candidate_list"]
    checks.append({"check": "specification_vs_prior_panel_and_counts", "result": "PASS", "detail": "21 exact ADT features; 6 patient order; 1732/2115; 10 unique-within-program gene lists"})
    # Synthetic truth table, no real scores: median .5 and Q75 .75.
    for n, m, g, a, x, e in itertools.product((0, .5, .75, 1), repeat=6):
        anchors = [n > .75 and a <= .5 and x <= .5 and e <= .5,
                   g > .75 and m > .5 and n <= .75 and a <= .5 and x <= .5 and e <= .5,
                   a > .75 and m > .5 and e <= .5]
        assert sum(anchors) <= 1
    checks.append({"check": "synthetic_reference_anchor_mutual_exclusion", "result": "PASS", "detail": "4096 synthetic combinations; no real expression or scores read"})
    before = json.loads((WORK / "protected_before.json").read_text(encoding="utf-8"))
    protected = []
    for r in before:
        if r["path"] == "PROJECT_CURRENT.md":
            continue
        actual_r = record(ROOT / r["path"], "UNCHANGED_PROTECTED")
        assert actual_r["sha256"] == r["sha256"] and actual_r["bytes"] == r["bytes"]
        protected.append(actual_r)
    checks.append({"check": "protected_prior_files_after_design", "result": "PASS", "detail": f"{len(protected)}/{len(protected)} unchanged including STATUS; PROJECT_CURRENT administrative update separately recorded"})
    for r in rows(TABLES / f"{TASK}_design_input_manifest_v1.csv"):
        assert sha(ROOT / r["path"]) == r["sha256"]
    checks.append({"check": "design_inputs_seal_readback", "result": "PASS", "detail": "All design-input hashes match; raw files hashed only"})
    text = TASKBOOK.read_text(encoding="utf-8")
    for token in ("NOT STARTED", "ModelNegativeADTnorm", "不等于蛋白阳性", "不建立新Tpex筛选器", "cell-level P值", "NA_NO_REFERENCE"):
        if token == "NA_NO_REFERENCE":
            assert token in json.dumps(spec)
        else:
            assert token in text, token
    checks.append({"check": "scope_and_interpretation_boundaries_present", "result": "PASS", "detail": "Design-only; no candidate/analysis authorization; background/NA/pseudoreplication boundaries explicit"})
    savecsv(TABLES / f"{TASK}_design_QC_v1.csv", checks)
    freeze = {
        "task_id": TASK, "sealed_at_utc": datetime.now(timezone.utc).isoformat(),
        "status": "DESIGN FROZEN / NOT DISPATCHED / NOT STARTED",
        "taskbook": record(TASKBOOK), "program_specification": record(SPEC),
        "input_manifest": record(TABLES / f"{TASK}_design_input_manifest_v1.csv"),
        "analysis_authorized": False, "execution_started": False,
        "prior_results_unchanged": protected,
        "administrative_update": {"before": record(WORK / "PROJECT_CURRENT.md.before"), "after": record(ROOT / "PROJECT_CURRENT.md")},
        "limits": ["no_new_Tpex_candidate_list", "no_existing_membership_change", "no_absolute_ADT_positivity", "no_disease_or_Mouse", "not_independent_study_validation"],
        "QC": checks
    }
    save(TABLES / f"{TASK}_design_freeze_v1.json", freeze)
    note("DESIGN FROZEN; no execution dispatched or started; science inputs and STATUS unchanged. STOP.")
    artifacts = [TASKBOOK, SPEC, Path(__file__), LOG, TABLES / f"{TASK}_design_freeze_v1.json", TABLES / f"{TASK}_design_input_manifest_v1.csv", TABLES / f"{TASK}_design_QC_v1.csv"]
    artifacts += [p for p in WORK.iterdir() if p.is_file()]
    savecsv(TABLES / f"{TASK}_design_output_manifest_v1.csv", [record(p) for p in artifacts])
    print(json.dumps({"taskbook_sha256": sha(TASKBOOK), "spec_sha256": sha(SPEC), "freeze_sha256": sha(TABLES / f"{TASK}_design_freeze_v1.json"), "checks_passed": len(checks), "analysis_started": False}))

if __name__ == "__main__":
    assert len(sys.argv) == 2 and sys.argv[1] in ("prepare", "seal")
    {"prepare": prepare, "seal": seal}[sys.argv[1]]()
