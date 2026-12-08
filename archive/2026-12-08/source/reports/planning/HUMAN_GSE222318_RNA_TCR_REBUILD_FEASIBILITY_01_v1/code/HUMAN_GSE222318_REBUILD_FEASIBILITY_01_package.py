"""Offline feasibility packaging and provenance checks; no scientific compute."""
from pathlib import Path
import ast
import csv
import hashlib
import json
import re
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "reports/planning/HUMAN_GSE222318_RNA_TCR_REBUILD_FEASIBILITY_01_v1"
def read(name):
    return list(csv.DictReader((OUT / "tables" / name).open(encoding="utf-8-sig")))
def write(name, rows):
    with (OUT / "tables" / name).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

checks = []
def check(name, condition):
    checks.append(dict(check=name, passed=bool(condition)))
    assert condition, name
files = read("FASTQ_FILE_MANIFEST.csv")
access = []
for row in files:
    name = row["run"] + "_" + row["url"].split("_")[-1].split(".")[0] + "_HEAD.json"
    receipt = json.loads((OUT / "receipts" / name).read_text())
    length = receipt.get("headers", {}).get("Content-Length", "")
    ok = receipt["status"] == "SUCCESS" and receipt["http_status"] == 200 and int(length) == int(row["bytes"])
    check("HEAD and length " + row["url"], ok)
    check("publisher MD5 syntax " + row["url"], re.fullmatch("[0-9a-f]{32}", row["publisher_md5"]) is not None)
    access.append(dict(run=row["run"], modality=row["modality"], url=row["url"],
                       status=receipt["http_status"], declared_bytes=row["bytes"],
                       head_bytes=length, size_matches=ok, content_downloaded=False,
                       content_md5_verified=False, receipt="receipts/" + name))
receipt = json.loads((OUT / "receipts/geo_matrix_HEAD.json").read_text())
check("RNA matrix public HEAD", receipt["http_status"] == 200 and int(receipt["headers"]["Content-Length"]) == 257796927)
access.append(dict(run="GSE222318", modality="processed_RNA_raw_counts",
                   url=receipt["url"], status=200, declared_bytes=257796927,
                   head_bytes=257796927, size_matches=True, content_downloaded=False,
                   content_md5_verified=False, receipt="receipts/geo_matrix_HEAD.json"))
write("ACCESS_CHECKS.csv", access)
sources = [
    dict(component="metadata_request_log_hash", source="exploratory/HUMAN_CD8_LARGE_ARTERY_EXPLORATORY_01_v1/code/artery_exploratory01_metadata.py",
         use="Pattern adapted in new fetch script; original unchanged", changes="ENA/SRA/HEAD support;4 MB GET limit;GET data-body ban;header allowlist;no automatic retry",
         core_method_changed="No biological method", status="USED_THIS_TASK", license="Existing project code; no external author code copied"),
    dict(component="RNA_TCR_key_checks", source="results/MA_ID_TCR_B1_v1/run02/scripts/MA_ID_TCR_B1_ir1_checks_v1.py",
         use="Future duplicate/header/record-width/exact-key validation pattern only", changes="Use sample+barcode and author suffix map; new human task fields; do not carry mouse target lists or source-group definitions",
         core_method_changed="No receptor algorithm planned", status="REVIEWED_NOT_EXECUTED", license="Existing project code"),
    dict(component="TCR_input_guard", source="results/MA_ID_TCR_INPUT_01_v1/run01/scripts/MA_ID_TCR_INPUT_01_executor_v1.py",
         use="Future explicit field manifest and source provenance pattern", changes="Old task-specific restricted field whitelist not transferable; human chain/CDR3/quality fields require new frozen scope",
         core_method_changed="No scientific reuse claimed", status="REVIEWED_NOT_EXECUTED", license="Existing project code"),
    dict(component="cellranger_core", source="https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/running-pipelines/cr-5p-vdj",
         use="Official vdj; count only conditional fallback", changes="FASTQ path/name aliases and resources; no manual trimming or assembly rewrite",
         core_method_changed="No; proposed author-reported 5.0.0 must be preflighted", status="PLAN_NOT_INSTALLED_OR_RUN", license="Official package terms and version/source must be checked before installation"),
    dict(component="study_author_code", source="https://doi.org/10.1093/eurheartj/ehad534",
         use="No verified repository acquired", changes="None", core_method_changed="None",
         status="UNVERIFIED_FULLTEXT_UNAVAILABLE", license="Unknown; no code copied"),
    dict(component="paired_edgeR_fgsea", source="Existing frozen project analyses",
         use="Not part of technical reconstruction", changes="None; no biological model", core_method_changed="None",
         status="NOT_RUN_NOT_AUTHORIZED", license="Existing project code"),
]
write("METHOD_REUSE_AND_CHANGES.csv", sources)
write("PILOT_RESOURCE_ESTIMATES.csv", [
    dict(path="A_preferred_VDJ_plus_public_RNA", sample="AZ-AT3", gex_run="NOT_REBUILT",
         tcr_run="SRR22999300", payload_bytes=3870897697+257796927,
         cpu_cores="8-16", workers=1, node_RAM_GB=64, process_RAM_GB="48-56",
         SSD_free_GB="200-300 estimate; exact version preflight required", wall_hours="2-8 VDJ + 0.5-2 matrix/key checks; download excluded",
         reference="Human TR VDJ exact name/version/SHA unresolved", status="ESTIMATE_NOT_BENCHMARK_NOT_RUN"),
    dict(path="B_conditional_GEX_and_VDJ", sample="AZ-AT3", gex_run="SRR22999299",
         tcr_run="SRR22999300", payload_bytes=32013160640,
         cpu_cores="16", workers=1, node_RAM_GB=128, process_RAM_GB="96",
         SSD_free_GB="1000-1500 conservative planning", wall_hours="12-48 GEX + 2-8 VDJ; serial; download excluded",
         reference="GRCh38 exact GEX/TR builds unresolved", status="TARGETED_REVISION_REQUIRED_NOT_RUN"),
])
for item in json.loads((OUT / "receipts/INPUT_PROTECTION.json").read_text()):
    check("protected input " + item["path"], sha(ROOT/item["path"]) == item["sha256"])
scripts = sorted((ROOT / "scripts/governance").glob("HUMAN_GSE222318_REBUILD_FEASIBILITY_01_*.py"))
for p in scripts:
    ast.parse(p.read_text(encoding="utf-8-sig"))
    shutil.copyfile(p, OUT/"code"/p.name)
    check("source copy " + p.name, sha(p) == sha(OUT/"code"/p.name))
pairs = read("SAMPLE_PAIRS.csv")
runs = read("RUN_INVENTORY.csv")
check("14 pairs 28 runs 56 files", len(pairs)==14 and len(runs)==28 and len(files)==56)
check("all SRA public", all(r["public"]=="true" for r in runs))
check("all chemistry protocols declared v2", all(r["chemistry_protocol_confirmed"]=="True" for r in runs))
check("GEX28+150 TCR150+150", all(r["read1_length"]==("28" if r["modality"]=="GEX" else "150") and r["read2_length"]=="150" for r in runs))
check("all read length SD zero", all(r["read1_sd"]=="0" and r["read2_sd"]=="0" for r in runs))
check("all ENA total bytes", sum(int(r["bytes"]) for r in files)==447991212622)
for p in OUT.glob("*.md"):
    for target in re.findall(r"\]\(([^)]+)\)", p.read_text(encoding="utf-8")):
        if "://" in target:
            continue
        if target.endswith("FINAL_VALIDATION.json"):
            continue
        check("local link " + p.name + " " + target, (p.parent/target).exists())
write("VALIDATION_CHECKS.csv", checks)
result = dict(status="METADATA_FEASIBILITY_COMPLETE_CONDITIONAL_TECHNICAL_PILOT",
              checks=len(checks), failed=0, public_head_ok=57, fastq_files=56,
              downloaded_FASTQ_BAM_RNA_matrix=0, cellranger_runs=0,
              installs=0, fees=0, scientific_models=0, source_inputs_unchanged=4,
              runtime_python=sys.version.split()[0], active_processes=0,
              mainline_EF_scientific_results_changed=False,
              pending=["exact same-cell overlap","matrix schema/count/feature validation",
                       "author final CD8 annotations","Cell Ranger5.0.0 and reference preflight"],
              remaining_access_limits=["publisher full text unavailable","historical Cell Ranger5.0 requirements not retrieved"],
              automatic_approval_rejection=False)
(OUT/"receipts/FINAL_VALIDATION.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
manifest = [dict(path=str(p.relative_to(OUT)), bytes=p.stat().st_size, sha256=sha(p))
            for p in sorted(OUT.rglob("*")) if p.is_file() and p.name!="DELIVERY_MANIFEST.csv"]
with (OUT/"DELIVERY_MANIFEST.csv").open("w",encoding="utf-8-sig",newline="") as f:
    w=csv.DictWriter(f,fieldnames=["path","bytes","sha256"]);w.writeheader();w.writerows(manifest)
print(json.dumps(result))
print("Manifest files:",len(manifest))
