"""Mechanical, allowlisted code packaging. Reads source; writes this archive only.
No scientific entry, object, network client or Git command is executed.
"""
from pathlib import Path
import argparse, csv, difflib, hashlib, json, re

ARCHIVE = Path(__file__).resolve().parents[1]
EXTRA = [
 "scripts/four_dataset/load_131778.R", "scripts/four_dataset/load_198750.R",
 "scripts/four_dataset/load_184073b.R", "scripts/four_dataset/subset_198750.R",
 "scripts/revision_v4/09_fix_keep.R", "scripts/revision_v6/00_lib.R", "scripts/audit/freeze_cd8_entry_reviewed_v1.R",
 "scripts/atlas/HUMAN_REFERENCE18_ADT_DESCRIBE_01_executor_v1.py",
 "scripts/atlas/HUMAN_REFERENCE18_ADT_COVERAGE_01_executor_v1.py",
 "scripts/atlas/HUMAN_REFERENCE18_DISTRIBUTION_01_executor_v3.py",
 "scripts/governance/HUMAN_REFERENCE6_DESCRIBE_01_executor_v1.py",
 "scripts/governance/HUMAN_CLINICAL_CROSSWALK_02_executor_v1.py",
 "scripts/governance/CD8_STATE_COMPARABILITY_01_executor_v1.py",
 "scripts/governance/CD8_STATE_COMPARABILITY_01_finalize_v2.py",
 "scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_required_v1.json",
 "scripts/audit/CORONARY-CD8-END-TO-END-AUDIT-01/seurat_graph_name_fixture.R"
]
MACHINE = re.compile(r"(?:[A-Za-z]:[\\/]+Users[\\/]+[^/\\\s'\"<>]+|/home/(?:data/)?[^/\s'\"<>]+)")
CLINICAL = re.compile(r"\b(?:P[1-9][0-9]*(?:RCA|RCAD|LCA)?|(?i:patient)[ _-]?[1-9][0-9]*|VT?10[0-9]{2}|D[0-9]{2}-[0-9]{2}-[0-9]{2})\b")
CONNECTION = re.compile(r"(?:\bparamiko\b|\[\s*['\"]ssh['\"]|ssh\.exe|ssh\s+-|urllib\.request|urlopen\(|requests\.(?:get|post)\()", re.I)

def sha(b): return hashlib.sha256(b).hexdigest()
def write_csv(name, items, fields):
    with (ARCHIVE/name).open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(items)

def main():
    p=argparse.ArgumentParser();p.add_argument("--source",type=Path,required=True);args=p.parse_args()
    source=args.source.resolve()
    specification=json.loads((source/"reports/audits/CORONARY-CD8-END-TO-END-AUDIT-01/working/code_findings.json").read_text(encoding="utf-8"))
    for d in ("analysis","tools","tests","config","environment","provenance","docs"):(ARCHIVE/d).mkdir(exist_ok=True)
    candidates={x["path"]:x for x in specification["code_whitelist"]}
    for x in EXTRA:candidates.setdefault(x,{"path":x,"role":"additional actual upstream/downstream source; see run order","scientific_version":"historical source","dependencies":[]})
    included=[];excluded=[];diffs=[]
    for relative,meta in candidates.items():
        path=source/relative
        if not path.is_file():excluded.append({"source_path":relative,"reason":"SOURCE_NOT_LOCATED"});continue
        raw=path.read_bytes();text=raw.decode("utf-8-sig")
        reason=""
        if CONNECTION.search(text):reason="CONTAINS_CONNECTION_CODE_OR_SERVER_IDENTITY"
        elif CLINICAL.search(text):reason="CONTAINS_LITERAL_PATIENT_OR_CLINICAL_RELATIONSHIP; whole source excluded, no silent logic edits"
        if reason:excluded.append({"source_path":relative,"reason":reason});continue
        cleaned=MACHINE.sub("__MACHINE_ROOT_TO_CONFIGURE__",text)
        # Remaining non-credential server host literals are not needed in a scientific source.
        if re.search(r"\b[A-Za-z0-9-]+-server\b",cleaned,re.I):
            excluded.append({"source_path":relative,"reason":"CONTAINS_SERVER_HOST_ASSERTION"});continue
        destination=(ARCHIVE/"tests/seurat_graph_name_fixture.R") if relative.endswith("CORONARY-CD8-END-TO-END-AUDIT-01/seurat_graph_name_fixture.R") else ARCHIVE/"analysis"/relative
        destination.parent.mkdir(parents=True,exist_ok=True)
        encoded=cleaned.encode("utf-8");destination.write_bytes(encoded)
        changed=raw!=encoded
        safe_before=MACHINE.sub("<ORIGINAL_MACHINE_ROOT_REDACTED>",text)
        if changed:
            diffs.extend(difflib.unified_diff(safe_before.splitlines(True),cleaned.splitlines(True),fromfile="original_redacted/"+relative,tofile="analysis/"+relative))
        included.append({"source_path":relative,"archive_path":destination.relative_to(ARCHIVE).as_posix(),"source_sha256":sha(raw),"archive_sha256":sha(encoded),"source_bytes":len(raw),"archive_bytes":len(encoded),"packaging_only_changed":str(changed).lower(),"role":meta.get("role",""),"scientific_version":meta.get("scientific_version","historical"),"dependencies":";".join(meta.get("dependencies",[]))})
    write_csv("provenance/code_manifest.csv",included,list(included[0]))
    write_csv("provenance/excluded_sources.csv",excluded,["source_path","reason"])
    (ARCHIVE/"provenance/packaging.diff").write_text("# Original machine-path literals are intentionally masked; no secret-bearing before-lines are preserved.\n"+"".join(diffs),encoding="utf-8")
    versions=[]
    for scope in ("human_mapping","human_biology_summary"):
        for package,version in specification["confirmed_environment"][scope].items():
            versions.append({"scope":scope,"software":package,"observed_version":version,"evidence":"historical saved session / implementation lock; not reinstalled here"})
    write_csv("environment/verified_versions.csv",versions,list(versions[0]))
    receipt={"included_code_or_config":len(included),"excluded_sources":len(excluded),"scientific_logic_changes":0,"source_objects_read":0,"network_calls":0,"full_end_to_end_rerun":"NOT_VERIFIED","included_paths":[x["archive_path"] for x in included],"excluded_paths":[x["source_path"] for x in excluded]}
    (ARCHIVE/"provenance/packaging_receipt.json").write_text(json.dumps(receipt,indent=2),encoding="utf-8")
    print(json.dumps({k:v for k,v in receipt.items() if not k.endswith("paths")},indent=2))

if __name__=="__main__": main()
