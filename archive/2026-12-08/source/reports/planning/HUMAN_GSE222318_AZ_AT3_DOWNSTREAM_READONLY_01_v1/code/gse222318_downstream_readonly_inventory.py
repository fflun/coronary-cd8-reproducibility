"""Local-only inventory: existing records and table schemas, no expression analysis."""
from pathlib import Path
import csv, gzip, hashlib, json, os, re
from datetime import datetime, timezone
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/"reports/planning/HUMAN_GSE222318_AZ_AT3_DOWNSTREAM_READONLY_01_v1"
RUN = ROOT/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01"
META = ROOT/"exploratory/HUMAN_CD8_LARGE_ARTERY_EXPLORATORY_01_v1/sources/GSE222318_Cell_metadata.csv.gz"
if OUT.exists():
    assert not any(OUT.iterdir()), "Preserve existing inventory outputs"
else:
    OUT.mkdir()
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(name, data):
    (OUT/name).write_text(json.dumps(data, ensure_ascii=False, indent=2)+"\n",encoding="utf-8")
matched=[]
scanned=0
objects=[]
skip={"logs","software",".git",".codex",".agents",".aws","node_modules","site-packages",
      "quality_audit_01","quality_boundary_02","remote_export","upload_20261018"}
search_roots=[
    "reports/planning/HUMAN_GSE222318_RNA_TCR_REBUILD_FEASIBILITY_01_v1",
    "reports/audit/AUTHOR_EMAIL_FINAL_REVIEW_20261018",
    "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1",
    "results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1",
    "exploratory/HUMAN_CD8_LARGE_ARTERY_EXPLORATORY_01_v1",
    "scripts/governance",
]
for sub in search_roots:
    for folder, dirs, files in os.walk(ROOT/sub):
        dirs[:]=[d for d in dirs if d not in skip and Path(folder)/d != OUT]
        for name in files:
            p=Path(folder)/name
            rel=str(p.relative_to(ROOT))
            if p.suffix.lower() in (".rds",".h5ad",".h5seurat") and re.search(r"222318|AZ.?AT3",rel,re.I):
                objects.append({"path":rel,"bytes":p.stat().st_size})
            if p.suffix.lower() not in {".md",".r",".py",".json",".csv",".txt"} or p.stat().st_size>1500000:
                continue
            if ".before" in name or "snapshot" in name.lower(): continue
            text=p.read_text(encoding="utf-8-sig",errors="replace")
            scanned+=1
            if not re.search(r"GSE222318|37992083|ehad534|AZ[-_]AT3",text,re.I):continue
            lines=text.splitlines()
            evidence=[]
            for i,line in enumerate(lines):
                if re.search(r"ehad534|37992083|github\.com|study_author_code|scirpy|screpertoire",line,re.I):
                    evidence.append({"line":i+1,"text":line[:2200]})
            matched.append({"path":rel,"sha256":sha(p),"evidence":evidence})
dump("LOCAL_SEARCH_RECEIPT.json",{
    "time":datetime.now(timezone.utc).isoformat(),"scope":search_roots,
    "excluded_directories":sorted(skip),"text_file_limit_bytes":1500000,
    "text_files_scanned":scanned,"matching_files":matched,"named_rna_analysis_objects":objects,
    "interpretation":"Bounded local inventory, not proof of global absence; unrelated repository URLs in mixed-cohort documents are not selected author code.",
    "network_calls":0,"ssh_calls":0,"expression_values_loaded":False,"new_scientific_analysis":False,
    "technical_repair":"Initial broad local text inventory was interrupted before writing outputs; narrowed to identified cohort records and governance scripts. rg unavailable; console Unicode print fixed with ensure_ascii. No scientific computation."})
paper=None
pub=ROOT/"results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/linked_pubmed_0.xml"
for a in ET.parse(pub).getroot().findall("PubmedArticle"):
    if a.findtext("./MedlineCitation/PMID")=="37992083":
        paper={"pmid":"37992083","title":a.findtext("./MedlineCitation/Article/ArticleTitle"),
               "journal":a.findtext("./MedlineCitation/Article/Journal/Title"),
               "journal_date":ET.tostring(a.find("./MedlineCitation/Article/Journal/JournalIssue/PubDate"),encoding="unicode"),
               "ids":[dict(x.attrib,text=x.text) for x in a.findall(".//ArticleId")],
               "local_source":str(pub.relative_to(ROOT)),"source_sha256":sha(pub),
               "online_revalidation_this_task":False}
dump("CACHED_PAPER_RECORD.json",paper)
schemas=[]
with gzip.open(META,"rt",encoding="utf-8-sig",newline="") as h:
    reader=csv.DictReader(h); cols=reader.fieldnames
    total=0; sample=0; values={k:set() for k in ["Sex","Group1","Group2","Position"]}
    for row in reader:
        total+=1
        if row["orig.ident"]=="AZ-AT3":
            sample+=1
            for k in values:values[k].add(row[k])
dump("METADATA_SCHEMA_RECEIPT.json",{"path":str(META.relative_to(ROOT)),"sha256":sha(META),
     "columns":cols,"rows":total,"AZ_AT3_rows":sample,"AZ_AT3_values":{k:sorted(v) for k,v in values.items()},
     "celltype_or_CD8_fields_present":False,"new_qc_filter":False})
paths=[
    ("rna_column_bridge",RUN/"inputs/AZ_AT3_RNA_COLUMN_BRIDGE.csv"),
    ("rna_tcr_bridge",RUN/"remote_export/tables/AZ_AT3_RNA_TCR_TECHNICAL_BRIDGE.csv"),
    ("filtered_contigs",RUN/"remote_export/runs/AZ_AT3_CR501_REF710/outs/filtered_contig_annotations.csv"),
    ("all_contigs",RUN/"remote_export/runs/AZ_AT3_CR501_REF710/outs/all_contig_annotations.csv"),
    ("clonotypes_native",RUN/"remote_export/runs/AZ_AT3_CR501_REF710/outs/clonotypes.csv"),
    ("airr_native",RUN/"remote_export/runs/AZ_AT3_CR501_REF710/outs/airr_rearrangement.tsv")]
for role,p in paths:
    with p.open(encoding="utf-8-sig",newline="") as h:
        header=next(csv.reader(h,delimiter="\t" if p.suffix==".tsv" else ","))
    schemas.append({"role":role,"path":str(p.relative_to(ROOT)),"bytes":p.stat().st_size,"sha256":sha(p),"columns":header})
dump("EXISTING_TABLE_SCHEMAS.json",schemas)
frozen=json.loads((RUN/"quality_audit_01/FROZEN_OUTPUT_VERIFICATION.json").read_text(encoding="utf-8"))
assert all(sha(ROOT/x["path"])==x["sha256"] for x in frozen["files"])
dump("FROZEN_OUTPUT_CHECK.json",{"status":"PASS","files_checked":len(frozen["files"]),"source":"quality_audit_01/FROZEN_OUTPUT_VERIFICATION.json"})
scripts=[
 ("metadata_barcode_adapter","scripts/governance/gse222318_pilot_metadata_bridge.py","Existing project adapter; terminal _2 only, preserve -1","Reuse mapping only; do not rerun completed preparation"),
 ("RNA_column_adapter","scripts/governance/gse222318_ref710_prepare_inputs.py","Existing project download/header adapter; no expression model","Reuse header-to-column mapping; do not rerun downloads"),
 ("VDJ_and_bridge","scripts/governance/gse222318_ref710_vdj_worker.py","Existing project wrapper around official Cell Ranger5.0.1; technical bridge logic","Reuse completed outputs and mapping; whole script starts VDJ and must not be used as a downstream entry"),
 ("metadata_and_run_inventory","scripts/governance/HUMAN_GSE222318_REBUILD_FEASIBILITY_01_inventory.py","Existing project metadata/run parser","Reuse validated sample identities only")]
with (OUT/"EXISTING_CODE_REUSE.csv").open("w",encoding="utf-8-sig",newline="") as h:
    writer=csv.writer(h);writer.writerow(["component","path","sha256","provenance","reuse_boundary"])
    for role,path,source,boundary in scripts:writer.writerow([role,path,sha(ROOT/path),source,boundary])
dump("PREPARATION_STATUS.json",{"status":"LOCAL_READONLY_PREPARATION_COMPLETE_AWAITING_REFERENCE_CLARIFICATION",
    "author_repository_verified":False,"author_repository_commit":None,"author_code_license":None,
    "RNA_CD8_annotation":"NOT_FOUND_IN_INSPECTED_LOCAL_RECORDS","downstream_state_clone_results":"NOT_FOUND_IN_INSPECTED_LOCAL_RECORDS",
    "existing_native_clonotype_output":True,"network_calls":0,"ssh_calls":0,"installations":0,
    "new_scientific_runs":0,"large_expression_matrix_read":False})
print(json.dumps({"scanned_text_files":scanned,"matched_files":len(matched),"named_RNA_objects":len(objects),
                  "table_schemas":len(schemas),"frozen_files_checked":len(frozen["files"]),
                  "paper":paper["title"] if paper else None}))
