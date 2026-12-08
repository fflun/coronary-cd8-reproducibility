"""Promote hash-verified science outputs; preserve local administrative reports."""
from pathlib import Path
import hashlib,json,shutil
n=Path(__file__).resolve().parents[2]/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
e=n/"remote_export/IDENTITY_LOCAL_SCIENCE_COLLECTION_01"
manifest=json.loads((e/"REMOTE_EXPORT_MANIFEST.json").read_text())
selected=[]
for item in manifest["files"]:
 rel=item["path"];p=e/rel;assert hashlib.sha256(p.read_bytes()).hexdigest()==item["sha256"]
 # Authoritative science tables, immutable stage receipts, and reference metadata.
 if not (rel.startswith(("tables/","preflight/")) or
         rel.startswith("sources/MONACO_") or
         rel in ["receipts/ENVIRONMENT_REFERENCE_PASS.json","receipts/RNA_IDENTITY_COMPLETE.json",
                 "receipts/TCR_COMPLETE.json","receipts/PIPELINE_LOCAL_COMPLETE.json"] or
         rel.startswith(("receipts/IDENTITY_RNA_01","receipts/IDENTITY_TCR_01",
                         "receipts/IDENTITY_REFERENCE_VALIDATE_01","receipts/IDENTITY_PIPELINE_LOCAL_01",
                         "logs/IDENTITY_RNA_01","logs/IDENTITY_TCR_01","logs/IDENTITY_REFERENCE_VALIDATE_01",
                         "logs/IDENTITY_PIPELINE_LOCAL_01"))):continue
 dst=n/rel;dst.parent.mkdir(parents=True,exist_ok=True)
 if dst.exists():assert dst.read_bytes()==p.read_bytes(),rel
 else:shutil.copy2(p,dst)
 selected.append(item)
(n/"receipts/SCIENCE_OUTPUT_PROMOTION.json").write_text(json.dumps({"status":"PASS","files":selected},indent=2))
print(json.dumps({"status":"PASS","promoted_or_matched":len(selected)}))
