"""Publish verified export correction and validate actual 200-iteration summaries."""
from pathlib import Path
import json,hashlib,shutil,datetime
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parents[2]
n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
e=n/"remote_export/IDENTITY_LOCAL_FINAL_COLLECTION_01"
manifest=json.loads((e/"REMOTE_EXPORT_MANIFEST.json").read_text())
for it in manifest["files"]:
 p=e/it["path"];assert hashlib.sha256(p.read_bytes()).hexdigest()==it["sha256"]
 if it["path"].startswith("export_correction_01/"):
  dst=n/it["path"];dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dst)
for rel in ["tables/SHARING_VS_CLONE_SIZE_NULL.csv","tables/SHARING_PERMUTATIONS.csv"]:
 src=e/rel;dst=n/rel;snapshot=n/"export_correction_01/original_tables"/Path(rel).name
 assert dst.read_bytes() in [snapshot.read_bytes(),src.read_bytes()]
 shutil.copy2(src,dst)
for rel in ["tables/PERMUTATION_EXPORT_DIAGNOSTICS.csv","receipts/PERMUTATION_EXPORT_CORRECTION.json",
            "receipts/REMOTE_ARTIFACT_MANIFEST.json","receipts/IDENTITY_PERMUTATION_EXPORT_FIX_01_STARTED.json",
            "receipts/IDENTITY_PERMUTATION_EXPORT_FIX_01_EXIT.json","logs/IDENTITY_PERMUTATION_EXPORT_FIX_01.stdout",
            "logs/IDENTITY_PERMUTATION_EXPORT_FIX_01.stderr"]:
 shutil.copy2(e/rel,n/rel)
base=json.loads((n/"receipts/LOCAL_QA.json").read_text());checks=base["checks"]
def check(name,value):checks.append({"check":name,"pass":bool(value)})
t=n/"tables";p=pd.read_csv(t/"SHARING_PERMUTATIONS.csv");s=pd.read_csv(t/"SHARING_VS_CLONE_SIZE_NULL.csv")
for row in s.itertuples():
 a=p[(p.set==row.set)&(p.stateA==row.stateA)&(p.stateB==row.stateB)]
 check(row.set+"_"+row.stateA+"_"+row.stateB+"_200_complete_iterations",len(a)==200 and set(a.iteration)==set(range(1,201)))
 check(row.set+"_"+row.stateA+"_"+row.stateB+"_summary_matches_raw_permutations",
       np.allclose([a.shared.mean(),a.shared.quantile(.025),a.shared.quantile(.975)],
                   [row.null_mean,row.null_q025,row.null_q975],rtol=1e-12))
d=pd.read_csv(t/"PERMUTATION_EXPORT_DIAGNOSTICS.csv")
check("four_sets_200_distinct_clone_assignments",len(d)==4 and d.unique_permuted_clone_assignments.eq(200).all())
check("export_matrices_keep_iteration_rows",(d.matrix_rows.eq(200)&d.matrix_columns.eq(d.pairs)).all())
c=json.loads((n/"receipts/PERMUTATION_EXPORT_CORRECTION.json").read_text())
check("official_models_unchanged_by_export_fix",all(x["unchanged"] and x["md5_before"]==x["md5_after"] for x in c["saved_objects"].values()))
check("frozen_science_config_unchanged",hashlib.sha256((n/"ANALYSIS_CONFIG_FROZEN.json").read_bytes()).hexdigest()=="1134d77c680f93a85538dd7dc0658a82c83e07cf24a0de46f6935a4bc3754f74")
r=json.loads((n/"receipts/RNA_IDENTITY_COMPLETE.json").read_text())
check("RNA_frozen_table_md5",hashlib.md5((t/"RNA_IDENTITY_STATE_FROZEN.csv").read_bytes()).hexdigest()==r["RNA_table_md5"])
z=pd.read_csv(t/"IDENTITY_STATE_TCR_JOIN.csv")
check("candidate_stop_obeyed",z.stemlike_operational_candidate.sum()==15 and (z.stemlike_operational_candidate & z.paired).sum()==12 and
      "strict_candidate_states" not in set(pd.read_csv(t/"SET_SUMMARY.csv").set))
check("balanced_sampling_has_100_replicates",pd.read_csv(t/"BALANCED_SAMPLING.csv").groupby(["set","stateA","stateB"]).iteration.nunique().eq(100).all())
old=json.loads((n/"receipts/V1_PRESERVATION_BEFORE.json").read_text());v1=n.parent/"HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1"
changes=[rel for rel,h in old.items() if not (v1/rel).is_file() or hashlib.sha256((v1/rel).read_bytes()).hexdigest()!=h]
check("final_v1_267_unchanged",len(old)==267 and not changes)
rec={"status":"PASS" if all(x["pass"]for x in checks)else"FAIL","time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat(),"checks":checks,"old_changes":changes}
(n/"receipts/FINAL_QA.json").write_text(json.dumps(rec,indent=2))
print(json.dumps({"status":rec["status"],"checks":len(checks),"failures":[x for x in checks if not x["pass"]]}))
print(s[["set","shared","null_mean","null_q025","null_q975"]].to_string(index=False))
assert rec["status"]=="PASS"
