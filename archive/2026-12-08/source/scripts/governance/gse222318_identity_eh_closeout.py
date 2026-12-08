from pathlib import Path
import hashlib,json,datetime,shutil
root=Path(__file__).resolve().parents[2]
n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
v=root/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1"
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
old=json.loads((n/"receipts/V1_PRESERVATION_BEFORE.json").read_text())
changed=[k for k,h in old.items() if not(v/k).exists() or sha(v/k)!=h]
assert not changed,changed
assert sha(n/"ANALYSIS_CONFIG_FROZEN.json")=="1134d77c680f93a85538dd7dc0658a82c83e07cf24a0de46f6935a4bc3754f74"
prepared=[]
for p in (root/"scripts/governance").glob("gse222318_identity_*"):
    if p.suffix not in {".py",".R"}:continue
    q=n/"code"/p.name
    if q.exists():assert q.read_bytes()==p.read_bytes(),f"Existing prepared code mismatch: {p.name}"
    else:shutil.copyfile(p,q)
    prepared.append({"path":str(q.relative_to(n)),"sha256":sha(q)})
prefix=(n/"reports/EH_FINAL_STATUS.md").read_bytes()
for name in ["PROJECT_CURRENT.md","STATUS.md"]:
    p=root/name;snap=n/"receipts"/(name+".before_EH_final")
    assert not snap.exists()
    shutil.copyfile(p,snap);p.write_bytes(prefix+b"\n"+p.read_bytes())
record={"status":"REFERENCE_TRANSFER_BLOCKED_AFTER_SOLE_RECOVERY","time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat(),
 "independent_evidence_tables":9,"official_legacy_source_verified":True,"complete_EH_index_bytes":10372096,
 "complete_Monaco_reference":False,"scientific_models_started":False,"all_registered_processes_ended":True,
 "recovery_HTTP_status":206,"expected_transport_bytes":24607995,"actual_partial_bytes":5087984,
 "retry_budget_remaining":0,"v1_preserved_files":len(old),"v1_changed_files":changed,"frozen_config_unchanged":True,
 "server_collection_verified_files":79,"prepared_code":prepared}
(n/"receipts/EH_FINAL_CLOSEOUT.json").write_text(json.dumps(record,indent=2),encoding="utf-8")
files=[{"path":str(p.relative_to(n)),"bytes":p.stat().st_size,"sha256":sha(p)}
       for p in n.rglob("*") if p.is_file() and p.name!="DELIVERY_MANIFEST_EH_STOP.json"]
(n/"DELIVERY_MANIFEST_EH_STOP.json").write_text(json.dumps({"status":record["status"],"files":files},indent=2),encoding="utf-8")
print(json.dumps({"status":record["status"],"manifest_files":len(files),"v1_preserved":len(old),"prepared_scripts":len(prepared)}))
