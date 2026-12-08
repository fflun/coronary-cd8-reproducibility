from pathlib import Path
import hashlib,json,datetime
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1")
assert json.loads((r/"receipts/FINAL_STAGE.json").read_text())["status"]=="PASS"
records=[]
for folder in ["objects","inputs","code","sources"]:
    for p in sorted((r/folder).rglob("*")):
        if not p.is_file() or p.is_symlink() or p.name.endswith(".body.tsv"):continue
        h=hashlib.sha256()
        with p.open("rb") as f:
            for b in iter(lambda:f.read(8*1024**2),b""):h.update(b)
        records.append({"path":str(p.relative_to(r)),"bytes":p.stat().st_size,"sha256":h.hexdigest()})
old=r.parent/"HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01/runs/AZ_AT3_CR501_REF710/outs"
expected={"filtered_contig_annotations.csv":"4142c4b64c7812056c30d82ed01733ab7daa150d7081e845c998c41c70d3b134",
          "all_contig_annotations.csv":"0e512051b1f64b726efdaab107504762d7f8b15c89e3ba55451b6f71e72b52c9",
          "metrics_summary.csv":"c4471b750aed789d679e3474556f98b2aaa467712e6a09b6a86a330e92216b56"}
frozen=[]
for name,sha in expected.items():
    actual=hashlib.sha256((old/name).read_bytes()).hexdigest()
    frozen.append({"file":name,"expected":sha,"actual":actual,"pass":actual==sha})
assert all(x["pass"] for x in frozen)
out={"status":"PASS","time":datetime.datetime.now(datetime.timezone.utc).isoformat(),
     "remote_root":str(r),"files":records,"native_VDJ_frozen_check":frozen}
(r/"receipts/REMOTE_ARTIFACT_MANIFEST.json").write_text(json.dumps(out,indent=2))
# Mark superseded progress receipts complete; the snapshots from collection retain their original bytes.
for name in ["EXTRACTION_PROGRESS","T_SUBSET_STAGE","CD8_SUBSET_STAGE"]:
    p=r/"receipts"/(name+".json")
    oldbytes=p.read_bytes();backup=p.with_name(name+".progress_snapshot.json")
    if not backup.exists():backup.write_bytes(oldbytes)
    d=json.loads(oldbytes);d["status"]="COMPLETE";d["superseded_by"]="FINAL_STAGE.json"
    p.write_text(json.dumps(d,indent=2))
print(json.dumps({"status":"PASS","artifacts":len(records),"bytes":sum(x["bytes"] for x in records),
                  "native_VDJ_frozen_check":frozen,
                  "summary":json.loads((r/"receipts/FINAL_COMPLETE.json").read_text())}))
