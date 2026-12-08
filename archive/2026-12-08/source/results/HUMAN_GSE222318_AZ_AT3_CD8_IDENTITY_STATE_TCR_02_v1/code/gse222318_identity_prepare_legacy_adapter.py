from pathlib import Path
import difflib,hashlib,json
p=Path(__file__).resolve().parent
s=(p/"gse222318_identity_poll_brief.py").read_text()
s=s.replace("['REFERENCE_CACHE_RETRY.json'","['LEGACY_REFERENCE_PASS.json','LEGACY_REFERENCE_STOP.json','IDENTITY_LEGACY_REFERENCE_01_EXIT.json','PIPELINE_LEGACY_COMPLETE.json','PIPELINE_LEGACY_STOP.json','REFERENCE_CACHE_RETRY.json'")
s=s.replace("print(json.dumps(o))","""q=r/'experimenthub_monaco_cache'
if q.exists():o['legacy_cache']=[{'file':p.name,'bytes':p.stat().st_size,'seconds_since_write':round(time.time()-p.stat().st_mtime,1)} for p in q.rglob('*') if p.is_file()]
print(json.dumps(o))""")
(p/"gse222318_identity_poll_legacy.py").write_text(s)
old=(p/"gse222318_identity_rna.R").read_text()
target='ref<-readRDS("sources/MONACO_IMMUNE_2024_02_26.rds")'
replacement='ref<-readRDS(fromJSON("receipts/ENVIRONMENT_REFERENCE_PASS.json")$reference_path)'
assert old.count(target)==1
new=old.replace(target,replacement)
(p/"gse222318_identity_rna_legacy.R").write_text(new)
n=p.parents[1]/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
diff="".join(difflib.unified_diff(old.splitlines(True),new.splitlines(True),fromfile="gse222318_identity_rna.R",tofile="gse222318_identity_rna_legacy.R"))
(n/"reports/LEGACY_RNA_ADAPTER.diff").write_text(diff)
(n/"receipts/LEGACY_ADAPTER_PREPARATION.json").write_text(json.dumps({
 "change":"one reference readRDS path line only; all identity/scoring/model settings unchanged",
 "old_sha256":hashlib.sha256(old.encode()).hexdigest(),"new_sha256":hashlib.sha256(new.encode()).hexdigest(),
 "scientific_run_started":False,"initial_shell_parse_failure":"PowerShell quoting parse error before execution; fixed with file-based Python, no remote effect"
},indent=2))
print(diff)
