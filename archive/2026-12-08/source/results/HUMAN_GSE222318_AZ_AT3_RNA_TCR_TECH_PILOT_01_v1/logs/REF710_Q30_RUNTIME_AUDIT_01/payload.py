"""Read immutable stage metrics, arguments and shipped source layout for Q30 audit."""
from pathlib import Path
import os,json,hashlib,datetime
root=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1")
run=root/"run_ref710_01"
install=root/"run01/software/cellranger-5.0.1"
pipe=run/"runs/AZ_AT3_CR501_REF710"
assert json.loads((run/"receipts/VDJ_WORKER_COMPLETED.json").read_text())["exit_code"]==0
result=dict(time=datetime.datetime.utcnow().isoformat()+"Z",stage_metadata=[],metric_files=[],
            software_layout={},compiled_source_candidates=[],input_writes=0,assembly_reruns=0)
for relative in ["","lib","lib/bin","mro/rna/stages/vdj"]:
    p=install/relative
    if p.is_dir():result["software_layout"][relative]=[x.name for x in p.iterdir()]
seen=set()
def quality_subset(obj,prefix=""):
    out={}
    if isinstance(obj,dict):
        for k,v in obj.items():
            key=prefix+"."+str(k) if prefix else str(k)
            if any(t in str(k).lower() for t in ["q30","qual","read_pairs","read_count"]):out[key]=v
            elif isinstance(v,(dict,list)):out.update(quality_subset(v,key))
    elif isinstance(obj,list):
        for i,v in enumerate(obj):
            if isinstance(v,(dict,list)):out.update(quality_subset(v,prefix+"."+str(i)))
    return out
for folder,dirs,files in os.walk(pipe):
    dirs[:]=[d for d in dirs if d not in ["files","outs","tmp"]]
    here=Path(folder)
    if not any(x in here.parts for x in ["MAKE_SHARD","BARCODE_CORRECTION","MERGE_METRICS","SUMMARIZE_VDJ_REPORTS"]):continue
    if any(p.startswith("chnk") and p not in ["chnk0","chnk00"] for p in here.parts):continue
    for name in ["_args","_outs","_stdout"]:
        p=here/name
        if not p.is_file() or p.stat().st_size>2000000:continue
        text=p.read_text(errors="replace")
        item=dict(path=str(p.relative_to(run)),sha256=hashlib.sha256(p.read_bytes()).hexdigest())
        try:obj=json.loads(text)
        except ValueError:obj=None
        if name=="_stdout":item["tail"]=text[-3500:]
        else:item["data"]=obj
        result["stage_metadata"].append(item)
        if name=="_outs" and isinstance(obj,dict):
            for value in obj.values():
                paths=value if isinstance(value,list) else [value]
                for val in paths:
                    if not isinstance(val,str) or not val.endswith(".json"):continue
                    target=Path(val)
                    if not target.is_file() or target.stat().st_size>5000000 or str(target) in seen:continue
                    assert str(target.resolve()).startswith(str(run)+"/")
                    seen.add(str(target))
                    try:metrics=json.loads(target.read_text())
                    except ValueError:continue
                    result["metric_files"].append(dict(path=str(target.relative_to(run)),
                        sha256=hashlib.sha256(target.read_bytes()).hexdigest(),quality_metrics=quality_subset(metrics)))
    if len(result["stage_metadata"])>50:break
count=0
for folder,dirs,files in os.walk(install):
    dirs[:]=[d for d in dirs if d not in ["site-packages","include","share","doc","man","__pycache__"]]
    count+=1
    for name in files:
        if name.endswith((".rs",".cpp",".cc",".h")):
            result["compiled_source_candidates"].append(str((Path(folder)/name).relative_to(install)))
    if count>1800:break
result["source_layout_dirs_scanned"]=count
result["source_layout_truncated"]=count>1800
print(json.dumps(result))
