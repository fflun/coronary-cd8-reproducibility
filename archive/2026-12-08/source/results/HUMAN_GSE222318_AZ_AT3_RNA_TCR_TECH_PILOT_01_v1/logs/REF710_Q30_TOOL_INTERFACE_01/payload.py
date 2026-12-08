"""Read-only help/call-site inspection of installed 5.0.1 quality utilities."""
from pathlib import Path
import subprocess,os,json,hashlib
base=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run01/software/cellranger-5.0.1")
result=dict(utilities={},source_hits=[],biological_data_reads=0,assembly_reruns=0)
for tool in ["q30count","cr_lib"]:
    p=base/"lib/bin"/tool
    with p.open("rb") as f:magic=f.read(4)
    command=["bash","--noprofile","--norc","-c",'source "$1"; "$2" --help',
             "quality_help",str(base/"sourceme.bash"),str(p)]
    r=subprocess.run(command,stdin=subprocess.DEVNULL,capture_output=True,text=True,timeout=8)
    result["utilities"][tool]=dict(path=str(p),magic_hex=magic.hex(),exit_code=r.returncode,
        stdout=r.stdout[:12000],stderr=r.stderr[:12000],bytes=p.stat().st_size)
for directory in [base/"lib/python",base/"mro"]:
    for folder,dirs,files in os.walk(directory):
        dirs[:]=[d for d in dirs if d not in ["websummary","webshim","__pycache__"]]
        for filename in files:
            p=Path(folder)/filename
            if p.suffix not in [".py",".mro"] or p.stat().st_size>500000:continue
            lines=p.read_text(errors="replace").splitlines()
            for i,line in enumerate(lines):
                wanted="q30count" in line or ("vdj" in str(p).lower() and any(x in line.lower() for x in ["qual","q30"]))
                if wanted:
                    result["source_hits"].append(dict(path=str(p.relative_to(base)),line=i+1,
                        context="\n".join(lines[max(0,i-2):i+4])))
                    if len(result["source_hits"])>=55:break
            if len(result["source_hits"])>=55:break
        if len(result["source_hits"])>=55:break
    if len(result["source_hits"])>=55:break
result["source_hits_truncated"]=len(result["source_hits"])>=55
print(json.dumps(result))
