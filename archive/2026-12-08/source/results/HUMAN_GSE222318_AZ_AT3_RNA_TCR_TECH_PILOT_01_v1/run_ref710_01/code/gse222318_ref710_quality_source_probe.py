"""Bounded read-only inspection of installed quality-metric source, no data rerun."""
from pathlib import Path
import json,re,os
install=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run01/software/cellranger-5.0.1")
roots=[install/p for p in ["lib/rust","lib/python/tenkit","lib/python/cellranger","mro/rna/stages/vdj"]]
hits=[];scanned=0;truncated=False
for root in roots:
    if not root.is_dir():continue
    for folder,dirs,files in os.walk(root):
        dirs[:]=[d for d in dirs if d not in ["target","__pycache__",".git","websummary","webshim"]]
        for name in files:
            p=Path(folder)/name
            if p.suffix not in [".py",".rs"] or p.stat().st_size>1000000:continue
            scanned+=1
            if scanned>2500:truncated=True;break
            lines=p.read_text(errors="replace").splitlines()
            for i,line in enumerate(lines):
                if re.search(r"q30|Q30",line):
                    hits.append(dict(path=str(p.relative_to(install)),line=i+1,context="\n".join(lines[max(0,i-3):i+4])))
                    if len(hits)>=60:truncated=True;break
            if truncated:break
        if truncated:break
    if truncated:break
print(json.dumps(dict(scanned=scanned,truncated=truncated,hits=hits)))
