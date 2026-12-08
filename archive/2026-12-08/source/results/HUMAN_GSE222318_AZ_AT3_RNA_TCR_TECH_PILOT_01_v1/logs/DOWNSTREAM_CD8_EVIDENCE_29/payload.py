from pathlib import Path
import json,csv,collections
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1")
out={}
for name in ["RNA_STAGE","T_SUBSET_COMPLETE","CD8_SUBSET_COMPLETE","FINAL_COMPLETE"]:
    p=r/"receipts"/(name+".json")
    if p.exists():out[name]=json.loads(p.read_text())
for prefix in ["ALLCELL","T_SUBSET","CD8_SUBSET"]:
    p=r/"tables"/(prefix+("_TOP30.csv" if prefix=="ALLCELL" else "_TOP35.csv"))
    if p.exists():
        rows=list(csv.DictReader(p.open()));groups=collections.defaultdict(list)
        for row in rows:groups[row["cluster"]].append(row["gene"])
        out[prefix+"_top_genes"]={k:v[:20] for k,v in groups.items()}
    p=r/"tables"/(prefix+"_PANEL.csv")
    if p.exists():
        rows=list(csv.DictReader(p.open()));groups=collections.defaultdict(dict)
        panel=["CD3D","CD3E","TRAC","CD8A","CD8B","CD4","IL7R","NKG7","KLRD1","GNLY","LST1","LYZ","FCER1G","MS4A1","TRDC","TRGC1","TCF7","CCR7","PDCD1","TOX","TIGIT","HAVCR2"]
        for row in rows:
            if row["features.plot"] in panel:groups[row["id"]][row["features.plot"]]=round(float(row["pct.exp"]),1)
        out[prefix+"_detection_percent"]=groups
print(json.dumps(out))
