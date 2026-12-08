"""Local report-only tabulation of saved count/clone tables; no new model or annotation."""
from pathlib import Path
import csv,json,collections,hashlib
ROOT=Path(__file__).resolve().parents[2]
T=ROOT/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1"
def read(name):return list(csv.DictReader((T/"tables"/name).open(encoding="utf-8-sig")))
raw={x["cell"]:x for x in read("CD8_MARKER_RAW_COUNTS.csv")}
meta=read("CD8_RNA_TCR_METADATA.csv")
paired=[x for x in meta if x["paired_primary"].lower()=="true"]
states=sorted({x["CD8_state"] for x in paired})
groups=collections.defaultdict(list)
for x in paired:groups[x["paired_clone_id"]].append(x)
profiles={"TCF7_detected":["TCF7"],"TCF7_PDCD1_TOX_codetected":["TCF7","PDCD1","TOX"],
          "TCF7_LEF1_CCR7_codetected":["TCF7","LEF1","CCR7"]}
summary=[];pairs=[];clones=[]
for name,genes in profiles.items():
    selected={cell for cell,x in raw.items() if all(int(x[g])>0 for g in genes)}
    pc=[x for x in paired if x["cell"] in selected]
    ids={x["paired_clone_id"] for x in pc}
    shared=sum(len({x["CD8_state"] for x in groups[k]})>1 for k in ids)
    summary.append(dict(profile=name,RNA_cells=len(selected),paired_cells=len(pc),paired_clones=len(ids),
                        clones_with_multiple_RNA_states=shared,
                        definition="Saved raw-count detection >0; descriptive only, not a stem-like/Tpex label"))
    for a in states:
        ids_a={x["paired_clone_id"] for x in pc if x["CD8_state"]==a}
        for b in states:
            if a==b:continue
            ids_b={x["paired_clone_id"] for x in paired if x["CD8_state"]==b}
            both=sorted(ids_a & ids_b)
            pairs.append(dict(profile=name,profile_detected_in_state=a,another_cell_state=b,
                              shared_clones=len(both),clone_ids=";".join(both),
                              interpretation="Same clone in different RNA states; not a directional transition"))
    for k in sorted(ids):
        allcells=groups[k];det=[x for x in allcells if x["cell"] in selected]
        clones.append(dict(profile=name,clone_id=k,all_paired_cells=len(allcells),profile_detected_cells=len(det),
                           all_states=";".join(sorted({x["CD8_state"] for x in allcells})),
                           profile_detected_states=";".join(sorted({x["CD8_state"] for x in det}))))
for name,rows in [("REPORT_MARKER_CODETECTION_CLONE_SUMMARY.csv",summary),
                  ("REPORT_MARKER_CODETECTION_STATE_SHARING.csv",pairs),
                  ("REPORT_MARKER_CODETECTION_CLONES.csv",clones)]:
    with (T/"tables"/name).open("w",newline="",encoding="utf-8") as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
inputs=[]
for name in ["CD8_MARKER_RAW_COUNTS.csv","CD8_RNA_TCR_METADATA.csv"]:
    inputs.append({"file":name,"sha256":hashlib.sha256((T/"tables"/name).read_bytes()).hexdigest()})
(T/"receipts/REPORT_TABULATION.json").write_text(json.dumps({"status":"PASS","inputs":inputs,
    "scope":"Local tabulation of already exported cell counts and clone membership; no raw object read, new model, or relabeling.",
    "profiles_are_not_stemlike_definitions":True,"summary":summary},indent=2))
print(json.dumps({"summary":summary,"TCF7_C0_C2":[x for x in pairs if x["profile"]=="TCF7_detected" and
                 {x["profile_detected_in_state"],x["another_cell_state"]}=={"C0_GZMB_GNLY","C2_TNFRSF9_PDCD1"}]}))
