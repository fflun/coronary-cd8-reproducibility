"""Reconcile existing metadata/marker exports only; no model, scoring or network."""
from pathlib import Path
import csv, gzip, hashlib, json, datetime
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parents[2]
n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
v=root/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1"
out=n/"independent_evidence_01"
out.mkdir(exist_ok=False)
(out/"tables").mkdir();(out/"code").mkdir()
inputs={}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    inputs[str(p.relative_to(root))]=sha(p)
    return pd.read_csv(p)
def save(df,name):df.to_csv(out/"tables"/name,index=False)
cfg=n/"ANALYSIS_CONFIG_FROZEN.json";inputs[str(cfg.relative_to(root))]=sha(cfg)
a=read(root/"exploratory/HUMAN_CD8_LARGE_ARTERY_EXPLORATORY_01_v1/sources/GSE222318_Cell_metadata.csv.gz")
a=a.rename(columns={a.columns[0]:"author_cell_key"})
assert a.author_cell_key.is_unique
az=a.loc[a["orig.ident"].eq("AZ-AT3")].copy()
assert len(az)==6030
tm=read(v/"tables/T_SUBSET_ANNOTATED_METADATA.csv")
cm=read(v/"tables/CD8_SUBSET_METADATA.csv")
st=read(v/"tables/CD8_STATE_REVIEW.csv")
m=read(v/"annotation_review_02/tables/MARKER_COUNTS_EXTENDED.csv")
assert len(tm)==2190 and len(cm)==1331 and len(m)==1331
for df in [tm,cm]:
    assert df.author_cell_key.is_unique
    assert df.iloc[:,0].eq(df.author_cell_key).all()
    assert df["orig.ident"].eq("AZ-AT3").all()
    assert df.raw_10x_barcode.str.fullmatch(r"[ACGT]+-1").all()
    assert df.author_cell_key.eq(df.raw_10x_barcode+"_2").all()
    assert df.composite_key.eq("AZ-AT3|"+df.raw_10x_barcode).all()
state_map=st.set_index("cluster")["state"]
cm["v1_state"]=cm.seurat_clusters.map(state_map)
assert cm.v1_state.notna().all()
link=tm[["author_cell_key","raw_10x_barcode","composite_key","T_cluster","T_annotation"]].merge(
    az,on="author_cell_key",how="left",validate="one_to_one",indicator=True)
assert link._merge.eq("both").all()
link=link.drop(columns="_merge").merge(cm[["author_cell_key","v1_state"]],on="author_cell_key",how="left",validate="one_to_one")
link["author_cell_type"]="NOT_PROVIDED_IN_SOURCE"
link["author_cell_state"]="NOT_PROVIDED_IN_SOURCE"
save(link,"AUTHOR_EXACT_BARCODE_LINK_2190.csv")
fieldrows=[]
for col in az:
    fieldrows.append({"source_field":col,"nonmissing_AZ_AT3":int(az[col].notna().sum()),
      "unique_AZ_AT3":int(az[col].nunique()),"role":"cell_key" if col=="author_cell_key" else "sample_or_QC_metadata",
      "author_cell_type_or_state":False})
save(pd.DataFrame(fieldrows),"AUTHOR_METADATA_FIELD_AUDIT.csv")
missing=cm.groupby("v1_state",sort=True).size().rename("cells").reset_index()
missing["author_label"]="NOT_PROVIDED_IN_SOURCE"
missing["interpretation"]="missingness count only; not author annotation validation"
save(missing,"AUTHOR_LABEL_C0_C3_MISSINGNESS.csv")
cross=pd.crosstab(cm.T_annotation,cm.v1_state).reset_index()
cross["label_origin"]="PROJECT_V1_INTERNAL_ANNOTATION_NOT_AUTHOR"
save(cross,"PROJECT_V1_T_ANNOTATION_BY_C0_C3.csv")
# Exact marker-table membership/state/QC validation; no TCR columns enter flags.
joined=m[["cell","CD8_state","nCount_RNA","nFeature_RNA"]].merge(
    cm[["author_cell_key","v1_state","nCount_RNA","nFeature_RNA"]],left_on="cell",right_on="author_cell_key",validate="one_to_one")
assert len(joined)==1331 and joined.CD8_state.eq(joined.v1_state).all()
for q in ["nCount_RNA","nFeature_RNA"]:assert joined[q+"_x"].eq(joined[q+"_y"]).all()
genes=list(m.columns[6:])
assert len(genes)==52 and m[genes].ge(0).all().all()
assert np.equal(m[genes],np.floor(m[genes])).all().all()
f=m[["cell","CD8_state","nCount_RNA","nFeature_RNA"]].copy()
def nd(gs):return m[gs].gt(0).sum(axis=1)
f["T_markers_detected_n"]=nd(["CD3D","CD3E","TRAC"])
f["CD8_markers_detected_n"]=nd(["CD8A","CD8B","RUNX3"])
f["T_multimarker_gate"]=f.T_markers_detected_n.ge(2)
f["CD8_multimarker_gate"]=f.CD8_markers_detected_n.ge(2)
f["CD4_frozen_conflict"]=m.CD4.gt(0)&nd(["CD40LG","ZBTB7B"]).ge(1)
f["gamma_delta_frozen_conflict"]=m.TRDC.gt(0)&nd(["TRGC1","TRGC2"]).ge(1)
f["CD4_detected_CD8AB_undetected"]=m.CD4.gt(0)&nd(["CD8A","CD8B"]).eq(0)
f["prior_review_CD4_extended_conflict"]=f.CD4_detected_CD8AB_undetected&nd(["CD40LG","GATA3","ZBTB7B"]).ge(1)
f["CD8A_or_B_detected"]=nd(["CD8A","CD8B"]).ge(1)
f["cytotoxic_NK_related_members_detected_n"]=nd(["NKG7","GNLY","KLRD1","PRF1"])
f["innate_myeloid_members_detected_n"]=nd(["LST1","FCER1G","TYROBP"])
f["RNA_gate_components_satisfied"]=f.T_multimarker_gate&f.CD8_multimarker_gate&~f.CD4_frozen_conflict&~f.gamma_delta_frozen_conflict
f["reference_prediction"]="NOT_RUN_REFERENCE_UNAVAILABLE"
f["strict_or_broad_CD8_assignment"]="NOT_ASSIGNED"
def reasons(x):
    r=[]
    if not x.T_multimarker_gate:r.append("fewer_than_2_detected_T_markers")
    if not x.CD8_multimarker_gate:r.append("fewer_than_2_detected_CD8_markers")
    if x.CD4_frozen_conflict:r.append("frozen_CD4_multimarker_conflict")
    if x.gamma_delta_frozen_conflict:r.append("frozen_gamma_delta_conflict")
    if x.CD4_detected_CD8AB_undetected:r.append("CD4_detected_CD8A_B_undetected")
    if x.innate_myeloid_members_detected_n:r.append("innate_myeloid_marker_signal_requires_context")
    r.append("independent_reference_identity_unavailable")
    return ";".join(r)
f["evidence_and_uncertainty_reasons"]=f.apply(reasons,axis=1)
save(f,"MULTIMARKER_EVIDENCE_PER_CELL_1331.csv")
save(f.loc[f.CD4_frozen_conflict|f.gamma_delta_frozen_conflict|f.CD4_detected_CD8AB_undetected],
     "CD4_GAMMADELTA_CONFLICT_CELLS.csv")
booleans=[c for c in f if f[c].dtype==bool]
s=f.groupby("CD8_state")[booleans].sum().reset_index()
s.insert(1,"cells",f.groupby("CD8_state").size().reindex(s.CD8_state).values)
s["median_UMI"]=f.groupby("CD8_state").nCount_RNA.median().reindex(s.CD8_state).values
save(s,"MULTIMARKER_EVIDENCE_BY_C0_C3.csv")
rows=[]
for state,sub in m.groupby("CD8_state"):
    for gene in genes:
        rows.append({"state":state,"gene":gene,"cells":len(sub),"detected_cells":int(sub[gene].gt(0).sum()),
                     "detected_percent":100*float(sub[gene].gt(0).mean()),"source":"existing_raw_count_export"})
save(pd.DataFrame(rows),"MARKER_DETECTION_BY_C0_C3.csv")
old=read(v/"annotation_review_02/tables/ANNOTATION_EVIDENCE_SUMMARY.csv").set_index("state")
z=s.set_index("CD8_state")
for new,prior in [("CD4_detected_CD8AB_undetected","CD4_without_CD8AB"),
    ("prior_review_CD4_extended_conflict","CD4_without_CD8AB_and_additional_marker"),
    ("gamma_delta_frozen_conflict","TRDC_TRGC_codetected"),
    ("CD8A_or_B_detected","CD8A_or_B")]:
    assert z[new].reindex(old.index).eq(old[prior]).all()
# Component availability from final successful read-only cache inventory.
poll=n/"receipts/IDENTITY_POLL_28.json";inputs[str(poll.relative_to(root))]=sha(poll)
cache=json.loads(poll.read_text())["reference_cache_files"]
prefix="bucket/celldex/monaco_immune/2024-02-26/"
present={x["path"].replace("\\","/")[len(prefix):]:x["bytes"] for x in cache if x["path"].replace("\\","/").startswith(prefix)}
pub=n/"remote_export/IDENTITY_BLOCKED_COLLECTION_01/sources/MONACO_PUBLISHER_METADATA.json"
inputs[str(pub.relative_to(root))]=sha(pub)
pm=json.loads(pub.read_text())
components=[]
for path,item in pm["..manifest"].items():
    components.append({"component":path,"publisher_bytes":item["size"],"publisher_md5":item["md5sum"],
      "observed_complete_path_bytes":present.get(path),"cache_status":"PRESENT_SIZE_MATCH_MD5_NOT_YET_VERIFIED" if present.get(path)==item["size"] else "MISSING_COMPLETE_FILE",
      "partial_bytes_separately_preserved":11497472 if path=="assays/0/array.h5" else 0})
save(pd.DataFrame(components),"MONACO_REFERENCE_COMPONENTS.csv")
before=json.loads((n/"receipts/V1_PRESERVATION_BEFORE.json").read_text())
assert all((v/k).is_file() and sha(v/k)==h for k,h in before.items())
Path(out/"code"/Path(__file__).name).write_bytes(Path(__file__).read_bytes())
receipt={"status":"PASS_EXISTING_EVIDENCE_ONLY","time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat(),
 "author_AZ_AT3_rows":len(az),"exact_T_pool_matches":len(link),"exact_C0_C3_matches":len(cm),
 "author_cell_type_state_fields_present":False,"marker_cells":len(m),"marker_genes":len(genes),
 "independent_prediction_run":False,"new_scientific_model_run":False,"config_sha256":sha(cfg),
 "v1_preserved_files":len(before),"inputs":inputs}
(out/"RECEIPT.json").write_text(json.dumps(receipt,indent=2),encoding="utf-8")
print(s.to_string(index=False))
print(json.dumps(receipt))
