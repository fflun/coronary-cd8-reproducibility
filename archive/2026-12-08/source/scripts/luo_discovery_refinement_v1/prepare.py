"""Prepare frozen inputs, clinical covariates, coronary 4-cohort cell ledger, and administrative snapshots
for LUO_DISCOVERY_REFINEMENT_v1/run01 (Module 1 + Module 2 + Publishable Discoveries)."""
from pathlib import Path
import json
import hashlib
import shutil
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/LUO_DISCOVERY_REFINEMENT_v1/run01"
T = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"
F = ROOT / "results/figures/LUO_DISCOVERY_REFINEMENT_v1"
P = ROOT / "reports/罗论文精修与新发现挖掘_20261118_v1"

for p in [R, T, F, P, R / "resources", R / "administrative_before"]:
    p.mkdir(parents=True, exist_ok=True)

assert not (R / "config.json").exists(), "Run directory already initialized; aborting to prevent overwrite."

def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def dump(p: Path, v) -> None:
    p.write_text(json.dumps(v, ensure_ascii=False, indent=2), encoding="utf-8")

# 1. Preserve administrative files snapshot before any status updates
for name in ["AGENTS.md", "PROJECT_CURRENT.md", "STATUS.md"]:
    shutil.copy2(ROOT / name, R / "administrative_before" / name)

# 2. Load parent55719_entry_flow.csv.gz and stage Module 1 (GSE314596, 16,657 cells) + Module 2 (4 pure coronary cohorts, 3,029 cells)
p55_path = ROOT / "results/tables/LUO_ENTRY_FIXED_v1/parent55719_entry_flow.csv.gz"
ann_path = ROOT / "results/tables/LUO_PURE_ENTRY_v1/LUO_CD8AB_16657_cell_annotations.csv.gz"
clin_base_path = ROOT / "results/LUO_DOWNSTREAM_COMPLETION_v1/run01/clinical_26.csv"
clin_rich_path = ROOT / "reports/planning/HUMAN_CLINICAL_RESOURCE_NEXTSTEP_20261017_v1/GSE314596_26patient_clinical_resource_map.csv"
cor_manifest_path = ROOT / "results/tables/atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv"
map131_path = ROOT / "results/tables/atlas_CD8_metadata_gate01_map_GSE131778.csv"
ab_done_path = ROOT / "results/LUO_PURE_ENTRY_v1/run01/remote/LUO_CD8AB_done.json"
adt_inv_path = ROOT / "results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/inventory/receipt.json"
kegg_res_dir = ROOT / "results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_kegg_resume_20261022/run01/resources"
h30_src_path = ROOT / "results/LUO_ENTRY_FIXED_v1/run01/h30_pipeline_source.R"
umap_cfg_path = ROOT / "results/LUO_UMAP_SEPARATION_v1/run01/config.json"

p55 = pd.read_csv(p55_path, low_memory=False)
assert len(p55) == 55719 and p55["barcode"].is_unique

p55["hc"] = p55["human_cluster"].astype(str).str.replace(".0", "", regex=False)
t_sum = p55["RNAcounts_CD3D"] + p55["RNAcounts_CD3E"] + p55["RNAcounts_CD3G"] + p55["RNAcounts_TRAC"]
is_t_lineage = (p55["major_type_reviewed"] == "T") & (~p55["hc"].isin(["6", "10", "15"])) & (t_sum > 0)
no_cd4 = p55["RNAcounts_CD4"] == 0
has_cd8ab = (p55["RNAcounts_CD8A"] > 0) | (p55["RNAcounts_CD8B"] > 0)
has_cd8a = p55["RNAcounts_CD8A"] > 0
p55["LUO_CD8AB"] = is_t_lineage & no_cd4 & has_cd8ab
p55["LUO_CD8A"] = is_t_lineage & no_cd4 & has_cd8a

# Stage GSE314596 16,657 cell metadata joined with parent QC/ADT reference deltas
ann = pd.read_csv(ann_path, low_memory=False)
assert len(ann) == 16657 and ann["barcode"].is_unique
ann["raw_id"] = ann["barcode"].str.removeprefix("atlas_GSE314596_")

p55_extra_cols = [
    "barcode", "QC_scrublet_score", "QC_doublet_call", "QC_percent.mt",
    "ADT_UMI", "CD4.1_delta_from_CD8_sample_median", "CD4.1_delta_from_CD4_sample_median",
    "CD8A.1_delta_from_CD8_sample_median", "RNAcounts_TRDC", "RNAcounts_TRGC1", "RNAcounts_TRGC2",
    "RNAcounts_SLC4A10", "RNAcounts_KLRB1", "RNAcounts_ZBTB16", "RNAcounts_LYZ", "RNAcounts_CD68",
    "RNAcounts_MS4A1", "RNAcounts_CD79A"
]
ann_m = ann.merge(p55[p55_extra_cols], on="barcode", how="left", validate="one_to_one")
assert len(ann_m) == 16657
ann_m.to_csv(R / "cells_g314_16657.csv.gz", index=False, compression="gzip")

# Stage rich 26-donor clinical table for GSE314596
clin_b = pd.read_csv(clin_base_path)
clin_r = pd.read_csv(clin_rich_path)
clin_r["sample_batch"] = "GSE314596_" + clin_r["sampleID"].astype(str)

def parse_bmi(val):
    if pd.isna(val):
        return np.nan
    s = str(val).strip()
    if "/" in s:
        return np.nan  # malformed '29/16' in sample31 left as NA rather than guessing
    try:
        return float(s)
    except ValueError:
        return np.nan

clin_r["BMI_clean"] = clin_r["BMI"].apply(parse_bmi)
rich_cols = ["sample_batch", "HTN", "DM", "Stent", "CABG", "CKD", "Smoker", "BMI_clean"]
clin_full = clin_b.merge(clin_r[rich_cols], on="sample_batch", how="left", validate="one_to_one")
clin_full["Revasc_Stent_or_CABG"] = ((clin_full["Stent"] == 1) | (clin_full["CABG"] == 1)).astype(int)
assert len(clin_full) == 26
clin_full.to_csv(R / "clinical_g314_26_rich.csv", index=False)
clin_full.to_csv(T / "M1_GSE314596_donor26_clinical_ledger.csv", index=False, encoding="utf-8-sig")

# Stage Pure Coronary Artery Wall & Plaque 4-cohort LUO_CD8AB cells (3,029 cells)
cor4_ds = ["GSE198750", "GSE184073", "GSE131778", "GSE317680"]
cor4 = p55[(p55["dataset"].isin(cor4_ds)) & p55["LUO_CD8AB"]].copy()
assert len(cor4) == 3029, f"Expected 3029 coronary vessel LUO_CD8AB cells, got {len(cor4)}"

# Map sample_batch clinical metadata cleanly for all 4 pure coronary datasets
cor_man = pd.read_csv(cor_manifest_path)
map131 = pd.read_csv(map131_path)
# Note: in parent55719, GSE131778 sample_batch is 'GSE131778_1'..'GSE131778_8' while cor_man has GSM IDs
lib_to_131 = {}
for _, r in map131.iterrows():
    sb = f"GSE131778_{int(r['library'])}"
    lib_to_131[sb] = {
        "sample_gsm": str(r["sample_gsm"]),
        "unit_group": str(r["rca_title_prefix"]),
        "condition_detail": "Coronary_Plaque_RCA",
        "lesion_context": "Atherosclerotic_Plaque",
        "tissue_site": str(r["tissue_site"]),
        "enrichment_design": "whole_tissue",
    }

sb_meta_rows = []
for sb in sorted(cor4["sample_batch"].unique()):
    ds = sb.split("_")[0]
    if ds == "GSE131778":
        info = lib_to_131[sb]
        sb_meta_rows.append({
            "dataset": ds,
            "sample_batch": sb,
            **info
        })
    else:
        m = cor_man[cor_man["sample_batch"] == sb]
        assert len(m) == 1, f"Missing manifest row for {sb}"
        mr = m.iloc[0]
        cond = str(mr["condition_analysis"])
        if ds == "GSE198750":
            lesion = "Non_Lesion_Coronary"
            cdetail = "Non_Lesion_Coronary"
            ugroup = str(mr["donor_id"])
            enr = "whole_tissue"
        elif ds == "GSE184073":
            lesion = "Atherosclerotic_Plaque"
            cdetail = f"Plaque_{cond}"  # Plaque_SAP vs Plaque_ACS
            ugroup = str(mr["working_unit_id"])
            enr = "CD45pos_pooled"
        elif ds == "GSE317680":
            lesion = "Non_Lesion_Coronary" if cond == "Ctl" else ("Atherosclerotic_Plaque" if cond == "Athero" else "Coronary_CAV")
            cdetail = f"Coronary_{cond}"
            ugroup = str(mr["donor_id"])
            enr = "whole_tissue"
        else:
            raise ValueError(ds)
        sb_meta_rows.append({
            "dataset": ds,
            "sample_batch": sb,
            "sample_gsm": str(mr["sample_id"]),
            "unit_group": ugroup,
            "condition_detail": cdetail,
            "lesion_context": lesion,
            "tissue_site": str(mr["tissue_site"]),
            "enrichment_design": enr,
        })

sb_meta_df = pd.DataFrame(sb_meta_rows)
sb_meta_df.to_csv(R / "coronary4_sample_manifest.csv", index=False)
sb_meta_df.to_csv(T / "M2_coronary4_sample_manifest.csv", index=False, encoding="utf-8-sig")

cor4_keep = [
    "barcode", "dataset", "sample_batch", "hc", "old_entry", "LUO_CD8A",
    "total_counts_shared", "genes_detected_shared", "percent_mt_shared",
    "RNAcounts_CD8A", "RNAcounts_CD8B", "RNAcounts_CD4", "RNAcounts_TCF7",
    "RNAcounts_IL7R", "RNAcounts_CCR7", "RNAcounts_SELL", "RNAcounts_GZMK", "RNAcounts_GZMB"
]
cor4_staged = cor4[cor4_keep].merge(sb_meta_df, on=["dataset", "sample_batch"], how="left", validate="many_to_one")
assert len(cor4_staged) == 3029 and cor4_staged["lesion_context"].notna().all()
cor4_staged.to_csv(R / "coronary4_3029_cells.csv.gz", index=False, compression="gzip")

# 3. Copy offline KEGG snapshot & H30 pipeline functions
for fn in ["pathway_hsa_links.tsv", "pathway_hsa_names.tsv", "pathway_release.txt"]:
    shutil.copy2(kegg_res_dir / fn, R / "resources" / fn)
shutil.copy2(h30_src_path, R / "h30_pipeline_source.R")

ab_done = json.loads(ab_done_path.read_text(encoding="utf-8"))
adt_inv = json.loads(adt_inv_path.read_text(encoding="utf-8"))
umap_cfg = json.loads(umap_cfg_path.read_text(encoding="utf-8"))

# Build config.json
cfg = {
    "task": "LUO_DISCOVERY_REFINEMENT_v1",
    "run": "run01",
    "authorization": "User authorized Module 1 + Module 2 refinement and novel publishable discovery mining ('先从【模块一 + 模块二】开始动手把这些细节彻底修干净、并把 CD26/CD49f 表面标志物模型、纯冠脉斑块 UMAP 图和 TCR 克隆共享这些硬核新发现直接做出来...'): orthogonal CD4.1 protein purification, C2a Naive vs C2b Resident Stem-like definition & literature comparison, LODO-26 surface surrogate classifier + external GSE253902 carotid CITE-seq validation, pure coronary artery/plaque 3,029-cell UMAP + 3-method benchmark + ACS vs SAP, GSE222318 TCR clonal lineage sharing, and immunometabolic OXPHOS / vascular stem-niche clinical discoveries.",
    "seed": 20261118,
    "remote_inputs": {
        "luo_cd8ab_rds": "/home/data/t130627/coronary_Tcell/atlas/results/LUO_PURE_ENTRY_v1/run01/LUO_CD8AB_result.rds",
        "luo_cd8ab_sha256": ab_done["object_sha"],
        "bounded_adt_rds": "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_ADT_RNA_01_v1/inventory/bounded_nonRNA_layers.rds",
        "bounded_adt_bytes": int(adt_inv["bounded_bytes"]),
        "tnk_context_rds": "/home/data/t130627/coronary_Tcell/atlas/results/LUO_TNK_PARENT_v1/run01/context.rds",
        "reticulate_python": umap_cfg["python"],
    },
    "protein_purity_thresholds": {
        "min_adt_umi": 50,
        "cd4_protein_clr_cutoff": 1.5,
        "b_doublet_cd19_clr": 1.5,
        "b_doublet_ms4a1_clr": 1.5,
        "myeloid_cd14_clr": 2.0,
        "myeloid_itgam_clr": 1.5,
        "gd_tcr_clr_min": 1.5,
        "gd_ab_tcr_clr_max": 0.8
    },
    "hvg_noise_mask_regex": [
        "^MT-", "^MTRNR", "^RP[SL][0-9]", "^RPLP", "^RPSA$",
        "^HB(A1|A2|B|D|E1|G1|G2|M|Q1|Z)$",
        "^IG[HKL][VDJC]", "^IGH[GAMDE]", "^IGLL",
        "^TR[ABGD][VJ][0-9]", "^TRDC$", "^TRGC[12]$",
        "^HSPA", "^HSP90", "^HSPB", "^HSPD", "^HSPE", "^HSPH", "^DNAJ"
    ],
    "hvg_noise_mask_genes": [
        "XIST", "TSIX", "RPS4Y1", "RPS4Y2", "EIF1AY", "DDX3Y", "USP9Y", "UTY", "KDM5D", "ZFY", "MALAT1", "NEAT1"
    ],
    "gene_programs": {
        "Luo_Stemness": ["TCF7", "SELL", "IL7R", "CCR7"],
        "Luo_Cytotoxicity": ["PRF1", "GZMB", "GZMK", "TIGIT", "IFNG", "NKG7"],
        "Luo_Exhaustion": ["HAVCR2", "LAG3", "PDCD1", "CTLA4", "TIGIT", "CD160", "TOX"],
        "Luo_Proliferation": [
            "AURKA", "BUB1", "CCNB1", "CCND1", "CCNE1", "DEK", "E2F1", "FEN1", "FOXM1",
            "H2AFZ", "HMGB2", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MKI67", "MYBL2",
            "PCNA", "PLK1", "TOP2A", "TYMS", "ZWINT"
        ],
        "Activation_AP1": ["FOS", "JUN", "JUNB", "EGR1", "DUSP1", "NR4A1", "NR4A2", "CD69", "IFNG", "CCL4", "TNF"],
        "Residency_Homing": ["CD69", "ITGAE", "CXCR6", "XCL1", "RGS1", "ZNF683"],
        "IFN_Response": ["ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1", "IRF7", "IFI6"],
        "HLA_ClassII": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "CD74"],
        "Vascular_Stem_Niche": ["TCF7", "LEF1", "IL7R", "DPP4", "ITGA6", "NT5E", "XCL1", "BCL2"],
        "OXPHOS_Core": [
            "NDUFA1", "NDUFA2", "NDUFA4", "NDUFA11", "NDUFA13", "NDUFB2", "NDUFB7", "NDUFB11",
            "NDUFS5", "NDUFV2", "SDHB", "SDHC", "UQCRB", "UQCRC1", "UQCRC2", "UQCRFS1", "UQCRH", "UQCRQ",
            "COX4I1", "COX5A", "COX5B", "COX6A1", "COX6B1", "COX6C", "COX7A2", "COX7B", "COX7C", "COX8A", "CYC1"
        ],
        "Glycolysis_Hypoxia": ["HK1", "HK2", "GPI", "PFKP", "ALDOA", "GAPDH", "PGK1", "ENO1", "PKM", "LDHA", "HIF1A", "SLC2A3"],
        "FAO_Lipid": ["CPT1A", "CPT2", "ACADVL", "ACADM", "HADHA", "HADHB", "ECH1", "ETFA", "ETFB", "PRKAA1"]
    },
    "surface_candidate_adts": [
        "IL7R.1", "DPP4.1", "ITGA6.1", "SELL.1", "NT5E.1", "CCR7.1", "CD45RA", "CD45RO",
        "CD69.1", "FAS.1", "CD27.1", "CD28.1", "CD55.1", "CD7.1", "PECAM1.1", "CD44.1",
        "CCR5.1", "PDCD1.1", "CD244.1", "KLRG1.1", "B3GAT1.1", "TIGIT.1", "LAG3.1", "HAVCR2.1",
        "HLA-DR", "CD38.1", "CXCR3.1", "CXCR5.1", "CXCR6.1", "ITGAE.1", "SLAMF6.1",
        "CD3D.1", "CD8A.1", "CD4.1", "TCR.alpha.beta", "TCR.gamma.delta"
    ],
    "min_cells_per_donor_arm": 8,
    "resource": {
        "r_threads": 4,
        "r_memory_GiB": 64,
        "py_threads": 4,
        "py_memory_GiB": 32
    }
}
dump(R / "config.json", cfg)

local_inputs = [
    p55_path,
    ann_path,
    clin_base_path,
    clin_rich_path,
    cor_manifest_path,
    map131_path,
    ab_done_path,
    adt_inv_path,
    kegg_res_dir / "pathway_hsa_links.tsv",
    kegg_res_dir / "pathway_hsa_names.tsv",
    kegg_res_dir / "pathway_release.txt",
    h30_src_path,
    umap_cfg_path,
]
dump(R / "input_manifest.json", [
    {"path": p.relative_to(ROOT).as_posix(), "bytes": p.stat().st_size, "sha256": sha(p)}
    for p in local_inputs
])

print("Prepared LUO_DISCOVERY_REFINEMENT_v1/run01:")
print(cor4_staged.groupby(["dataset", "lesion_context", "condition_detail"]).size().to_string())
print("GSE314596 rich clinical summary:")
print(clin_full.groupby("HF_group")[["MI", "Stent", "CABG", "Revasc_Stent_or_CABG", "DM", "CKD"]].sum().to_string())
