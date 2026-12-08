"""Prepare frozen inputs, offline KEGG snapshot, clinical bridge, and manifests for LUO_DOWNSTREAM_COMPLETION_v1/run01."""
from pathlib import Path
import json
import hashlib
import shutil
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/LUO_DOWNSTREAM_COMPLETION_v1/run01"
T = ROOT / "results/tables/LUO_DOWNSTREAM_COMPLETION_v1"
F = ROOT / "results/figures/LUO_DOWNSTREAM_COMPLETION_v1"
P = ROOT / "reports/罗论文全链条下游完成与跨血管整合_20261118_v1"

for p in [R, T, F, P, R / "resources", R / "administrative_before"]:
    p.mkdir(parents=True, exist_ok=True)

assert not (R / "config.json").exists(), "Run directory already initialized; aborting to prevent overwrite."

def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def dump(p: Path, v) -> None:
    p.write_text(json.dumps(v, ensure_ascii=False, indent=2), encoding="utf-8")

# Preserve administrative snapshots before any changes
for name in ["AGENTS.md", "PROJECT_CURRENT.md", "STATUS.md"]:
    shutil.copy2(ROOT / name, R / "administrative_before" / name)

# Source local inputs
ann_path = ROOT / "results/tables/LUO_PURE_ENTRY_v1/LUO_CD8AB_16657_cell_annotations.csv.gz"
clin_path = ROOT / "results/tables/LUO_PURE_ENTRY_v1/donor26_TCF7hi_proportions_and_clinical.csv"
ab_done_path = ROOT / "results/LUO_PURE_ENTRY_v1/run01/remote/LUO_CD8AB_done.json"
adt_inv_path = ROOT / "results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/inventory/receipt.json"
kegg_res_dir = ROOT / "results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_kegg_resume_20261022/run01/resources"

ann = pd.read_csv(ann_path, low_memory=False)
assert len(ann) == 16657 and ann["barcode"].is_unique
ann["raw_id"] = ann["barcode"].str.removeprefix("atlas_GSE314596_")
assert ann["raw_id"].is_unique
ann.to_csv(R / "cells_16657.csv.gz", index=False, compression="gzip")

clin = pd.read_csv(clin_path)
assert len(clin) == 26 and clin["sample_batch"].is_unique
# Flag the 22 composite-unique donors vs 4 secondary-tiebreak samples (sample19, sample26, sample37, sample47) for sensitivity check
secondary_samples = {"GSE314596_sample19", "GSE314596_sample26", "GSE314596_sample37", "GSE314596_sample47"}
clin["composite_unique_22"] = ~clin["sample_batch"].isin(secondary_samples)
clin["c2_evaluable_ge10"] = clin["LUO_CD8AB_TCF7hi"] >= 10
assert int(clin["c2_evaluable_ge10"].sum()) == 25
assert int(clin["composite_unique_22"].sum()) == 22
clin.to_csv(R / "clinical_26.csv", index=False)

# Copy offline KEGG official snapshot files
for fn in ["pathway_hsa_links.tsv", "pathway_hsa_names.tsv", "pathway_release.txt"]:
    shutil.copy2(kegg_res_dir / fn, R / "resources" / fn)

ab_done = json.loads(ab_done_path.read_text(encoding="utf-8"))
adt_inv = json.loads(adt_inv_path.read_text(encoding="utf-8"))

cfg = {
    "task": "LUO_DOWNSTREAM_COMPLETION_v1",
    "run": "run01",
    "authorization": "User transferred full project completion to current session ('先不跟GPT核对，这些全部都在我们这里完成。先不考虑核对的事，就相当于把这个项目转到我们这里来，继续完成'): complete end-to-end Luo-thesis-aligned downstream analyses on LUO_PURE_ENTRY_v1 (CITE-seq tissue-residency & naive boundary proof, state DE & GO/KEGG/GSEA, donor-level within-TCF7hi disease DE & pathway shift, PAGA+DPT multi-modal trajectory, and 5-cohort coronary + cross-vascular synthesis).",
    "seed": 20261118,
    "remote_inputs": {
        "luo_cd8ab_rds": "/home/data/t130627/coronary_Tcell/atlas/results/LUO_PURE_ENTRY_v1/run01/LUO_CD8AB_result.rds",
        "luo_cd8ab_sha256": ab_done["object_sha"],
        "bounded_adt_rds": "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_ADT_RNA_01_v1/inventory/bounded_nonRNA_layers.rds",
        "bounded_adt_bytes": int(adt_inv["bounded_bytes"])
    },
    "curated_adt_panel": [
        "CD3D.1", "CD8A.1", "CD4.1", "TCR.alpha.beta", "TCR.gamma.delta",
        "CD69.1", "ITGAE.1", "CXCR6.1", "CD45RA", "CD45RO", "CD45RB",
        "CCR7.1", "SELL.1", "IL7R.1", "CD44.1", "FAS.1", "CD27.1", "CD28.1",
        "CXCR3.1", "CXCR5.1", "CXCR4.1", "PDCD1.1", "TIGIT.1", "LAG3.1",
        "HAVCR2.1", "ENTPD1.1", "CD274.1", "KLRG1.1", "CD38.1", "HLA-DR",
        "HLAII", "NCAM1.1", "FCGR3A.1"
    ],
    "curated_rna_panel": [
        "CD3D", "CD3E", "CD8A", "CD8B", "CD4",
        "TCF7", "LEF1", "CCR7", "SELL", "IL7R", "MAL", "ACTN1", "SCML1", "BEX3", "TXK",
        "CD69", "ITGAE", "CXCR6", "CD44", "FAS", "CD27", "CD28", "BCL2", "LTB", "XCL1",
        "CXCR3", "CXCR5", "SLAMF6", "ID3", "ID2", "FOXO1", "EOMES", "TBX21",
        "GZMK", "GZMA", "GZMH", "GZMB", "PRF1", "GNLY", "NKG7", "CCL5", "CCL4", "IFNG", "TNF", "CX3CR1",
        "FOS", "JUN", "JUNB", "NR4A1", "NR4A2", "DUSP1",
        "PDCD1", "TIGIT", "LAG3", "HAVCR2", "CTLA4", "TOX",
        "MKI67", "TOP2A", "ISG15", "IFIT1", "MX1", "STAT1",
        "HLA-DRA", "HLA-DRB1", "CD74"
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
        "HLA_ClassII": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "CD74"]
    },
    "annotation_related_genes": [
        "TCF7", "LEF1", "CCR7", "SELL", "IL7R", "CD44", "NKG7", "GZMK", "GZMB", "PRF1", "CCL5", "MKI67", "TOP2A", "ISG15", "IFIT1"
    ],
    "lineage_related_genes": [
        "CD3D", "CD3E", "CD3G", "TRAC", "CD8A", "CD8B", "CD4", "TRDC", "NCAM1", "FCGR3A"
    ],
    "min_cells_per_donor_arm": 10,
    "resource": {
        "r_threads": 2,
        "r_memory_GiB": 48,
        "py_threads": 2,
        "py_memory_GiB": 24,
        "execution_mode": "sequential_preflight_then_compute_single_load"
    }
}
dump(R / "config.json", cfg)

local_inputs = [
    ann_path,
    clin_path,
    ab_done_path,
    adt_inv_path,
    kegg_res_dir / "pathway_hsa_links.tsv",
    kegg_res_dir / "pathway_hsa_names.tsv",
    kegg_res_dir / "pathway_release.txt",
    ROOT / "results/tables/LUO_ENTRY_FIXED_v1/parent55719_entry_flow.csv.gz",
]
dump(R / "input_manifest.json", [
    {"path": p.relative_to(ROOT).as_posix(), "bytes": p.stat().st_size, "sha256": sha(p)}
    for p in local_inputs
])
print("Prepared LUO_DOWNSTREAM_COMPLETION_v1/run01 successfully.")
