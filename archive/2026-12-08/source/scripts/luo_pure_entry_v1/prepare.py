"""Prepare frozen inputs, manifests, and administrative snapshots for LUO_PURE_ENTRY_v1/run01."""
from pathlib import Path
import sys
import json
import hashlib
import shutil

ROOT = Path(__file__).resolve().parents[2]
import pandas as pd
import numpy as np

R = ROOT / "results/LUO_PURE_ENTRY_v1/run01"
T = ROOT / "results/tables/LUO_PURE_ENTRY_v1"
F = ROOT / "results/figures/LUO_PURE_ENTRY_v1"
P = ROOT / "reports/罗论文门槛纯净入口与状态成图_20261118_v1"

for p in [R, T, F, P]:
    p.mkdir(parents=True, exist_ok=True)

assert not (R / "config.json").exists(), "Run directory already initialized; aborting to prevent overwrite."

def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def dump(p: Path, v) -> None:
    p.write_text(json.dumps(v, ensure_ascii=False, indent=2), encoding="utf-8")

# Load verified parent 55,719 table & existing B5 829 table
p55_path = ROOT / "results/tables/LUO_ENTRY_FIXED_v1/parent55719_entry_flow.csv.gz"
e18_path = ROOT / "results/tables/LUO_B5_PAPER_LABEL_20261118_v1/B5_罗论文簇注释与身份备注.csv"
prev_entry = ROOT / "results/LUO_ENTRY_FIXED_v1/run01"

df = pd.read_csv(p55_path, low_memory=False)
assert len(df) == 55719 and df["barcode"].is_unique

e18 = pd.read_csv(e18_path)
assert len(e18) == 829
b5_all_set = set(e18["barcode"])
b5_817_set = set(e18.loc[e18["逐细胞工作注释"].str.startswith("TCF7hi"), "barcode"])
b5_rna816_set = set(e18.loc[e18["既有身份复核"] == "CD8 RNA支持", "barcode"])
assert len(b5_817_set) == 817 and len(b5_rna816_set) == 816

# Focus on main human coronary cohort GSE314596 (45,820 T+NK cells, 26 sample_batches)
g = df[df["dataset"] == "GSE314596"].copy()
assert len(g) == 45820 and g["sample_batch"].nunique() == 26

# Luo Thesis Entry Criteria (Table 2.9 + Fig 3.11 + Fig 3.18):
# 1) Verified T-cell lineage in T+NK space: major_type_reviewed == 'T', excluding NK/cross-lineage clusters H6, H10, H15,
#    and positive T-receptor RNA (CD3D + CD3E + CD3G + TRAC > 0) to prevent CD8aa+ NK inclusion (726 NK cells excluded).
# 2) Non-CD4 / non-DP T: CD4 RNA == 0 (Table 2.9 separates Cd4T and DPT/Mix T).
# 3) Arm LUO_CD8AB (Table 2.9 Cd8a/Cd8b): CD8A > 0 or CD8B > 0
#    Arm LUO_CD8A  (Fig 3.11 literal CD8A+): CD8A > 0
g["human_cluster_str"] = g["human_cluster"].astype(str).str.replace(".0", "", regex=False)
t_sum = g["RNAcounts_CD3D"] + g["RNAcounts_CD3E"] + g["RNAcounts_CD3G"] + g["RNAcounts_TRAC"]
is_t_lineage = (g["major_type_reviewed"] == "T") & (~g["human_cluster_str"].isin(["6", "10", "15"])) & (t_sum > 0)
no_cd4 = g["RNAcounts_CD4"] == 0
has_cd8ab = (g["RNAcounts_CD8A"] > 0) | (g["RNAcounts_CD8B"] > 0)
has_cd8a = g["RNAcounts_CD8A"] > 0

g["LUO_CD8AB"] = is_t_lineage & no_cd4 & has_cd8ab
g["LUO_CD8A"] = is_t_lineage & no_cd4 & has_cd8a
g["in_B5_829"] = g["barcode"].isin(b5_all_set)
g["in_B5_817"] = g["barcode"].isin(b5_817_set)

ab_df = g[g["LUO_CD8AB"]].copy()
a_df = g[g["LUO_CD8A"]].copy()

assert len(ab_df) == 16657, f"Expected 16657, got {len(ab_df)}"
assert len(a_df) == 15583, f"Expected 15583, got {len(a_df)}"
assert set(a_df["barcode"]).issubset(set(ab_df["barcode"]))
assert b5_rna816_set.issubset(set(ab_df["barcode"])), "All 816 RNA-supported B5 cells must be preserved in LUO_CD8AB"
assert ab_df["sample_batch"].nunique() == 26 and a_df["sample_batch"].nunique() == 26
assert ab_df["barcode"].str.startswith("atlas_GSE314596_").all()

# Build staged member tables
keep_cols = ["barcode", "sample_batch", "human_cluster_str", "old_entry", "H30", "MINUS642", "in_B5_829", "in_B5_817"]
for name, sub in [("LUO_CD8AB", ab_df), ("LUO_CD8A", a_df)]:
    out = sub[keep_cols].rename(columns={"human_cluster_str": "parent_H_cluster", "H30": "old_H30", "MINUS642": "in_old_12688"})
    out["raw_id"] = out["barcode"].str.removeprefix("atlas_GSE314596_")
    out.to_csv(R / f"{name}_members.csv", index=False)

# Build 10-gene exact reference count check table for all 16,657 cells to verify extraction against parent55719
ref_genes = ["CD3D", "CD3E", "CD8A", "CD8B", "CD4", "TCF7", "CCR7", "SELL", "CD44", "IL7R"]
ref_check = ab_df[["barcode"] + [f"RNAcounts_{x}" for x in ref_genes]].rename(columns=lambda c: c.removeprefix("RNAcounts_"))
ref_check.to_csv(R / "reference_10gene_counts.csv.gz", index=False, compression="gzip")

# Save full GSE314596 45,820 flow summary to results/tables/LUO_PURE_ENTRY_v1
flow_by_sample = g.groupby("sample_batch", as_index=False).agg(
    parent_TNK=("barcode", "size"),
    old_13330=("BASE", "sum"),
    old_12688=("MINUS642", "sum"),
    LUO_CD8AB=("LUO_CD8AB", "sum"),
    LUO_CD8A=("LUO_CD8A", "sum"),
    rescued_outside_12688_AB=("LUO_CD8AB", lambda s: int((s & (~g.loc[s.index, "MINUS642"])).sum())),
)
flow_by_sample.to_csv(T / "entry_flow_by_sample_26.csv", index=False, encoding="utf-8-sig")

flow_by_hcluster = g.groupby(["human_cluster_str", "major_type_reviewed", "old_entry"], as_index=False).agg(
    parent_cells=("barcode", "size"),
    old_12688=("MINUS642", "sum"),
    LUO_CD8AB=("LUO_CD8AB", "sum"),
    LUO_CD8A=("LUO_CD8A", "sum"),
)
flow_by_hcluster.to_csv(T / "entry_flow_by_parent_H_cluster.csv", index=False, encoding="utf-8-sig")

# Copy frozen 14,275 features and validated H30 pipeline functions
shutil.copy2(prev_entry / "selected_features.csv", R / "selected_features.csv")
shutil.copy2(prev_entry / "h30_pipeline_source.R", R / "h30_pipeline_source.R")

prev_cfg = json.loads((prev_entry / "config.json").read_text(encoding="utf-8"))
table210_sets = {
    "Luo_Stemness": ["TCF7", "SELL", "IL7R", "CCR7"],
    "Luo_Cytotoxicity": ["PRF1", "GZMB", "GZMK", "TIGIT", "IFNG", "NKG7"],
    "Luo_Exhaustion": ["HAVCR2", "LAG3", "PDCD1", "CTLA4", "TIGIT", "CD160", "TOX"],
    "Luo_Proliferation": [
        "AURKA", "BUB1", "CCNB1", "CCND1", "CCNE1", "DEK", "E2F1", "FEN1", "FOXM1",
        "H2AFZ", "HMGB2", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MKI67", "MYBL2",
        "PCNA", "PLK1", "TOP2A", "TYMS", "ZWINT"
    ]
}
extra_genes = ["CD69", "TNF"] + [gname for gl in table210_sets.values() for gname in gl]
full_panel = list(dict.fromkeys(prev_cfg["panel"] + extra_genes))

cfg = {
    "task": "LUO_PURE_ENTRY_v1",
    "run": "run01",
    "authorization": "User authorized Route 2 ('2继续'): re-extract CD8 T cells from parent T+NK space strictly following Luo thesis marker criteria (rescuing memory CD8 cells excluded by legacy CD8-GATE-01 while dropping CD8A/B=0 cells), run synthetic preflight before formal compute, preserve all existing formal objects/lists, and generate Luo-style consolidated state figures.",
    "seed": int(prev_cfg["seed"]),
    "source": prev_cfg["source"],
    "source_sha": prev_cfg["source_sha"],
    "genes": 14275,
    "arms": {
        "LUO_CD8AB": int(len(ab_df)),
        "LUO_CD8A": int(len(a_df))
    },
    "shared_with_old_12688": {
        "LUO_CD8AB": int(ab_df["MINUS642"].sum()),
        "LUO_CD8A": int(a_df["MINUS642"].sum())
    },
    "rescued_H3_H4_memory_CD8": {
        "LUO_CD8AB_total_H3_H4": int(ab_df["human_cluster_str"].isin(["3", "4"]).sum()),
        "LUO_CD8AB_rescued_H3_H4": int((ab_df["human_cluster_str"].isin(["3", "4"]) & (~ab_df["MINUS642"])).sum()),
        "LUO_CD8A_total_H3_H4": int(a_df["human_cluster_str"].isin(["3", "4"]).sum()),
        "LUO_CD8A_rescued_H3_H4": int((a_df["human_cluster_str"].isin(["3", "4"]) & (~a_df["MINUS642"])).sum()),
    },
    "panel": full_panel,
    "luo_table210_gene_sets": table210_sets,
    "resource": {
        "preflight_cpu": 4,
        "preflight_memory_GiB": 32,
        "extract_cpu": 4,
        "extract_memory_GiB": 96,
        "fit_workers": 2,
        "cpu_each": 4,
        "memory_GiB_each": 32,
        "total_fit_cpu": 8,
        "total_fit_memory_GiB": 64,
        "UMAP_threads_each": 1
    }
}
dump(R / "config.json", cfg)

inputs = [
    p55_path,
    e18_path,
    prev_entry / "selected_features.csv",
    prev_entry / "h30_pipeline_source.R",
    prev_entry / "config.json",
]
dump(R / "input_manifest.json", [
    {"path": p.relative_to(ROOT).as_posix(), "bytes": p.stat().st_size, "sha256": sha(p)}
    for p in inputs
])

# Preserve administrative files snapshot before any status updates
backup = R / "administrative_before"
backup.mkdir(exist_ok=False)
for n in ["PROJECT_CURRENT.md", "STATUS.md", "AGENTS.md"]:
    shutil.copy2(ROOT / n, backup / n)

print(json.dumps({
    "status": "PREPARED",
    "arms": cfg["arms"],
    "shared_with_old_12688": cfg["shared_with_old_12688"],
    "rescued_H3_H4_memory_CD8": cfg["rescued_H3_H4_memory_CD8"],
    "panel_len": len(full_panel),
}, ensure_ascii=False, indent=2))
