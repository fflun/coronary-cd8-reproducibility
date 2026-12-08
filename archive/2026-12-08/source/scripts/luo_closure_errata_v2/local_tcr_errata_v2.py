"""Local Errata Script for Issue #1 (GSE222318 T_marker_detected integer 0-3 parsing fix):
1. Synthetic local preflight validating integer 0/1/2/3 parsing vs raw marker counts (real_data_read = False)
2. Rebuilds Tier 1 (Luo_Pure_CD8AB with T_marker_detected >= 1 -> 737 paired cells instead of buggy 103)
3. Recomputes exact paired TRA+TRB clonal sharing, strict TCF7+ bridging, STARTRAC-expa & STARTRAC-tran,
   and 10,000-iteration permutation across all 4 tiers (Tier 1-4)
4. Replaces false 64.1% dropout & hardcoded <1e-20 with exact verified counts (true 3-gene-zero rate & exact null wording)
"""
from pathlib import Path
import sys
import json
import platform

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd
from scipy import stats

R = ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01"
T = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v2"
T.mkdir(parents=True, exist_ok=True)
SEED = 20261124

def dump(p: Path, obj) -> None:
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")

def parse_bool_strict(s: pd.Series) -> pd.Series:
    vals = s.dropna().astype(str).str.strip().str.lower().unique()
    allowed = {"true", "false", "1", "0", "t", "f"}
    assert set(vals).issubset(allowed), f"Non-boolean values found in boolean column: {vals}"
    return s.astype(str).str.strip().str.lower().isin(["true", "1", "t"])

def parse_int_count_ge1(s: pd.Series) -> pd.Series:
    num = pd.to_numeric(s, errors="raise")
    assert np.all(num == np.floor(num)) and num.min() >= 0, "Expected non-negative integer count"
    return num >= 1

# ==============================================================================
# 1. SYNTHETIC LOCAL PREFLIGHT (NO REAL STUDY DATA READ)
# ==============================================================================
syn_t_counts = pd.Series([0, 1, 2, 3])
syn_ge1 = parse_int_count_ge1(syn_t_counts).tolist()
assert syn_ge1 == [False, True, True, True], f"Integer count gate failed: {syn_ge1}"
try:
    parse_bool_strict(syn_t_counts)
    raise RuntimeError("parse_bool_strict should have rejected 0/1/2/3 integer count column!")
except AssertionError:
    pass

dump(R / "local_preflight.json", {
    "status": "LOCAL_PREFLIGHT_PASS",
    "real_data_read": False,
    "python": platform.python_version(),
    "numpy": np.__version__,
    "pandas": pd.__version__,
    "verified_integer_count_gate_0123": syn_ge1,
    "verified_strict_bool_rejects_integer_counts": True,
})

# ==============================================================================
# 2. LOAD RAW GSE222318 TABLES & VERIFY T_marker_detected == (CD3D>0)+(CD3E>0)+(TRAC>0)
# ==============================================================================
j222 = pd.read_csv(ROOT / "results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/remote_export/IDENTITY_LOCAL_FINAL_COLLECTION_01/tables/IDENTITY_STATE_TCR_JOIN.csv")
m222 = pd.read_csv(ROOT / "results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/remote_export/IDENTITY_LOCAL_FINAL_COLLECTION_01/tables/MARKER_COUNTS.csv")
tcr_br = pd.read_csv(ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/tables/TCR_ALL_RNA_BRIDGE.csv")
umap_t = pd.read_csv(ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/tables/T_SUBSET_UMAP.csv").rename(columns={"Unnamed: 0": "cell"})

df = j222.merge(m222, on="cell", how="inner", validate="one_to_one")
df = df.merge(
    tcr_br[["author_cell_key", "cdr3_aa", "paired_identity", "native_clonotype_ids"]],
    left_on="cell", right_on="author_cell_key", how="left"
)
df = df.merge(umap_t, on="cell", how="left")
assert len(df) == 2190

# Verify exact identity of integer count column T_marker_detected
t_raw_int = pd.to_numeric(df["T_marker_detected"], errors="raise").astype(int)
recalc_t = ((df["CD3D"] > 0).astype(int) + (df["CD3E"] > 0).astype(int) + (df["TRAC"] > 0).astype(int))
assert (t_raw_int == recalc_t).all(), "T_marker_detected does not match (CD3D>0)+(CD3E>0)+(TRAC>0)"
df["T_marker_count_0to3"] = t_raw_int
df["T_marker_any_ge1"] = parse_int_count_ge1(t_raw_int)

# Strictly parse true boolean columns (will assert if any non-bool appears!)
for bcol in ["broad_CD8", "strict_CD8", "in_original_1331", "paired", "CD4_multimarker_conflict", "gamma_delta_conflict"]:
    df[bcol] = parse_bool_strict(df[bcol])

# Fixed Tier 1 Luo_Pure_CD8AB gate (using T_marker_count_0to3 >= 1)
df["Luo_Pure_CD8AB_v2"] = (
    df["T_marker_any_ge1"] &
    ((df["CD8A"] > 0) | (df["CD8B"] > 0)) &
    (df["CD4"] == 0) &
    (~df["CD4_multimarker_conflict"]) &
    (~df["gamma_delta_conflict"])
)
# Also track exact old buggy mask purely for transparent before/after diff accounting
df["Luo_Pure_CD8AB_old_buggy"] = (
    (df["T_marker_count_0to3"] == 1) &
    ((df["CD8A"] > 0) | (df["CD8B"] > 0)) &
    (df["CD4"] == 0) &
    (~df["CD4_multimarker_conflict"]) &
    (~df["gamma_delta_conflict"])
)
assert int((df["Luo_Pure_CD8AB_old_buggy"] & df["paired"]).sum()) == 103
assert int((df["Luo_Pure_CD8AB_v2"] & df["paired"]).sum()) == 737

# Functional states (identical biology definition as v1, kept fixed for clean before/after comparison)
is_cyto = (df["GZMB"] > 0) | (df["PRF1"] > 0) | (df["GNLY"] > 0)
is_stem_mem = (~is_cyto) & ((df["TCF7"] > 0) | (df["LEF1"] > 0) | (df["CCR7"] > 0) | (df["SELL"] > 0) | (df["IL7R"] > 0))
df["luo_tcr_state3"] = np.where(
    is_stem_mem, "S1_TCF7_IL7R_StemMemory",
    np.where(is_cyto, "S3_GZMB_PRF1_Cytotoxic", "S2_Transitional_Activated")
)
df["strict_TCF7_LEF1_CCR7_SELL_noncyto"] = (~is_cyto) & ((df["TCF7"] > 0) | (df["LEF1"] > 0) | (df["CCR7"] > 0) | (df["SELL"] > 0))
df["strict_TCF7_only_noncyto"] = (~is_cyto) & (df["TCF7"] > 0)

# Save full corrected cell table
df.to_csv(R / "L2_GSE222318_cells_annotated_with_TCR_v2.csv.gz", index=False, compression="gzip")

# ==============================================================================
# 3. RECOMPUTE CLONAL SHARING, STARTRAC, & 10,000-ITERATION PERMUTATION ACROSS ALL 4 TIERS
# ==============================================================================
st_order = ["S1_TCF7_IL7R_StemMemory", "S2_Transitional_Activated", "S3_GZMB_PRF1_Cytotoxic"]

def evaluate_tier(sub_df: pd.DataFrame, tier_name: str, clone_col: str = "clone_id", n_perm: int = 10000):
    paired_sub = sub_df[sub_df[clone_col].notna() & (sub_df[clone_col].astype(str) != "")].copy().reset_index(drop=True)
    clones = paired_sub[clone_col].astype(str).to_numpy()
    states = paired_sub["luo_tcr_state3"].to_numpy()
    u_clones, counts = np.unique(clones, return_counts=True)
    c_sets = {s: set(clones[states == s]) for s in st_order}

    # STARTRAC-expa & STARTRAC-tran (Bhattacharyya overlap)
    c_tab = pd.crosstab(clones, states).reindex(columns=st_order, fill_value=0)
    tot_c = c_tab.sum(axis=1)
    exp_tab = c_tab[tot_c >= 2]

    expa = {}
    for st in st_order:
        v = c_tab[st].to_numpy()
        v = v[v > 0]
        nt = v.sum()
        p = v / nt
        h = -np.sum(p * np.log2(p))
        expa[st] = round(float(1.0 - h / max(np.log2(nt), 1e-6)), 4) if nt > 1 else 0.0

    # Strict expanded clone sharing metrics
    exp_s1 = exp_tab[exp_tab["S1_TCF7_IL7R_StemMemory"] > 0]
    exp_s1_s3 = int((exp_s1["S3_GZMB_PRF1_Cytotoxic"] > 0).sum())
    exp_s1_any = int(((exp_s1["S2_Transitional_Activated"] + exp_s1["S3_GZMB_PRF1_Cytotoxic"]) > 0).sum())

    # Strict TCF7-positive (non-cytotoxic) expanded clone bridging to S3
    g_clone = paired_sub.groupby(clone_col)
    n_exp_strict4, n_exp_strict4_s3 = 0, 0
    n_exp_tcf7noncyto, n_exp_tcf7noncyto_s3 = 0, 0
    n_exp_tcf7any, n_exp_tcf7any_s3 = 0, 0
    for cid, g in g_clone:
        if len(g) < 2:
            continue
        has_s3 = bool((g["luo_tcr_state3"] == "S3_GZMB_PRF1_Cytotoxic").any())
        if g["strict_TCF7_LEF1_CCR7_SELL_noncyto"].any():
            n_exp_strict4 += 1
            if has_s3:
                n_exp_strict4_s3 += 1
        if g["strict_TCF7_only_noncyto"].any():
            n_exp_tcf7noncyto += 1
            if has_s3:
                n_exp_tcf7noncyto_s3 += 1
        if (g["TCF7"] > 0).any():
            n_exp_tcf7any += 1
            if has_s3:
                n_exp_tcf7any_s3 += 1

    # 10,000-iteration panmictic permutation (Phipson-Smyth (ge+1)/(n_perm+1))
    rng = np.random.default_rng(SEED)
    pairs = [
        ("S1_TCF7_IL7R_StemMemory", "S3_GZMB_PRF1_Cytotoxic"),
        ("S1_TCF7_IL7R_StemMemory", "S2_Transitional_Activated"),
        ("S2_Transitional_Activated", "S3_GZMB_PRF1_Cytotoxic"),
    ]
    state_int = pd.Categorical(states, categories=st_order).codes
    clone_int = pd.Categorical(clones, categories=u_clones).codes
    n_c = len(u_clones)
    null_cnts = {p: np.zeros(n_perm, dtype=np.int32) for p in pairs}
    for it in range(n_perm):
        ps = rng.permutation(state_int)
        h0 = np.bincount(clone_int[ps == 0], minlength=n_c) > 0
        h1 = np.bincount(clone_int[ps == 1], minlength=n_c) > 0
        h2 = np.bincount(clone_int[ps == 2], minlength=n_c) > 0
        null_cnts[pairs[0]][it] = int(np.sum(h0 & h2))
        null_cnts[pairs[1]][it] = int(np.sum(h0 & h1))
        null_cnts[pairs[2]][it] = int(np.sum(h1 & h2))

    pair_rows = []
    startrac_rows = []
    for a, b in pairs:
        inter = c_sets[a] & c_sets[b]
        union = c_sets[a] | c_sets[b]
        sh_a = int(np.sum((states == a) & np.isin(clones, list(inter))))
        sh_b = int(np.sum((states == b) & np.isin(clones, list(inter))))
        va = np.bincount(clone_int[state_int == st_order.index(a)], minlength=n_c).astype(float)
        vb = np.bincount(clone_int[state_int == st_order.index(b)], minlength=n_c).astype(float)
        pa = va / max(va.sum(), 1.0)
        pb = vb / max(vb.sum(), 1.0)
        mh = (2.0 * np.sum(pa * pb)) / max(np.sum(pa**2) + np.sum(pb**2), 1e-12)
        p_tran = float(np.sum(np.sqrt(pa * pb)))
        nv = null_cnts[(a, b)]
        p_ge = float((np.sum(nv >= len(inter)) + 1) / (n_perm + 1))
        p_le = float((np.sum(nv <= len(inter)) + 1) / (n_perm + 1))
        pair_rows.append({
            "lineage_tier": tier_name,
            "clone_definition": clone_col,
            "total_paired_cells": len(paired_sub),
            "total_unique_clonotypes": n_c,
            "expanded_clonotypes_ge2": int(np.sum(counts >= 2)),
            "state_A": a,
            "state_B": b,
            "cells_A": int((states == a).sum()),
            "cells_B": int((states == b).sum()),
            "clonotypes_A": len(c_sets[a]),
            "clonotypes_B": len(c_sets[b]),
            "shared_clonotypes": len(inter),
            "shared_cells_in_A": sh_a,
            "shared_cells_in_B": sh_b,
            "pct_of_A_clones_shared_with_B": round(len(inter) / max(len(c_sets[a]), 1) * 100.0, 2),
            "pct_of_A_cells_in_shared_clones": round(sh_a / max(int((states == a).sum()), 1) * 100.0, 2),
            "jaccard_index": round(len(inter) / max(len(union), 1), 4),
            "morisita_horn_overlap": round(float(mh), 4),
            "panmictic_perm_expected_mean": round(float(nv.mean()), 2),
            "panmictic_perm_p_ge": round(p_ge, 4),
            "panmictic_perm_p_le": round(p_le, 4),
        })
        startrac_rows.append({
            "lineage_tier": tier_name,
            "paired_cells": len(paired_sub),
            "unique_clones": n_c,
            "expanded_clones_ge2": len(exp_tab),
            "expanded_S1_clones": len(exp_s1),
            "expanded_S1_clones_shared_with_S3": exp_s1_s3,
            "expanded_S1_to_S3_sharing_pct": round(exp_s1_s3 / max(len(exp_s1), 1) * 100.0, 2),
            "expanded_S1_to_AnyEffector_sharing_pct": round(exp_s1_any / max(len(exp_s1), 1) * 100.0, 2),
            "strict4_TCF7_LEF1_CCR7_SELL_noncyto_exp_clones": n_exp_strict4,
            "strict4_to_S3_clones": n_exp_strict4_s3,
            "strict4_to_S3_sharing_pct": round(n_exp_strict4_s3 / max(n_exp_strict4, 1) * 100.0, 2),
            "strict_TCF7only_noncyto_exp_clones": n_exp_tcf7noncyto,
            "strict_TCF7only_noncyto_to_S3_clones": n_exp_tcf7noncyto_s3,
            "strict_TCF7only_noncyto_to_S3_sharing_pct": round(n_exp_tcf7noncyto_s3 / max(n_exp_tcf7noncyto, 1) * 100.0, 2),
            "any_TCF7pos_exp_clones": n_exp_tcf7any,
            "any_TCF7pos_to_S3_clones": n_exp_tcf7any_s3,
            "any_TCF7pos_to_S3_sharing_pct": round(n_exp_tcf7any_s3 / max(n_exp_tcf7any, 1) * 100.0, 2),
            "STARTRAC_expa_S1": expa["S1_TCF7_IL7R_StemMemory"],
            "STARTRAC_expa_S2": expa["S2_Transitional_Activated"],
            "STARTRAC_expa_S3": expa["S3_GZMB_PRF1_Cytotoxic"],
            "pair": f"{a} <-> {b}",
            "STARTRAC_pIndex_tran": round(p_tran, 4),
        })
    return pd.DataFrame(pair_rows), pd.DataFrame(startrac_rows), paired_sub

tiers = [
    ("Tier1_Luo_Pure_CD8AB_Paired_737", df[df["Luo_Pure_CD8AB_v2"] & df["paired"]]),
    ("Tier2_Broad_CD8_Paired_324", df[df["broad_CD8"] & df["paired"]]),
    ("Tier3_Strict_CD8_Paired_264", df[df["strict_CD8"] & df["paired"]]),
    ("Tier4_Original_CD8_Paired_849", df[df["in_original_1331"] & df["paired"]]),
]

all_pair, all_st = [], []
tier1_df = None
for t_nm, t_sub in tiers:
    p_df, st_df, p_cells = evaluate_tier(t_sub, t_nm, "clone_id", n_perm=10000)
    all_pair.append(p_df)
    all_st.append(st_df)
    if t_nm == "Tier1_Luo_Pure_CD8AB_Paired_737":
        tier1_df = p_cells
        p_trb, _, _ = evaluate_tier(t_sub, t_nm + "_TRB_only", "trb_clone_id", n_perm=5000)
        all_pair.append(p_trb)

tcr_pair_df = pd.concat(all_pair, ignore_index=True)
tcr_st_df = pd.concat(all_st, ignore_index=True)
tcr_pair_df.to_csv(T / "L2_GSE222318_TCR_clonal_sharing_across_tiers_v2.csv", index=False, encoding="utf-8-sig")
tcr_st_df.to_csv(T / "L2_GSE222318_STARTRAC_expansion_and_transition_v2.csv", index=False, encoding="utf-8-sig")

# Export corrected expanded & bridging CDR3 clonotype ledger for fixed Tier 1 (737) & Tier 4 (849)
bridging_rows = []
for t_nm, sub_d in [("Tier1_Luo_Pure_CD8AB_737", tier1_df), ("Tier4_Original_CD8_849", df[df["in_original_1331"] & df["paired"]])]:
    for cid, g in sub_d.groupby("clone_id"):
        if len(g) < 2:
            continue
        vc = g["luo_tcr_state3"].value_counts().to_dict()
        n1 = int(vc.get("S1_TCF7_IL7R_StemMemory", 0))
        n2 = int(vc.get("S2_Transitional_Activated", 0))
        n3 = int(vc.get("S3_GZMB_PRF1_Cytotoxic", 0))
        bridging_rows.append({
            "tier": t_nm,
            "clone_id": cid,
            "native_clonotype": str(g["native_clonotype_ids"].dropna().iloc[0]) if g["native_clonotype_ids"].notna().any() else "",
            "cdr3_aa": str(g["cdr3_aa"].dropna().iloc[0]) if g["cdr3_aa"].notna().any() else "",
            "paired_VJ_nt": str(g["paired_identity"].dropna().iloc[0]) if g["paired_identity"].notna().any() else "",
            "total_cells": len(g),
            "n_states_spanned": len(vc),
            "S1_TCF7_IL7R_StemMemory_cells": n1,
            "S2_Transitional_Activated_cells": n2,
            "S3_GZMB_PRF1_Cytotoxic_cells": n3,
            "strict4_TCF7_LEF1_CCR7_SELL_noncyto_cells": int(g["strict_TCF7_LEF1_CCR7_SELL_noncyto"].sum()),
            "strict_TCF7_only_noncyto_cells": int(g["strict_TCF7_only_noncyto"].sum()),
            "TCF7_any_pos_cells": int((g["TCF7"] > 0).sum()),
            "bridges_S1_to_S3": bool(n1 > 0 and n3 > 0),
            "bridges_strict_TCF7_noncyto_to_S3": bool(g["strict_TCF7_only_noncyto"].any() and n3 > 0),
        })
pd.DataFrame(bridging_rows).sort_values(["tier", "bridges_S1_to_S3", "total_cells"], ascending=[True, False, False]).to_csv(
    T / "L2_GSE222318_expanded_and_bridging_TCR_clones_CDR3_v2.csv", index=False, encoding="utf-8-sig"
)

# ==============================================================================
# 4. BUILD CLEAN S5 ERRATA AUDIT TABLE (TRUE T-GENE ZERO RATE, NO FALSE 64.1% DROPOUT, NO HARDCODED <1e-20)
# ==============================================================================
t1_clones_v2 = set(tier1_df["clone_id"].dropna())
same_clone_t4 = df[df["in_original_1331"] & df["paired"] & df["clone_id"].isin(t1_clones_v2)]
true_t0_count = int((same_clone_t4["T_marker_count_0to3"] == 0).sum())
true_t0_pct = round(100.0 * true_t0_count / len(same_clone_t4), 2)
true_cd8_0_count = int((~((same_clone_t4["CD8A"] > 0) | (same_clone_t4["CD8B"] > 0))).sum())
true_cd8_0_pct = round(100.0 * true_cd8_0_count / len(same_clone_t4), 2)

s5_rows = []
for tier_nm in [
    "Tier1_Luo_Pure_CD8AB_Paired_737",
    "Tier3_Strict_CD8_Paired_264",
    "Tier2_Broad_CD8_Paired_324",
    "Tier4_Original_CD8_Paired_849",
]:
    r_p = tcr_pair_df[(tcr_pair_df["lineage_tier"] == tier_nm) & (tcr_pair_df["clone_definition"] == "clone_id") &
                      (tcr_pair_df["state_A"] == "S1_TCF7_IL7R_StemMemory") & (tcr_pair_df["state_B"] == "S3_GZMB_PRF1_Cytotoxic")].iloc[0]
    r_s = tcr_st_df[(tcr_st_df["lineage_tier"] == tier_nm) & (tcr_st_df["pair"] == "S1_TCF7_IL7R_StemMemory <-> S3_GZMB_PRF1_Cytotoxic")].iloc[0]
    s5_rows.append({
        "lesion_sample_unit": "GSE222318_AZ_AT3 (N=1 human ascending thoracic aortic lesion)",
        "lineage_tier": tier_nm,
        "paired_TRA_TRB_cells": int(r_p["total_paired_cells"]),
        "unique_clonotypes": int(r_p["total_unique_clonotypes"]),
        "expanded_clones_ge2": int(r_p["expanded_clonotypes_ge2"]),
        "expanded_S1_StemMemory_clones": int(r_s["expanded_S1_clones"]),
        "shared_S1_and_S3_Cytotoxic_clones": int(r_p["shared_clonotypes"]),
        "expanded_S1_to_S3_sharing_pct": float(r_s["expanded_S1_to_S3_sharing_pct"]),
        "strict4_noncyto_exp_clones": int(r_s["strict4_TCF7_LEF1_CCR7_SELL_noncyto_exp_clones"]),
        "strict4_noncyto_to_S3_clones": int(r_s["strict4_to_S3_clones"]),
        "strict4_noncyto_to_S3_pct": float(r_s["strict4_to_S3_sharing_pct"]),
        "strict_TCF7only_noncyto_exp_clones": int(r_s["strict_TCF7only_noncyto_exp_clones"]),
        "strict_TCF7only_noncyto_to_S3_clones": int(r_s["strict_TCF7only_noncyto_to_S3_clones"]),
        "strict_TCF7only_noncyto_to_S3_pct": float(r_s["strict_TCF7only_noncyto_to_S3_sharing_pct"]),
        "STARTRAC_tran_S1_S3": float(r_s["STARTRAC_pIndex_tran"]),
        "panmictic_perm_expected_shared_clones": float(r_p["panmictic_perm_expected_mean"]),
        "panmictic_perm_p_ge": float(r_p["panmictic_perm_p_ge"]),
        "panmictic_perm_p_le": float(r_p["panmictic_perm_p_le"]),
        "true_3gene_CD3_TRAC_allzero_in_T1clones_pct": true_t0_pct,
        "true_CD8AB_allzero_in_T1clones_pct": true_cd8_0_pct,
        "retraction_and_scope_note": "Retracts v1 buggy Tier 1 (103 cells), false 64.1% dropout artifact, and hardcoded <1e-20 string. Descriptive single-lesion (N=1) somatic clonal overlap across states; panmictic permutation tests free within-clone mixing, NOT separate-lineage rejection; cross-sectional snapshot cannot prove unidirectional S1->S3 differentiation.",
    })
pd.DataFrame(s5_rows).to_csv(T / "S5_GSE222318_TCR_SingleLesion_Errata_v2.csv", index=False, encoding="utf-8-sig")

t1_s5 = s5_rows[0]
dump(R / "local_tcr_errata_v2_done.json", {
    "status": "LOCAL_TCR_ERRATA_V2_COMPLETE",
    "T_marker_detected_raw_distribution": t_raw_int.value_counts().sort_index().to_dict(),
    "old_buggy_Tier1_paired_cells": 103,
    "fixed_v2_Tier1_paired_cells": int(t1_s5["paired_TRA_TRB_cells"]),
    "fixed_v2_Tier1_unique_clones": int(t1_s5["unique_clonotypes"]),
    "fixed_v2_Tier1_expanded_S1_to_S3": f"{t1_s5['shared_S1_and_S3_Cytotoxic_clones']}/{t1_s5['expanded_S1_StemMemory_clones']} ({t1_s5['expanded_S1_to_S3_sharing_pct']}%)",
    "fixed_v2_Tier1_strict_TCF7only_noncyto_to_S3": f"{t1_s5['strict_TCF7only_noncyto_to_S3_clones']}/{t1_s5['strict_TCF7only_noncyto_exp_clones']} ({t1_s5['strict_TCF7only_noncyto_to_S3_pct']}%)",
    "fixed_v2_Tier1_STARTRAC_tran_S1_S3": t1_s5["STARTRAC_tran_S1_S3"],
    "fixed_v2_Tier1_panmictic_expected_vs_obs": f"obs={t1_s5['shared_S1_and_S3_Cytotoxic_clones']} vs exp={t1_s5['panmictic_perm_expected_shared_clones']} (p_ge={t1_s5['panmictic_perm_p_ge']}, p_le={t1_s5['panmictic_perm_p_le']})",
    "true_3gene_allzero_in_726_same_clone_cells": f"{true_t0_count}/{len(same_clone_t4)} ({true_t0_pct}%)",
    "true_CD8AB_allzero_in_726_same_clone_cells": f"{true_cd8_0_count}/{len(same_clone_t4)} ({true_cd8_0_pct}%)",
})
print(json.dumps(json.loads((R / "local_tcr_errata_v2_done.json").read_text(encoding="utf-8")), ensure_ascii=False, indent=2))
