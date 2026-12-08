"""LUO_CLOSURE_ERRATA_v4/run01 — Surgical 4-Item Final Closure:
Preserves v1, v2, v3, frozen inputs, and AGENTS.md untouched.
1. Synthetic preflight (real_data_read = false).
2. Fix #1 (TRB single-chain): Restore frozen trb_clone_id (V+J+CDR3nt -> 358 clones, 47/56, STARTRAC=0.323317)
   WITHOUT overwriting it, and list TRB CDR3aa separately as exploratory sensitivity (353 clones, 49/57, 0.334362).
3. Fix #2 (C2b full-precision thresholds): Programmatically verify exact applied_CLR thresholds from
   M1_CITEseq_GMM_thresholds.csv (2.05731427857875 / 1.94781289915037 -> exact 704/704 match vs rounded 702
   dropping 2 sample50 boundary cells; C2a=1,449 = 750 double-low + 699 single-positive) and export E1_v4.
4. Fix #3 (Fig05_v4): Re-render Fig05 with dynamically computed exact counts on Panels A/B/C
   (Panel A: Donor n=4, NICM n=8, ICM n=11; KW P=0.0104 on n=23 vs Unique-22 HF-only MI OLS n=15, P=0.160).
"""
from pathlib import Path
import sys
import json
import shutil

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

R = ROOT / "results/LUO_CLOSURE_ERRATA_v4/run01"
T = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v4"
F = ROOT / "results/figures/LUO_CLOSURE_ERRATA_v4"
for p in (R, T, F):
    p.mkdir(parents=True, exist_ok=True)

T_V1_DISC = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"
SEED = 20261124

def dump(p: Path, obj) -> None:
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")

# Snapshot administrative_before/
adm_before = R / "administrative_before"
adm_before.mkdir(exist_ok=True)
for fn in ["AGENTS.md", "PROJECT_CURRENT.md", "STATUS.md"]:
    shutil.copy2(ROOT / fn, adm_before / fn)

# Official Zhang et al. Nature 2018 STARTRAC formulas + Bhattacharyya overlap
def startrac_expa_author(counts_vec: np.ndarray) -> float:
    v = np.asarray(counts_vec, dtype=float)
    v = v[v > 0]
    if len(v) <= 1:
        return 0.0
    p = v / v.sum()
    return float(1.0 - (-np.sum(p * np.log2(p))) / np.log2(len(v)))

def legacy_cellnorm_expa(counts_vec: np.ndarray) -> float:
    v = np.asarray(counts_vec, dtype=float)
    v = v[v > 0]
    nt = float(v.sum())
    if nt <= 1.0:
        return 0.0
    p = v / nt
    return float(1.0 - (-np.sum(p * np.log2(p))) / np.log2(nt))

def startrac_pindex_tran_author(va: np.ndarray, vb: np.ndarray) -> float:
    va, vb = np.asarray(va, dtype=float), np.asarray(vb, dtype=float)
    ab = va + vb
    nz = ab > 0
    if not np.any(nz):
        return 0.0
    pa_t, pb_t = va[nz] / ab[nz], vb[nz] / ab[nz]
    h_t = np.zeros_like(pa_t)
    h_t[pa_t > 0] -= pa_t[pa_t > 0] * np.log2(pa_t[pa_t > 0])
    h_t[pb_t > 0] -= pb_t[pb_t > 0] * np.log2(pb_t[pb_t > 0])
    return float(np.sum((ab[nz] / ab[nz].sum()) * h_t))

def bhattacharyya_overlap(va: np.ndarray, vb: np.ndarray) -> float:
    va, vb = np.asarray(va, dtype=float), np.asarray(vb, dtype=float)
    if va.sum() <= 0 or vb.sum() <= 0:
        return 0.0
    return float(np.sum(np.sqrt((va / va.sum()) * (vb / vb.sum()))))

# ==============================================================================
# PHASE 1: SYNTHETIC PREFLIGHT (NO REAL STUDY DATA READ)
# ==============================================================================
syn_a, syn_b = np.array([5.0, 5.0, 10.0, 0.0]), np.array([5.0, 5.0, 0.0, 10.0])
assert abs(startrac_pindex_tran_author(syn_a, syn_b) - 0.5) < 1e-12
# Verify dynamic threshold precision check on synthetic boundary values
syn_cd69 = np.array([2.0575, 2.0580, 2.0650, 1.8000])
syn_cd95 = np.array([1.9480, 1.9490, 2.1000, 2.2000])
assert int(((syn_cd69 >= 2.05731427857875) & (syn_cd95 >= 1.94781289915037)).sum()) == 3
assert int(((syn_cd69 >= 2.06) & (syn_cd95 >= 1.95)).sum()) == 1
dump(R / "local_preflight.json", {
    "status": "LOCAL_PREFLIGHT_PASS",
    "real_data_read": False,
    "synthetic_STARTRAC_tran": 0.5,
    "synthetic_boundary_precision_check_ok": True,
})

# ==============================================================================
# FIX #1: RESTORE FROZEN TRB (V+J+CDR3nt) & SEPARATE TRB CDR3aa EXPLORATORY
# ==============================================================================
tcr_dir = ROOT / "results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/remote_export/IDENTITY_LOCAL_FINAL_COLLECTION_01/tables"
j222 = pd.read_csv(tcr_dir / "IDENTITY_STATE_TCR_JOIN.csv", low_memory=False)
m222 = pd.read_csv(tcr_dir / "MARKER_COUNTS.csv", low_memory=False)
tcr_br = pd.read_csv(ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/tables/TCR_ALL_RNA_BRIDGE.csv", low_memory=False)

df = j222.merge(m222, on="cell", how="inner", validate="one_to_one")
df = df.merge(
    tcr_br[["author_cell_key", "cdr3_aa", "paired_identity", "native_clonotype_ids"]],
    left_on="cell", right_on="author_cell_key", how="left"
)
assert len(df) == 2190

def parse_bool_strict(s: pd.Series) -> pd.Series:
    u = set(s.dropna().astype(str).str.strip().str.lower().unique())
    assert u <= {"true", "false", "1", "0", "t", "f"}
    return s.astype(str).str.strip().str.lower().isin(["true", "1", "t"])

for bcol in ["broad_CD8", "strict_CD8", "in_original_1331", "paired", "CD4_multimarker_conflict", "gamma_delta_conflict"]:
    df[bcol] = parse_bool_strict(df[bcol])

t_raw_int = pd.to_numeric(df["T_marker_detected"], errors="raise").astype(int)
assert (t_raw_int == ((df["CD3D"] > 0).astype(int) + (df["CD3E"] > 0).astype(int) + (df["TRAC"] > 0).astype(int))).all()
df["T_marker_count_0to3"] = t_raw_int

# KEEP FROZEN trb_clone_id (V+J+CDR3nt) UNTOUCHED! Put CDR3aa in a distinct column!
assert df["trb_clone_id"].dropna().str.startswith("AZ-AT3|TRB|").all()
df["trb_cdr3_aa_key"] = df["cdr3_aa"].fillna("").astype(str).apply(
    lambda s: ";".join(sorted([p for p in s.split(";") if p.startswith("TRB:")])) or np.nan
)

df["has_cyto3"] = (df["GZMB"] > 0) | (df["PRF1"] > 0) | (df["GNLY"] > 0)
df["has_stem5"] = (df["TCF7"] > 0) | (df["LEF1"] > 0) | (df["CCR7"] > 0) | (df["SELL"] > 0) | (df["IL7R"] > 0)
df["luo_tcr_state3"] = np.where(
    df["has_cyto3"], "S3_GZMB_PRF1_Cytotoxic",
    np.where(df["has_stem5"], "S1_TCF7_IL7R_StemMemory", "S2_Transitional_Activated")
)
df["strict_4gene_noncyto"] = (~df["has_cyto3"]) & ((df["TCF7"] > 0) | (df["LEF1"] > 0) | (df["CCR7"] > 0) | (df["SELL"] > 0))
df["strict_TCF7only_noncyto"] = (~df["has_cyto3"]) & (df["TCF7"] > 0)

df["Luo_Pure_CD8AB_v2"] = (
    (df["T_marker_count_0to3"] >= 1) & ((df["CD8A"] > 0) | (df["CD8B"] > 0)) &
    (df["CD4"] == 0) & (~df["CD4_multimarker_conflict"]) & (~df["gamma_delta_conflict"])
)
df["Old_Buggy_v1_Gate_103"] = (
    (df["T_marker_count_0to3"] == 1) & ((df["CD8A"] > 0) | (df["CD8B"] > 0)) &
    (df["CD4"] == 0) & (~df["CD4_multimarker_conflict"]) & (~df["gamma_delta_conflict"])
)
assert int((df["Luo_Pure_CD8AB_v2"] & df["paired"]).sum()) == 737
assert int((df["Old_Buggy_v1_Gate_103"] & df["paired"]).sum()) == 103

st_order = ["S1_TCF7_IL7R_StemMemory", "S2_Transitional_Activated", "S3_GZMB_PRF1_Cytotoxic"]
pairs = [
    ("S1_TCF7_IL7R_StemMemory", "S3_GZMB_PRF1_Cytotoxic"),
    ("S1_TCF7_IL7R_StemMemory", "S2_Transitional_Activated"),
    ("S2_Transitional_Activated", "S3_GZMB_PRF1_Cytotoxic"),
]

def evaluate_tier_v4(sub_df: pd.DataFrame, tier_name: str, clone_col: str, clone_desc: str, n_perm: int = 10000):
    paired_sub = sub_df[sub_df[clone_col].notna()].copy()
    clones = paired_sub[clone_col].to_numpy()
    states = paired_sub["luo_tcr_state3"].to_numpy()
    u_clones, counts = np.unique(clones, return_counts=True)
    n_c = len(u_clones)

    tab = pd.crosstab(paired_sub[clone_col], paired_sub["luo_tcr_state3"]).reindex(columns=st_order, fill_value=0)
    exp_tab = tab[tab.sum(axis=1) >= 2]
    exp_s1 = exp_tab[exp_tab["S1_TCF7_IL7R_StemMemory"] > 0]
    exp_s1_s3 = int((exp_s1["S3_GZMB_PRF1_Cytotoxic"] > 0).sum())
    exp_s1_any = int(((exp_s1["S2_Transitional_Activated"] + exp_s1["S3_GZMB_PRF1_Cytotoxic"]) > 0).sum())

    n_s4, n_s4_s3, n_t1, n_t1_s3, n_ta, n_ta_s3 = 0, 0, 0, 0, 0, 0
    for cid, g in paired_sub.groupby(clone_col):
        if len(g) < 2:
            continue
        has_s3 = bool((g["luo_tcr_state3"] == "S3_GZMB_PRF1_Cytotoxic").any())
        if g["strict_4gene_noncyto"].any():
            n_s4 += 1; n_s4_s3 += int(has_s3)
        if g["strict_TCF7only_noncyto"].any():
            n_t1 += 1; n_t1_s3 += int(has_s3)
        if (g["TCF7"] > 0).any():
            n_ta += 1; n_ta_s3 += int(has_s3)

    expa_auth = {st: round(startrac_expa_author(tab[st].to_numpy(dtype=float)), 4) for st in st_order}
    expa_leg = {st: round(legacy_cellnorm_expa(tab[st].to_numpy(dtype=float)), 4) for st in st_order}

    rng = np.random.default_rng(SEED)
    state_int = pd.Categorical(states, categories=st_order).codes
    clone_int = pd.Categorical(clones, categories=u_clones).codes
    c_sets = {st: set(clones[states == st]) for st in st_order}
    null_cnts = {p: np.zeros(n_perm, dtype=np.int32) for p in pairs}
    for it in range(n_perm):
        ps = rng.permutation(state_int)
        h0 = np.bincount(clone_int[ps == 0], minlength=n_c) > 0
        h1 = np.bincount(clone_int[ps == 1], minlength=n_c) > 0
        h2 = np.bincount(clone_int[ps == 2], minlength=n_c) > 0
        null_cnts[pairs[0]][it] = int(np.sum(h0 & h2))
        null_cnts[pairs[1]][it] = int(np.sum(h0 & h1))
        null_cnts[pairs[2]][it] = int(np.sum(h1 & h2))

    pair_rows, st_rows = [], []
    for a, b in pairs:
        va, vb = tab[a].to_numpy(dtype=float), tab[b].to_numpy(dtype=float)
        inter, union = c_sets[a] & c_sets[b], c_sets[a] | c_sets[b]
        sh_a = int(np.sum((states == a) & np.isin(clones, list(inter))))
        sh_b = int(np.sum((states == b) & np.isin(clones, list(inter))))
        pa, pb = va / max(va.sum(), 1.0), vb / max(vb.sum(), 1.0)
        mh = (2.0 * np.sum(pa * pb)) / max(np.sum(pa**2) + np.sum(pb**2), 1e-12)
        tran_auth = startrac_pindex_tran_author(va, vb)
        bhatt_val = bhattacharyya_overlap(va, vb)
        nv = null_cnts[(a, b)]
        p_ge = float((np.sum(nv >= len(inter)) + 1) / (n_perm + 1))
        p_le = float((np.sum(nv <= len(inter)) + 1) / (n_perm + 1))

        pair_rows.append({
            "lineage_tier": tier_name, "clone_column": clone_col, "clone_key_definition": clone_desc,
            "total_paired_cells": len(paired_sub), "total_unique_clonotypes": n_c,
            "expanded_clonotypes_ge2": int(np.sum(counts >= 2)),
            "state_A": a, "state_B": b, "cells_A": int((states == a).sum()), "cells_B": int((states == b).sum()),
            "clonotypes_A": len(c_sets[a]), "clonotypes_B": len(c_sets[b]),
            "shared_clonotypes": len(inter), "shared_cells_in_A": sh_a, "shared_cells_in_B": sh_b,
            "pct_of_A_clones_shared_with_B": round(len(inter) / max(len(c_sets[a]), 1) * 100.0, 2),
            "pct_of_A_cells_in_shared_clones": round(sh_a / max(int((states == a).sum()), 1) * 100.0, 2),
            "jaccard_index": round(len(inter) / max(len(union), 1), 4),
            "morisita_horn_overlap": round(float(mh), 4),
            "STARTRAC_pIndex_tran_author_formula": round(tran_auth, 6),
            "Bhattacharyya_overlap_coef": round(bhatt_val, 6),
            "panmictic_perm_expected_mean": round(float(nv.mean()), 4),
            "panmictic_perm_p_ge": round(p_ge, 4), "panmictic_perm_p_le": round(p_le, 4),
        })
        st_rows.append({
            "lineage_tier": tier_name, "clone_column": clone_col, "clone_key_definition": clone_desc,
            "paired_cells": len(paired_sub), "unique_clones": n_c, "expanded_clones_ge2": len(exp_tab),
            "expanded_S1_clones": len(exp_s1), "expanded_S1_clones_shared_with_S3": exp_s1_s3,
            "expanded_S1_to_S3_sharing_pct": round(exp_s1_s3 / max(len(exp_s1), 1) * 100.0, 2),
            "expanded_S1_to_AnyEffector_sharing_pct": round(exp_s1_any / max(len(exp_s1), 1) * 100.0, 2),
            "strict4_noncyto_exp_clones": n_s4, "strict4_noncyto_to_S3_clones": n_s4_s3,
            "strict4_noncyto_to_S3_pct": round(n_s4_s3 / max(n_s4, 1) * 100.0, 2),
            "strict_TCF7only_noncyto_exp_clones": n_t1, "strict_TCF7only_noncyto_to_S3_clones": n_t1_s3,
            "strict_TCF7only_noncyto_to_S3_pct": round(n_t1_s3 / max(n_t1, 1) * 100.0, 2),
            "any_TCF7pos_exp_clones": n_ta, "any_TCF7pos_to_S3_clones": n_ta_s3,
            "any_TCF7pos_to_S3_pct": round(n_ta_s3 / max(n_ta, 1) * 100.0, 2),
            "STARTRAC_expa_author_S1": expa_auth["S1_TCF7_IL7R_StemMemory"],
            "STARTRAC_expa_author_S2": expa_auth["S2_Transitional_Activated"],
            "STARTRAC_expa_author_S3": expa_auth["S3_GZMB_PRF1_Cytotoxic"],
            "Legacy_cellnorm_expa_S1": expa_leg["S1_TCF7_IL7R_StemMemory"],
            "Legacy_cellnorm_expa_S2": expa_leg["S2_Transitional_Activated"],
            "Legacy_cellnorm_expa_S3": expa_leg["S3_GZMB_PRF1_Cytotoxic"],
            "pair": f"{a} <-> {b}",
            "STARTRAC_pIndex_tran_author_formula": round(tran_auth, 6),
            "Bhattacharyya_overlap_coef": round(bhatt_val, 6),
        })
    return pd.DataFrame(pair_rows), pd.DataFrame(st_rows)

tiers_v4 = [
    ("Tier1_Luo_Pure_CD8AB_Paired_737", df[df["Luo_Pure_CD8AB_v2"] & df["paired"]], "clone_id", "Primary paired TRA+TRB V+J+CDR3nt (frozen clone_id)", 10000),
    ("Tier1_Luo_Pure_CD8AB_Paired_737_TRB_VJ_CDR3nt_Frozen", df[df["Luo_Pure_CD8AB_v2"] & df["paired"]], "trb_clone_id", "Frozen TRB single-chain V+J+CDR3nt (untouched trb_clone_id)", 5000),
    ("Tier1_Luo_Pure_CD8AB_Paired_737_TRB_CDR3aa_Exploratory", df[df["Luo_Pure_CD8AB_v2"] & df["paired"]], "trb_cdr3_aa_key", "Exploratory TRB single-chain CDR3 amino-acid sequence only", 5000),
    ("Tier3_Strict_CD8_Paired_264", df[df["strict_CD8"] & df["paired"]], "clone_id", "Primary paired TRA+TRB V+J+CDR3nt (frozen clone_id)", 10000),
    ("Tier2_Broad_CD8_Paired_324", df[df["broad_CD8"] & df["paired"]], "clone_id", "Primary paired TRA+TRB V+J+CDR3nt (frozen clone_id)", 10000),
    ("Tier4_Original_CD8_Paired_849", df[df["in_original_1331"] & df["paired"]], "clone_id", "Primary paired TRA+TRB V+J+CDR3nt (frozen clone_id)", 10000),
    ("Legacy_Buggy_v1_Gate_103_CalibrationOnly", df[df["Old_Buggy_v1_Gate_103"] & df["paired"]], "clone_id", "Calibration only: old buggy T_marker_count==1 gate", 2000),
]

all_pair, all_st = [], []
for t_nm, t_df, c_col, c_desc, np_it in tiers_v4:
    p_df, s_df = evaluate_tier_v4(t_df, t_nm, c_col, c_desc, n_perm=np_it)
    all_pair.append(p_df)
    all_st.append(s_df)

pair_v4 = pd.concat(all_pair, ignore_index=True)
st_v4 = pd.concat(all_st, ignore_index=True)
pair_v4.to_csv(T / "L2_GSE222318_TCR_clonal_sharing_across_tiers_v4.csv", index=False, encoding="utf-8-sig")
st_v4.to_csv(T / "L2_GSE222318_STARTRAC_and_Bhattacharyya_v4.csv", index=False, encoding="utf-8-sig")

# Hard assertions matching GPT's independent audit to 6 decimals!
r_main = st_v4[(st_v4["lineage_tier"] == "Tier1_Luo_Pure_CD8AB_Paired_737") & (st_v4["pair"].str.contains("S1.*S3"))].iloc[0]
r_trb_frz = st_v4[(st_v4["lineage_tier"] == "Tier1_Luo_Pure_CD8AB_Paired_737_TRB_VJ_CDR3nt_Frozen") & (st_v4["pair"].str.contains("S1.*S3"))].iloc[0]
r_trb_aa = st_v4[(st_v4["lineage_tier"] == "Tier1_Luo_Pure_CD8AB_Paired_737_TRB_CDR3aa_Exploratory") & (st_v4["pair"].str.contains("S1.*S3"))].iloc[0]

assert int(r_main["unique_clones"]) == 374 and int(r_main["expanded_S1_clones_shared_with_S3"]) == 47 and int(r_main["expanded_S1_clones"]) == 56
assert abs(float(r_main["STARTRAC_pIndex_tran_author_formula"]) - 0.310930) < 1e-5
assert int(r_trb_frz["unique_clones"]) == 358 and int(r_trb_frz["expanded_S1_clones_shared_with_S3"]) == 47 and int(r_trb_frz["expanded_S1_clones"]) == 56
assert abs(float(r_trb_frz["STARTRAC_pIndex_tran_author_formula"]) - 0.323317) < 1e-5
assert int(r_trb_aa["unique_clones"]) == 353 and int(r_trb_aa["expanded_S1_clones_shared_with_S3"]) == 49 and int(r_trb_aa["expanded_S1_clones"]) == 57
assert abs(float(r_trb_aa["STARTRAC_pIndex_tran_author_formula"]) - 0.334362) < 1e-5

# ==============================================================================
# FIX #2: VERIFY FULL-PRECISION C2b THRESHOLDS (704 EXACT) & C2a (750 + 699 = 1,449)
# ==============================================================================
gmm = pd.read_csv(T_V1_DISC / "M1_CITEseq_GMM_thresholds.csv").set_index("marker")
thr_cd69_full = float(gmm.loc["CD69.1_residency", "applied_CLR"])
thr_cd95_full = float(gmm.loc["FAS.1_CD95_memory", "applied_CLR"])
cells_m1 = pd.read_csv(T_V1_DISC / "M1_pure_cells_6state_DPT_and_FACS.csv.gz")
c2_sub = cells_m1[cells_m1["new_cluster"] == "LUO_V1_C2"].copy()
assert len(c2_sub) == 2153

cd69_hi_full = c2_sub["ADT_CD69.1"] >= thr_cd69_full
cd95_hi_full = c2_sub["ADT_FAS.1"] >= thr_cd95_full
c2b_repro_full = cd69_hi_full & cd95_hi_full
c2b_frozen = c2_sub["refined_6state"] == "C2b: Resident Stem-like CD8+ T"
assert int(c2b_repro_full.sum()) == 704 and (c2b_repro_full == c2b_frozen).all()

c2b_rounded = (c2_sub["ADT_CD69.1"] >= 2.06) & (c2_sub["ADT_FAS.1"] >= 1.95)
diff_2 = c2_sub[c2b_repro_full & (~c2b_rounded)]
assert int(c2b_rounded.sum()) == 702 and len(diff_2) == 2 and set(diff_2["sample_batch"]) == {"GSE314596_sample50"}

non_c2b = c2_sub[~c2b_repro_full]
n_dbl_low = int(((non_c2b["ADT_CD69.1"] < thr_cd69_full) & (non_c2b["ADT_FAS.1"] < thr_cd95_full)).sum())
n_single_pos = int(len(non_c2b) - n_dbl_low)
assert len(non_c2b) == 1449 and n_dbl_low == 750 and n_single_pos == 699

e1_v4_rows = [
    {
        "definition_layer": "1. 罗论文人颈动脉图 3.11 原文簇级定义",
        "applicable_cells_and_cohort": "罗学位论文人颈动脉 CD8A+ 重聚类 9 簇中之簇 5（原文观察比例 35.7%）",
        "operational_rule_display": "簇级 TCF7 检出率最高，同时群体表达 CCR7、SELL、CD44",
        "execution_threshold_source_and_exact_values": "原文簇级判别（论文第 32–33 页，PDF 第 48–49 页）；无逐细胞蛋白阈值",
        "interchangeable_with_other_layers": "否（仅作跨队列簇级识别逻辑参照，35.7% 为原队列观察值）",
        "validated_vs_pending": "已核对原文",
    },
    {
        "definition_layer": "2. 本项目冠脉纯 RNA 入口 C2 簇（LUO_CD8AB）",
        "applicable_cells_and_cohort": "GSE314596 26 条人冠脉 16,657 纯 CD8αβ+ 中的 C2（2,440 细胞，14.65%，26/26 检出，25/26 >=10）",
        "operational_rule_display": "沿用罗图 3.11 簇级逻辑：11 簇中 TCF7 检出率最高（65.49%），同时表达 CCR7 (64.51%)、SELL (65.98%)、CD44 (72.17%)",
        "execution_threshold_source_and_exact_values": "results/tables/LUO_PURE_ENTRY_v1/LUO_CD8AB_cluster_summary.csv",
        "interchangeable_with_other_layers": "否（为本项目冠脉纯 RNA 入口簇；原 CD8 UMAP 边界紧密主因未增新对照，仍属未定）",
        "validated_vs_pending": "已验证簇级 marker 与 26 样本复现；UMAP 紧密主因待定，功能性干性待验证",
    },
    {
        "definition_layer": "3. 本项目蛋白质控 + CD69/CD95 辅助细分 C2b（及非 C2b 合并组 C2a）",
        "applicable_cells_and_cohort": "GSE314596 蛋白质控后 15,973 单阳 CD8 中的 C2 (2,153) → C2b (704, 4.41%, 26/26) vs C2a (1,449 = 750 双低 + 699 单阳)",
        "operational_rule_display": "展示约数：C2 内 CD69.1 >= 2.06 且 CD95 (FAS.1) >= 1.95 CLR；未参与分组的 CD45RO 在 20/21 可比样本中 C2b 更高。注：其余 1,449 个非 C2b 的 C2 细胞（工作名 C2a）包含 750 个 CD69-/CD95- 双低与 699 个单阳细胞",
        "execution_threshold_source_and_exact_values": f"执行须读取完整精度字段 results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_CITEseq_GMM_thresholds.csv -> applied_CLR: CD69.1_residency >= {thr_cd69_full:.14f} 且 FAS.1_CD95_memory >= {thr_cd95_full:.14f}（逐细胞精确复得 704/704 与冻结名单零差异；若按两位小数 2.06/1.95 筛选会少选 sample50 的 2 个边界细胞得 702）",
        "interchangeable_with_other_layers": "否（属于本项目蛋白细分定义，非罗论文原文定义）",
        "validated_vs_pending": "已验证完整精度逐细胞 704/704 复现与正交 CD45RO (20/21)；自我更新能力与流式分选功能待验证",
    },
    {
        "definition_layer": "4. 外部单病变主动脉逐细胞 TCR 状态规则（GSE222318）",
        "applicable_cells_and_cohort": "GSE222318_AZ_AT3 单个升主动脉病变（N=1），修正 Tier 1 = 737 配对 TCR 纯 CD8αβ+ 细胞",
        "operational_rule_display": "逐细胞规则：S1 = (TCF7|LEF1|CCR7|SELL|IL7R)>0 且 GZMB=PRF1=GNLY=0；S3 = (GZMB|PRF1|GNLY)>0；S2 = 其余细胞；另设严格 TCF7>0 非杀伤子集",
        "execution_threshold_source_and_exact_values": "主分析用冻结双链 clone_id (374 克隆, 47/56, STARTRAC=0.310930)；单链对照分别报告冻结 trb_clone_id V+J+CDR3nt (358 克隆, 47/56, 0.323317) 与探索性 TRB CDR3aa (353 克隆, 49/57, 0.334362)",
        "interchangeable_with_other_layers": "否（与冠脉 C2/C2b 成员资格不可互换；单病变横断面共享不能证明分化方向）",
        "validated_vs_pending": "已验证共享计数与官方 STARTRAC；分化方向与多病变复现待验证",
    },
    {
        "definition_layer": "5. 外部颈动脉配对斑块核心单基因检出观察（GSE159677）",
        "applicable_cells_and_cohort": "GSE159677 3 例患者同体配对斑块核心 AC vs 邻近血管 PA（共 6,450 CD8 细胞）",
        "operational_rule_display": "逐患者比较 CD8 中 TCF7 单基因 RNA 检出率（7.01% vs 3.28%；9.30% vs 8.62%；15.64% vs 11.17%）及 CD8_TEM 比例",
        "execution_threshold_source_and_exact_values": "results/tables/LUO_DISCOVERY_REFINEMENT_v1/L3_GSE159677_paired_AC_plaque_core_vs_PA_adjacent_niche.csv",
        "interchangeable_with_other_layers": "否（衡量单基因检出率，不可直接换算为冠脉 C2b 丰度）",
        "validated_vs_pending": "已验证 3/3 患者同向高于邻近血管；大样本量复现待验证",
    },
]
pd.DataFrame(e1_v4_rows).to_csv(T / "E1_Cell_Definition_Scope_and_UMAP_Boundary_v4.csv", index=False, encoding="utf-8-sig")

# ==============================================================================
# FIX #3: RE-RENDER Fig05_v4 WITH DYNAMICALLY COMPUTED EXACT COUNTS (4, 8, 11!)
# ==============================================================================
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Microsoft YaHei", "SimHei", "Arial", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.labelsize": 8.2, "ytick.labelsize": 8.2,
    "axes.labelsize": 9.2, "axes.titlesize": 10.0,
    "figure.facecolor": "white", "savefig.facecolor": "white",
})

def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

d26_df = pd.read_csv(T_V1_DISC / "M1_donor26_C2a_C2b_clinical_multimodal.csv")
fg_dis = pd.read_csv(T_V1_DISC / "M1_within_C2pure_and_C2b_disease_fgsea_clean.csv.gz")
kegg_ora = pd.read_csv(T_V1_DISC / "M1_KEGG_ORA_physiological_clean_audit.csv")
rng_j = np.random.default_rng(42)

fig = plt.figure(figsize=(20.2, 11.6))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.58)

# Panel A: Dynamically computed counts -> Donor n=4, NICM n=8, ICM n=11 (total n=23)!
ax = fig.add_subplot(gs[0, 0]); style_ax(ax)
hf_groups = ["Donor", "NICM", "ICM"]
hf_cn = {"Donor": "非心衰对照\nDonor", "NICM": "非缺血心肌病\nNICM", "ICM": "缺血性心肌病\nICM"}
hf_cols = ["#2A9D8F", "#457B9D", "#D62828"]
d_c2b = d26_df.dropna(subset=["C2b_prog_OXPHOS_Core"]).copy()
grp_vals, dyn_lbls, dyn_ns = [], [], []
for i, g in enumerate(hf_groups):
    vals = d_c2b[d_c2b["HF_group"] == g]["C2b_prog_OXPHOS_Core"].to_numpy()
    grp_vals.append(vals)
    dyn_ns.append(len(vals))
    extra = ", 含4例待核实" if g == "ICM" else ""
    dyn_lbls.append(f"{hf_cn[g]}\n(n={len(vals)}{extra})")
    bp = ax.boxplot([vals], positions=[i], widths=0.44, patch_artist=True, showfliers=False)
    bp["boxes"][0].set_facecolor(hf_cols[i]); bp["boxes"][0].set_alpha(0.80)
    bp["medians"][0].set_color("white"); bp["medians"][0].set_linewidth(1.6)
    ax.scatter(np.full(len(vals), i) + rng_j.uniform(-0.11, 0.11, len(vals)), vals, s=28, c=hf_cols[i], edgecolors="white", lw=0.6, zorder=4)
assert dyn_ns == [4, 8, 11] and sum(dyn_ns) == 23
kw_c2b_p = float(stats.kruskal(*grp_vals).pvalue)
assert abs(kw_c2b_p - 0.010437) < 1e-4

ax.set_xticks(range(3)); ax.set_xticklabels(dyn_lbls, fontsize=7.6, fontweight="bold")
ax.set_ylabel("C2b OXPHOS_Core 转录模块评分", fontsize=9.0)
ax.set_title("A. 按临床分组的 C2b OXPHOS 转录评分（实测 n=23: 4/8/11）", fontsize=9.8, fontweight="bold", loc="left")
ax.set_ylim(0.68, 1.078)
ax.text(1.0, 1.030, f"全样本三组 KW P={kw_c2b_p:.4f} (n=23: 4/8/11)\n另行唯一匹配心衰回归 (n=15, MI=4): C2b P=0.160 (未达0.05)",
        ha="center", fontsize=7.1, fontweight="bold", color="#7C2D12",
        bbox=dict(boxstyle="round,pad=0.22", fc="#FFF7ED", ec="#F97316"))

# Panel B: Dynamically computed counts on C2pure (n=25)!
ax = fig.add_subplot(gs[0, 1]); style_ax(ax)
d_c2p = d26_df.dropna(subset=["C2pure_prog_OXPHOS_Core"]).copy()
v_r0 = d_c2p[d_c2p["Revasc_Stent_or_CABG"] == 0]["C2pure_prog_OXPHOS_Core"].to_numpy()
v_r1 = d_c2p[d_c2p["Revasc_Stent_or_CABG"] == 1]["C2pure_prog_OXPHOS_Core"].to_numpy()
v_m0 = d_c2p[d_c2p["MI"] == 0]["C2pure_prog_OXPHOS_Core"].to_numpy()
v_m1 = d_c2p[d_c2p["MI"] == 1]["C2pure_prog_OXPHOS_Core"].to_numpy()
n_m1_u22 = int(((d_c2p["MI"] == 1) & (d_c2p["composite_unique_22"] == True)).sum())
strat_groups = [
    (f"无血运重建\n(n={len(v_r0)})", v_r0, "#2A9D8F"),
    (f"支架/搭桥史\n(n={len(v_r1)})", v_r1, "#E76F51"),
    (f"无心梗史\n(n={len(v_m0)})", v_m0, "#457B9D"),
    (f"既往心梗史\n(n={len(v_m1)}; 唯一{n_m1_u22})", v_m1, "#D62828"),
]
for i, (lbl, vals, col_c) in enumerate(strat_groups):
    bp = ax.boxplot([vals], positions=[i], widths=0.44, patch_artist=True, showfliers=False)
    bp["boxes"][0].set_facecolor(col_c); bp["boxes"][0].set_alpha(0.82)
    bp["medians"][0].set_color("white"); bp["medians"][0].set_linewidth(1.6)
    ax.scatter(np.full(len(vals), i) + rng_j.uniform(-0.11, 0.11, len(vals)), vals, s=26, c=col_c, edgecolors="white", lw=0.6, zorder=4)
ax.axvline(1.5, color="#CBD5E1", ls="--", lw=1.0)
ax.text(0.5, 0.985, f"全样本 MW P={stats.mannwhitneyu(v_r1, v_r0).pvalue:.4f}\n(观察性关联)", ha="center", fontsize=7.3, fontweight="bold", color="#1E293B")
ax.text(2.5, 0.985, "全心衰 OLS P=0.0135\n唯一匹配心衰 P=0.0561(未达0.05)", ha="center", fontsize=7.1, fontweight="bold", color="#991B1B")
ax.set_xticks(range(4)); ax.set_xticklabels([x[0] for x in strat_groups], fontsize=7.5); ax.set_ylim(0.66, 1.035)
ax.set_ylabel("供者级 C2 OXPHOS_Core 转录模块评分", fontsize=9.0)
ax.set_title("B. 血运重建与既往心梗分层下的 C2 OXPHOS 转录评分", fontsize=10.0, fontweight="bold", loc="left")

# Panel C: Cross-Sectional CD127 Shift (Dynamic n=4/8/11 + Flat Within-HF Slope)
ax = fig.add_subplot(gs[0, 2]); style_ax(ax)
sub_cd = d_c2b.dropna(subset=["C2b_ADT_IL7R.1", "EF_pct"]).copy()
for g, col_c in zip(hf_groups, hf_cols):
    sg = sub_cd[sub_cd["HF_group"] == g]
    ax.scatter(sg["EF_pct"], sg["C2b_ADT_IL7R.1"], s=50, c=col_c, edgecolors="white", lw=0.7, label=f"{g} (n={len(sg)})", zorder=4)
hf_cd = sub_cd[sub_cd["HF_group"].isin(["NICM", "ICM"])]
sl_hf, ic_hf = np.polyfit(hf_cd["EF_pct"], hf_cd["C2b_ADT_IL7R.1"], 1)
xx_hf = np.linspace(5, 42, 50)
ax.plot(xx_hf, sl_hf * xx_hf + ic_hf, color="#475569", ls="--", lw=1.6, label="心衰内回归线 (r=+0.06, P=0.80)")
don_med = float(sub_cd[sub_cd["HF_group"] == "Donor"]["C2b_ADT_IL7R.1"].median())
ax.axhline(don_med, ls=":", color="#2A9D8F", lw=1.5)
ax.text(0.96, 0.94, f"Donor 中位 = {don_med:.2f} CLR\nHF vs Donor 组间差异 MW P=0.00090\n心衰内 LVEF 斜率平坦 (非连续线性关系)\n(横断面组间差异，非纵向丢失证明)",
        transform=ax.transAxes, va="top", ha="right", fontsize=7.1, fontweight="bold", color="#065F46",
        bbox=dict(boxstyle="round,pad=0.25", fc="#ECFDF5", ec="#6EE7B7", alpha=0.94))
ax.set_xlabel("左室射血分数 LVEF (%)", fontsize=9.2)
ax.set_ylabel("C2b 表面 CD127 蛋白 (IL7R.1 CLR)", fontsize=9.0)
ax.set_title("C. 表面 CD127 呈心衰 vs 对照横断面组间差异", fontsize=10.0, fontweight="bold", loc="left")
ax.legend(loc="lower right", fontsize=7.3, frameon=True, facecolor="white")

# Panel D: Within-C2pure ICM vs NICM fgsea
ax = fig.add_subplot(gs[1, 0]); style_ax(ax)
fg_icm = fg_dis[(fg_dis["comparison"] == "Within_C2_Pure_AgeSexAdj_ICM_vs_NICM") & fg_dis["is_physiological_or_cvd"] & (fg_dis["padj_clean_family"] < 0.05)].copy()
fg_icm["short_name"] = fg_icm["pathway"].str.replace("^KEGG_hsa[0-9]+: ", "KEGG: ", regex=True).str.replace("^PROG_", "Program: ", regex=True)
fg_icm = fg_icm.sort_values("NES")
y_f = np.arange(len(fg_icm))
ax.barh(y_f, fg_icm["NES"], color=["#D62828" if v > 0 else "#1D3557" for v in fg_icm["NES"]], height=0.64, alpha=0.9)
ax.axvline(0, color="#222222", lw=0.9)
for i, (_, r) in enumerate(fg_icm.iterrows()):
    v = float(r["NES"])
    ax.text(v + (0.06 if v >= 0 else -0.06), i, f"q={r['padj_clean_family']:.3f}", va="center", ha="left" if v >= 0 else "right", fontsize=7.0, fontweight="bold")
ax.set_yticks(y_f); ax.set_yticklabels(fg_icm["short_name"], fontsize=7.4); ax.set_xlim(-3.05, 2.95)
ax.set_xlabel("归一化富集得分 NES (ICM vs NICM, 年龄+性别校正 n=25)", fontsize=8.8)
ax.set_title("D. ICM vs NICM 组间 C2 转录通路差异（横断面富集）", fontsize=10.0, fontweight="bold", loc="left")

# Panel E: Non-Viral Physiological KEGG ORA on C2 vs Effector
ax = fig.add_subplot(gs[1, 1]); style_ax(ax)
ko_strict = kegg_ora[
    (kegg_ora["analysis_label"].isin(["C2_Pure_vs_Effector_UP", "C2_Pure_vs_Effector_DOWN"])) &
    (kegg_ora["kegg_class"] == "Physiological_Core_00_04") &
    (~kegg_ora["Description"].str.contains("Viral|virus|infection|diabetes", case=False, na=False)) &
    (kegg_ora["pvalue"] < 0.05)
].copy()
ko_up = ko_strict[ko_strict["analysis_label"] == "C2_Pure_vs_Effector_UP"].head(5).copy()
ko_dn = ko_strict[ko_strict["analysis_label"] == "C2_Pure_vs_Effector_DOWN"].head(6).copy()
ko_up["raw_logP"] = -np.log10(ko_up["pvalue"]); ko_dn["raw_logP"] = np.log10(ko_dn["pvalue"])
ko_up["disp_bar"] = np.clip(ko_up["raw_logP"], 0, 12.0); ko_dn["disp_bar"] = np.clip(ko_dn["raw_logP"], -12.0, 0)
ko_plot = pd.concat([ko_dn.sort_values("raw_logP"), ko_up.sort_values("raw_logP")], ignore_index=True)
yk = np.arange(len(ko_plot))
ax.barh(yk, ko_plot["disp_bar"], color=["#2A9D8F" if v > 0 else "#E76F51" for v in ko_plot["disp_bar"]], height=0.62, alpha=0.92)
ax.axvline(0, color="#222222", lw=0.9)
for i, (_, r) in enumerate(ko_plot.iterrows()):
    vb, vr = float(r["disp_bar"]), abs(float(r["raw_logP"]))
    ax.text(vb + (0.25 if vb >= 0 else -0.25), i, f"-log10P={vr:.1f}" if vr > 12.0 else f"p={r['pvalue']:.1e}",
            va="center", ha="left" if vb >= 0 else "right", fontsize=6.9, fontweight="bold")
short_kegg_map = {
    "Signaling pathways regulating pluripotency of stem cells": "Stem cell pluripotency signaling",
    "Cytokine-cytokine receptor interaction": "Cytokine-cytokine receptor",
    "Intestinal immune network for IgA production": "Mucosal/immune costimulation network",
    "Natural killer cell mediated cytotoxicity": "NK/CD8 cell-mediated cytotoxicity",
    "Cell adhesion molecules": "Cell adhesion molecules (CAMs)",
}
ax.set_yticks(yk); ax.set_yticklabels([short_kegg_map.get(s, s) for s in ko_plot["Description"]], fontsize=7.4)
ax.set_xlim(-15.5, 16.8)
ax.set_xlabel("生理学 KEGG 富集方向 ±log10(P) [截断显示于±12]\n(已剔除传染病数据库伪影)", fontsize=8.3)
ax.set_title("E. 生理学 KEGG 通路谱 (C2 记忆样 vs 效应 CD8)", fontsize=10.0, fontweight="bold", loc="left")

# Panel F: DM & LVEF Associated Transcriptional Pathways
ax = fig.add_subplot(gs[1, 2]); style_ax(ax)
fg_dm_ef = fg_dis[(fg_dis["comparison"].isin(["Within_C2_Pure_DM_HF_AgeSexAdj", "Within_C2_Pure_EF_per_SD_AgeSexAdj"])) & fg_dis["is_physiological_or_cvd"] & (fg_dis["padj_clean_family"] < 0.05)].copy()
fg_dm_ef["lbl"] = np.where(fg_dm_ef["comparison"].str.contains("DM_"), "[糖尿病DM] ", "[射血分数EF] ") + fg_dm_ef["pathway"].str.replace("^KEGG_hsa[0-9]+: ", "", regex=True).str.replace("^PROG_", "", regex=True)
fg_dm_ef = fg_dm_ef.sort_values("NES").tail(10)
ydm = np.arange(len(fg_dm_ef))
ax.barh(ydm, fg_dm_ef["NES"], color=["#8E44AD" if "[糖尿病DM]" in s else "#457B9D" for s in fg_dm_ef["lbl"]], height=0.62, alpha=0.88)
ax.axvline(0, color="#222222", lw=0.9)
ax.set_yticks(ydm); ax.set_yticklabels(fg_dm_ef["lbl"], fontsize=7.4)
ax.set_xlabel("多因素校正 NES (BH q < 0.05; 探索性横断面关联)", fontsize=8.8)
ax.set_title("F. 与合并糖尿病 (DM) 及 LVEF 相关的转录通路（非因果）", fontsize=9.9, fontweight="bold", loc="left")

fig.suptitle("图5 (v4修订版) | 冠脉 C2/C2b 横断面 OXPHOS 转录评分与 CD127 蛋白组间关联线索及生理学 KEGG 谱\nGSE314596 (Panel A 实测 n=23: Donor 4 / NICM 8 / ICM 11; 仅保留唯一匹配心衰样本时 MI 校正 C2 P=0.0561 / C2b P=0.1601 均未达0.05，仅作观察性线索)",
             fontsize=11.3, fontweight="bold", y=0.995)
fig.savefig(F / "Fig05_v4_Observational_OXPHOS_Transcriptional_Score_CD127_and_Clean_KEGG.png", dpi=300, bbox_inches="tight", pad_inches=0.14)
fig.savefig(F / "Fig05_v4_Observational_OXPHOS_Transcriptional_Score_CD127_and_Clean_KEGG.svg", bbox_inches="tight", pad_inches=0.14)
plt.close(fig)

# Export E0_v4 Final Closure Ledger
e0_v4_rows = [
    {
        "v4_item": "1_TRB_SingleChain_Frozen_vs_CDR3aa",
        "v3_finding": "v3 overwrote frozen trb_clone_id (V+J+CDR3nt -> 358 clones, 47/56, STARTRAC=0.323317) with CDR3aa (353 clones, 49/57, STARTRAC=0.334362).",
        "v4_resolution": "Preserved frozen trb_clone_id untouched as Tier1_Luo_Pure_CD8AB_Paired_737_TRB_VJ_CDR3nt_Frozen (358 clones, 47/56, STARTRAC=0.323317) and moved amino-acid grouping to distinct column trb_cdr3_aa_key as Tier1_Luo_Pure_CD8AB_Paired_737_TRB_CDR3aa_Exploratory (353 clones, 49/57, STARTRAC=0.334362); paired primary unchanged (374 clones, 47/56, STARTRAC=0.310930).",
        "verification_file": "results/tables/LUO_CLOSURE_ERRATA_v4/L2_GSE222318_STARTRAC_and_Bhattacharyya_v4.csv",
    },
    {
        "v4_item": "2_E1_C2b_FullPrecision_Thresholds_and_C2a_Split",
        "v3_finding": "Rounded 2.06 / 1.95 thresholds in E1_v3 yield 702 C2b cells (dropping 2 boundary cells in sample50) instead of exact 704.",
        "v4_resolution": f"Programmatically verified full-precision applied_CLR thresholds from M1_CITEseq_GMM_thresholds.csv (CD69.1>={thr_cd69_full:.14f}, FAS.1>={thr_cd95_full:.14f}) reproduce exact 704/704 match with frozen C2b list; documented exact execution values, rounded display values, and C2a=1,449 composition (750 double-low + 699 single-positive) in E1_v4.",
        "verification_file": "results/tables/LUO_CLOSURE_ERRATA_v4/E1_Cell_Definition_Scope_and_UMAP_Boundary_v4.csv",
    },
    {
        "v4_item": "3_Fig05_PanelA_Dynamic_Counts_4_8_11",
        "v3_finding": "Fig05_v3 Panel A hardcoded Donor/NICM/ICM labels as 5/8/10 while actual plotted non-NA C2b samples are 4/8/11 (n=23, KW P=0.010437).",
        "v4_resolution": "Re-rendered Fig05_v4 computing all group n dynamically from plotted data (Panel A: Donor n=4, NICM n=8, ICM n=11; KW P=0.0104 on n=23; distinct denominator from Unique-22 HF-only MI OLS n=15, P=0.160 explicitly noted).",
        "verification_file": "results/figures/LUO_CLOSURE_ERRATA_v4/Fig05_v4_Observational_OXPHOS_Transcriptional_Score_CD127_and_Clean_KEGG.png",
    },
    {
        "v4_item": "4_v1_Manifest_Receipt_26_51_33",
        "v3_finding": "v3 seal script checked dict-only keys on list-formatted v1 delivery_QA.json files (reporting 0 checked) and omitted LUO_PURE_ENTRY_v1 26-item manifest.",
        "v4_resolution": "Updated seal_and_handoff_v4.py to read list-formatted v1 manifests and enforce exact assertions: LUO_PURE_ENTRY_v1=26/26, LUO_DISCOVERY_REFINEMENT_v1=51/51 (12 figs + 39 tables), LUO_NICHE_REGULON_CLOSURE_v1=33/33 (6 figs + 27 tables), plus full v2 & v3 manifests.",
        "verification_file": "results/LUO_CLOSURE_ERRATA_v4/run01/delivery_QA_v4.json",
    },
]
pd.DataFrame(e0_v4_rows).to_csv(T / "E0_Errata_v4_Final_Closure_Ledger.csv", index=False, encoding="utf-8-sig")

print(json.dumps({
    "status": "FIX_4ITEMS_AND_FIG05_V4_COMPLETE",
    "paired_main": {"clones": int(r_main["unique_clones"]), "s1_s3": f"{int(r_main['expanded_S1_clones_shared_with_S3'])}/{int(r_main['expanded_S1_clones'])}", "tran": float(r_main["STARTRAC_pIndex_tran_author_formula"])},
    "trb_frozen_VJ_CDR3nt": {"clones": int(r_trb_frz["unique_clones"]), "s1_s3": f"{int(r_trb_frz['expanded_S1_clones_shared_with_S3'])}/{int(r_trb_frz['expanded_S1_clones'])}", "tran": float(r_trb_frz["STARTRAC_pIndex_tran_author_formula"])},
    "trb_exploratory_CDR3aa": {"clones": int(r_trb_aa["unique_clones"]), "s1_s3": f"{int(r_trb_aa['expanded_S1_clones_shared_with_S3'])}/{int(r_trb_aa['expanded_S1_clones'])}", "tran": float(r_trb_aa["STARTRAC_pIndex_tran_author_formula"])},
    "C2b_full_precision_match": "704/704 (rounded 2.06/1.95 -> 702, missing 2 in sample50)",
    "C2a_split": f"{n_dbl_low} double-low + {n_single_pos} single-positive = 1449",
    "Fig05_PanelA_dynamic_ns": dyn_ns,
    "Fig05_PanelA_KW_p": round(kw_c2b_p, 6),
}, ensure_ascii=False, indent=2))
