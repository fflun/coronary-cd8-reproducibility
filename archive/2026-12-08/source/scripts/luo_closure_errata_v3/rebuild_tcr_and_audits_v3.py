"""LUO_CLOSURE_ERRATA_v3/run01 — Step 1 & 2 Local Targeted Revision:
Preserves all v1 & v2 runs, frozen inputs, and AGENTS.md untouched.
1. Synthetic preflight (real_data_read = false) validating official Zhang et al. Nature 2018
   STARTRAC two-state weighted-entropy pIndex.tran & log2(N_clonotypes) expa vs Bhattacharyya coefficient.
2. Rebuilds GSE222318 Tier 1 (737) & Tier 2/3/4 + TRB-only tables with explicit separate columns for:
   - STARTRAC_pIndex_tran_author_formula (Zhang 2018 R/startrac.R L236-250; independent Python implementation)
   - Bhattacharyya_overlap_coef (re-labeled from v1/v2 mislabeled STARTRAC column)
   - STARTRAC_expa_author_S1/S2/S3 (normalized by log2(N_unique_clonotypes), R/startrac.R L130-137)
   - Legacy_cellnorm_expa_S1/S2/S3 (legacy v1/v2 log2(N_cells) normalization for calibration)
   And programmatically calibrates old buggy v1 gate (n=103 -> 7/9 broad S1, 6/7 strict, 10/11=90.91% any-TCF7).
3. Audits R1 ULM (266/266) vs AUCell (241/266; 25 repressor TFs with <5 positive-MoR DoRothEA targets) without imputing NaNs.
4. Audits N2/N3 exact filtered intersection scope (38,955/38,622 within 40,632 exported global edges; GSE131778 single orig.ident global-only; LTa1b2->LTBR complex mapping).
5. Produces E0_Errata_v3_Calibration_Ledger.csv and E1_Cell_Definition_Scope_and_UMAP_Boundary_v3.csv.
"""
from pathlib import Path
import sys
import json
import hashlib
import shutil

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd

R = ROOT / "results/LUO_CLOSURE_ERRATA_v3/run01"
T = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v3"
R.mkdir(parents=True, exist_ok=True)
T.mkdir(parents=True, exist_ok=True)

T_V2 = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v2"
R_V2 = ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01"
T_V1_NICHE = ROOT / "results/tables/LUO_NICHE_REGULON_CLOSURE_v1"
T_V1_DISC = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"

SEED = 20261124

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def dump(p: Path, obj) -> None:
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")

# Snapshot administrative_before/
adm_before = R / "administrative_before"
adm_before.mkdir(exist_ok=True)
for fn in ["AGENTS.md", "PROJECT_CURRENT.md", "STATUS.md"]:
    shutil.copy2(ROOT / fn, adm_before / fn)

# ==============================================================================
# OFFICIAL ZHANG ET AL. (NATURE 2018) STARTRAC FORMULAS (Japrin/STARTRAC)
# Independent Python numerical implementation matching R/startrac.R L130-137, L236-250 & R/functions.R L9-16
# ==============================================================================
def startrac_expa_author(counts_vec: np.ndarray) -> float:
    """1 - (-sum(p_i * log2(p_i))) / log2(N_unique_clonotypes) for non-empty clonotypes in state."""
    v = np.asarray(counts_vec, dtype=float)
    v = v[v > 0]
    n_clones = len(v)
    if n_clones <= 1:
        return 0.0
    p = v / v.sum()
    h = -float(np.sum(p * np.log2(p)))
    return float(1.0 - h / np.log2(n_clones))

def legacy_cellnorm_expa(counts_vec: np.ndarray) -> float:
    """Legacy v1/v2 formula dividing Shannon entropy by log2(N_cells)."""
    v = np.asarray(counts_vec, dtype=float)
    v = v[v > 0]
    nt = float(v.sum())
    if nt <= 1.0:
        return 0.0
    p = v / nt
    h = -float(np.sum(p * np.log2(p)))
    return float(1.0 - h / np.log2(nt))

def startrac_pindex_tran_author(va: np.ndarray, vb: np.ndarray) -> float:
    """Zhang et al. Nature 2018 (Japrin/STARTRAC R/startrac.R L236-250) pairwise transition index:
    For each clonotype t present in {a, b}, H_t = -(p_ta*log2(p_ta) + p_tb*log2(p_tb)),
    where p_ta = n_ta / (n_ta + n_tb), weighted by (n_ta + n_tb) / (N_a + N_b)."""
    va = np.asarray(va, dtype=float)
    vb = np.asarray(vb, dtype=float)
    ab = va + vb
    nz = ab > 0
    if not np.any(nz):
        return 0.0
    pa_t = va[nz] / ab[nz]
    pb_t = vb[nz] / ab[nz]
    h_t = np.zeros_like(pa_t)
    m_a = pa_t > 0
    m_b = pb_t > 0
    h_t[m_a] -= pa_t[m_a] * np.log2(pa_t[m_a])
    h_t[m_b] -= pb_t[m_b] * np.log2(pb_t[m_b])
    w_t = ab[nz] / ab[nz].sum()
    return float(np.sum(w_t * h_t))

def bhattacharyya_overlap(va: np.ndarray, vb: np.ndarray) -> float:
    """Bhattacharyya coefficient sum(sqrt(pa * pb)) (mislabeled as STARTRAC_pIndex_tran in v1/v2)."""
    va = np.asarray(va, dtype=float)
    vb = np.asarray(vb, dtype=float)
    if va.sum() <= 0 or vb.sum() <= 0:
        return 0.0
    pa = va / va.sum()
    pb = vb / vb.sum()
    return float(np.sum(np.sqrt(pa * pb)))

# ==============================================================================
# PHASE 1: SYNTHETIC PREFLIGHT (NO REAL STUDY DATA READ)
# ==============================================================================
# Synthetic test: 2 clonotypes split 50/50 across A & B (n=10 each) + 2 unshared clonotypes (n=10 each)
syn_va = np.array([5.0, 5.0, 10.0, 0.0])
syn_vb = np.array([5.0, 5.0, 0.0, 10.0])
# Shared clones (20 cells) have H_t = 1.0 bit; unshared clones (20 cells) have H_t = 0.0 bit -> weighted mean = 0.5000!
# Bhattacharyya: pa = [0.25, 0.25, 0.5, 0], pb = [0.25, 0.25, 0, 0.5] -> sum(sqrt(pa*pb)) = 0.25 + 0.25 = 0.5000!
# Asymmetric split test: clone 1 has (1, 9) -> H_1 = -(0.1*log2(0.1)+0.9*log2(0.9)) = 0.46899559;
# pa=[1,0], pb=[1,0] -> Bhattacharyya = 1.0 != H_1!
asym_va = np.array([1.0, 0.0])
asym_vb = np.array([9.0, 0.0])
h_asym_exp = -(0.1 * np.log2(0.1) + 0.9 * np.log2(0.9))
assert abs(startrac_pindex_tran_author(syn_va, syn_vb) - 0.5) < 1e-12
assert abs(startrac_pindex_tran_author(asym_va, asym_vb) - h_asym_exp) < 1e-12
assert abs(bhattacharyya_overlap(asym_va, asym_vb) - 1.0) < 1e-12
# Expa test: [8, 2] -> p=[0.8, 0.2], H = 0.72192809, N_clones=2 (log2=1.0), N_cells=10 (log2=3.321928)
expa_auth_syn = startrac_expa_author(np.array([8.0, 2.0]))
expa_leg_syn = legacy_cellnorm_expa(np.array([8.0, 2.0]))
assert abs(expa_auth_syn - (1.0 - (-(0.8*np.log2(0.8) + 0.2*np.log2(0.2))) / 1.0)) < 1e-12
assert expa_leg_syn > expa_auth_syn

dump(R / "local_preflight.json", {
    "status": "LOCAL_PREFLIGHT_PASS",
    "real_data_read": False,
    "synthetic_symmetric_STARTRAC_tran": round(startrac_pindex_tran_author(syn_va, syn_vb), 6),
    "synthetic_asymmetric_STARTRAC_tran": round(startrac_pindex_tran_author(asym_va, asym_vb), 6),
    "synthetic_asymmetric_Bhattacharyya": round(bhattacharyya_overlap(asym_va, asym_vb), 6),
    "synthetic_expa_author_log2clones": round(expa_auth_syn, 6),
    "synthetic_expa_legacy_log2cells": round(expa_leg_syn, 6),
})

# ==============================================================================
# PHASE 2: REBUILD GSE222318 TCR TABLES WITH OFFICIAL STARTRAC + BHATTACHARYYA
# ==============================================================================
tcr_dir = ROOT / "results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/remote_export/IDENTITY_LOCAL_FINAL_COLLECTION_01/tables"
j222 = pd.read_csv(tcr_dir / "IDENTITY_STATE_TCR_JOIN.csv", low_memory=False)
m222 = pd.read_csv(tcr_dir / "MARKER_COUNTS.csv", low_memory=False)
tcr_br = pd.read_csv(ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/tables/TCR_ALL_RNA_BRIDGE.csv", low_memory=False)
umap_t = pd.read_csv(ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/tables/T_SUBSET_UMAP.csv").rename(columns={"Unnamed: 0": "cell"})

df = j222.merge(m222, on="cell", how="inner", validate="one_to_one")
df = df.merge(
    tcr_br[["author_cell_key", "cdr3_aa", "paired_identity", "native_clonotype_ids"]],
    left_on="cell", right_on="author_cell_key", how="left"
)
df = df.merge(umap_t, on="cell", how="left")
assert len(df) == 2190

# Verify exact 0-3 count parity against raw CD3D/CD3E/TRAC counts
raw_t_cnt = ((df["CD3D"] > 0).astype(int) + (df["CD3E"] > 0).astype(int) + (df["TRAC"] > 0).astype(int))
t_raw_int = pd.to_numeric(df["T_marker_detected"], errors="raise").astype(int)
assert (raw_t_cnt == t_raw_int).all()

def parse_bool_strict(s: pd.Series) -> pd.Series:
    u = set(s.dropna().astype(str).str.strip().str.lower().unique())
    assert u <= {"true", "false", "1", "0", "t", "f"}, f"Non-boolean values: {u}"
    return s.astype(str).str.strip().str.lower().isin(["true", "1", "t"])

for bcol in ["broad_CD8", "strict_CD8", "in_original_1331", "paired", "CD4_multimarker_conflict", "gamma_delta_conflict"]:
    df[bcol] = parse_bool_strict(df[bcol])
df["T_marker_count_0to3"] = t_raw_int

# State definitions (exact operational rules stated verbatim)
df["has_cyto3"] = (df["GZMB"] > 0) | (df["PRF1"] > 0) | (df["GNLY"] > 0)
df["has_stem5"] = (df["TCF7"] > 0) | (df["LEF1"] > 0) | (df["CCR7"] > 0) | (df["SELL"] > 0) | (df["IL7R"] > 0)
df["luo_tcr_state3"] = np.where(
    df["has_cyto3"], "S3_GZMB_PRF1_Cytotoxic",
    np.where(df["has_stem5"], "S1_TCF7_IL7R_StemMemory", "S2_Transitional_Activated")
)
df["strict_4gene_noncyto"] = (~df["has_cyto3"]) & ((df["TCF7"] > 0) | (df["LEF1"] > 0) | (df["CCR7"] > 0) | (df["SELL"] > 0))
df["strict_TCF7only_noncyto"] = (~df["has_cyto3"]) & (df["TCF7"] > 0)
df["trb_clone_id"] = df["cdr3_aa"].fillna("").astype(str).apply(
    lambda s: ";".join(sorted([p for p in s.split(";") if p.startswith("TRB:")])) or np.nan
)

# Corrected Tier 1 gate vs Old Buggy v1 gate (for exact programmatic calibration!)
df["Luo_Pure_CD8AB_v2"] = (
    (df["T_marker_count_0to3"] >= 1) &
    ((df["CD8A"] > 0) | (df["CD8B"] > 0)) &
    (df["CD4"] == 0) &
    (~df["CD4_multimarker_conflict"]) &
    (~df["gamma_delta_conflict"])
)
df["Old_Buggy_v1_Gate_103"] = (
    (df["T_marker_count_0to3"] == 1) &
    ((df["CD8A"] > 0) | (df["CD8B"] > 0)) &
    (df["CD4"] == 0) &
    (~df["CD4_multimarker_conflict"]) &
    (~df["gamma_delta_conflict"])
)
assert int((df["Old_Buggy_v1_Gate_103"] & df["paired"]).sum()) == 103
assert int((df["Luo_Pure_CD8AB_v2"] & df["paired"]).sum()) == 737

st_order = ["S1_TCF7_IL7R_StemMemory", "S2_Transitional_Activated", "S3_GZMB_PRF1_Cytotoxic"]
pairs = [
    ("S1_TCF7_IL7R_StemMemory", "S3_GZMB_PRF1_Cytotoxic"),
    ("S1_TCF7_IL7R_StemMemory", "S2_Transitional_Activated"),
    ("S2_Transitional_Activated", "S3_GZMB_PRF1_Cytotoxic"),
]

def evaluate_tier_v3(sub_df: pd.DataFrame, tier_name: str, clone_col: str, n_perm: int = 10000):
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

    # Strict non-cyto & any-TCF7 expanded clone counts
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

    # Both official author STARTRAC expa & legacy cell-norm expa
    expa_auth = {st: round(startrac_expa_author(tab[st].to_numpy(dtype=float)), 4) for st in st_order}
    expa_leg = {st: round(legacy_cellnorm_expa(tab[st].to_numpy(dtype=float)), 4) for st in st_order}

    # 10,000-iter panmictic label permutation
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
        va = tab[a].to_numpy(dtype=float)
        vb = tab[b].to_numpy(dtype=float)
        inter = c_sets[a] & c_sets[b]
        union = c_sets[a] | c_sets[b]
        sh_a = int(np.sum((states == a) & np.isin(clones, list(inter))))
        sh_b = int(np.sum((states == b) & np.isin(clones, list(inter))))
        pa = va / max(va.sum(), 1.0)
        pb = vb / max(vb.sum(), 1.0)
        mh = (2.0 * np.sum(pa * pb)) / max(np.sum(pa**2) + np.sum(pb**2), 1e-12)
        tran_auth = startrac_pindex_tran_author(va, vb)
        bhatt_val = bhattacharyya_overlap(va, vb)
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
            "STARTRAC_pIndex_tran_author_formula": round(tran_auth, 6),
            "Bhattacharyya_overlap_coef": round(bhatt_val, 6),
            "panmictic_perm_expected_mean": round(float(nv.mean()), 4),
            "panmictic_perm_p_ge": round(p_ge, 4),
            "panmictic_perm_p_le": round(p_le, 4),
        })
        st_rows.append({
            "lineage_tier": tier_name,
            "clone_definition": clone_col,
            "paired_cells": len(paired_sub),
            "unique_clones": n_c,
            "expanded_clones_ge2": len(exp_tab),
            "expanded_S1_clones": len(exp_s1),
            "expanded_S1_clones_shared_with_S3": exp_s1_s3,
            "expanded_S1_to_S3_sharing_pct": round(exp_s1_s3 / max(len(exp_s1), 1) * 100.0, 2),
            "expanded_S1_to_AnyEffector_sharing_pct": round(exp_s1_any / max(len(exp_s1), 1) * 100.0, 2),
            "strict4_noncyto_exp_clones": n_s4,
            "strict4_noncyto_to_S3_clones": n_s4_s3,
            "strict4_noncyto_to_S3_pct": round(n_s4_s3 / max(n_s4, 1) * 100.0, 2),
            "strict_TCF7only_noncyto_exp_clones": n_t1,
            "strict_TCF7only_noncyto_to_S3_clones": n_t1_s3,
            "strict_TCF7only_noncyto_to_S3_pct": round(n_t1_s3 / max(n_t1, 1) * 100.0, 2),
            "any_TCF7pos_exp_clones": n_ta,
            "any_TCF7pos_to_S3_clones": n_ta_s3,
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
            "formula_provenance": "STARTRAC_pIndex_tran_author_formula & STARTRAC_expa_author: independent Python numerical implementation of Zhang et al. Nature 2018 (Japrin/STARTRAC R/startrac.R L130-137, L236-250); Bhattacharyya_overlap_coef = sum(sqrt(pa*pb)) (previously mislabeled STARTRAC_pIndex_tran in v1/v2).",
        })
    return pd.DataFrame(pair_rows), pd.DataFrame(st_rows), paired_sub

tiers_v3 = [
    ("Tier1_Luo_Pure_CD8AB_Paired_737", df[df["Luo_Pure_CD8AB_v2"] & df["paired"]], "clone_id", 10000),
    ("Tier1_Luo_Pure_CD8AB_Paired_737_TRB_only", df[df["Luo_Pure_CD8AB_v2"] & df["paired"]], "trb_clone_id", 5000),
    ("Tier3_Strict_CD8_Paired_264", df[df["strict_CD8"] & df["paired"]], "clone_id", 10000),
    ("Tier2_Broad_CD8_Paired_324", df[df["broad_CD8"] & df["paired"]], "clone_id", 10000),
    ("Tier4_Original_CD8_Paired_849", df[df["in_original_1331"] & df["paired"]], "clone_id", 10000),
    ("Legacy_Buggy_v1_Gate_103_CalibrationOnly", df[df["Old_Buggy_v1_Gate_103"] & df["paired"]], "clone_id", 2000),
]

all_pair, all_st = [], []
tier1_sub = None
for t_nm, t_df, c_col, np_it in tiers_v3:
    p_df, s_df, ps_df = evaluate_tier_v3(t_df, t_nm, c_col, n_perm=np_it)
    all_pair.append(p_df)
    all_st.append(s_df)
    if t_nm == "Tier1_Luo_Pure_CD8AB_Paired_737":
        tier1_sub = ps_df

pair_df_v3 = pd.concat(all_pair, ignore_index=True)
st_df_v3 = pd.concat(all_st, ignore_index=True)
pair_df_v3.to_csv(T / "L2_GSE222318_TCR_clonal_sharing_across_tiers_v3.csv", index=False, encoding="utf-8-sig")
st_df_v3.to_csv(T / "L2_GSE222318_STARTRAC_and_Bhattacharyya_v3.csv", index=False, encoding="utf-8-sig")

# Verify exact parity with independent audit numbers!
t1_s13 = st_df_v3[(st_df_v3["lineage_tier"] == "Tier1_Luo_Pure_CD8AB_Paired_737") & (st_df_v3["pair"].str.contains("S1.*S3"))].iloc[0]
old_s13 = st_df_v3[(st_df_v3["lineage_tier"] == "Legacy_Buggy_v1_Gate_103_CalibrationOnly") & (st_df_v3["pair"].str.contains("S1.*S3"))].iloc[0]
assert abs(float(t1_s13["STARTRAC_pIndex_tran_author_formula"]) - 0.310930) < 1e-5
assert abs(float(t1_s13["Bhattacharyya_overlap_coef"]) - 0.374472) < 1e-5
assert int(old_s13["expanded_S1_clones_shared_with_S3"]) == 7 and int(old_s13["expanded_S1_clones"]) == 9
assert int(old_s13["strict_TCF7only_noncyto_to_S3_clones"]) == 6 and int(old_s13["strict_TCF7only_noncyto_exp_clones"]) == 7

# Build S5_v3 table (4 formal tiers + explicit formula provenance & exact S1/S3 operational definitions)
t1_clones = set(tier1_sub["clone_id"].dropna())
same_clone_t4 = df[df["in_original_1331"] & df["paired"] & df["clone_id"].isin(t1_clones)]
true_t0_cnt = int((same_clone_t4["T_marker_count_0to3"] == 0).sum())
true_cd8_0_cnt = int((~((same_clone_t4["CD8A"] > 0) | (same_clone_t4["CD8B"] > 0))).sum())

s5_rows = []
for tier_nm in [
    "Tier1_Luo_Pure_CD8AB_Paired_737",
    "Tier3_Strict_CD8_Paired_264",
    "Tier2_Broad_CD8_Paired_324",
    "Tier4_Original_CD8_Paired_849",
]:
    rp = pair_df_v3[(pair_df_v3["lineage_tier"] == tier_nm) & (pair_df_v3["state_A"] == "S1_TCF7_IL7R_StemMemory") & (pair_df_v3["state_B"] == "S3_GZMB_PRF1_Cytotoxic")].iloc[0]
    rs = st_df_v3[(st_df_v3["lineage_tier"] == tier_nm) & (st_df_v3["pair"] == "S1_TCF7_IL7R_StemMemory <-> S3_GZMB_PRF1_Cytotoxic")].iloc[0]
    s5_rows.append({
        "lesion_sample_unit": "GSE222318_AZ_AT3 (N=1 human ascending thoracic aortic lesion)",
        "lineage_tier": tier_nm,
        "paired_TRA_TRB_cells": int(rp["total_paired_cells"]),
        "unique_clonotypes": int(rp["total_unique_clonotypes"]),
        "expanded_clones_ge2": int(rp["expanded_clonotypes_ge2"]),
        "expanded_S1_StemMemory_clones": int(rs["expanded_S1_clones"]),
        "shared_S1_and_S3_Cytotoxic_clones": int(rp["shared_clonotypes"]),
        "expanded_S1_to_S3_sharing_pct": float(rs["expanded_S1_to_S3_sharing_pct"]),
        "strict4_noncyto_exp_clones": int(rs["strict4_noncyto_exp_clones"]),
        "strict4_noncyto_to_S3_clones": int(rs["strict4_noncyto_to_S3_clones"]),
        "strict4_noncyto_to_S3_pct": float(rs["strict4_noncyto_to_S3_pct"]),
        "strict_TCF7only_noncyto_exp_clones": int(rs["strict_TCF7only_noncyto_exp_clones"]),
        "strict_TCF7only_noncyto_to_S3_clones": int(rs["strict_TCF7only_noncyto_to_S3_clones"]),
        "strict_TCF7only_noncyto_to_S3_pct": float(rs["strict_TCF7only_noncyto_to_S3_pct"]),
        "STARTRAC_pIndex_tran_author_formula": float(rs["STARTRAC_pIndex_tran_author_formula"]),
        "Bhattacharyya_overlap_coef": float(rs["Bhattacharyya_overlap_coef"]),
        "STARTRAC_expa_author_S1": float(rs["STARTRAC_expa_author_S1"]),
        "STARTRAC_expa_author_S2": float(rs["STARTRAC_expa_author_S2"]),
        "STARTRAC_expa_author_S3": float(rs["STARTRAC_expa_author_S3"]),
        "Legacy_cellnorm_expa_S1": float(rs["Legacy_cellnorm_expa_S1"]),
        "Legacy_cellnorm_expa_S2": float(rs["Legacy_cellnorm_expa_S2"]),
        "Legacy_cellnorm_expa_S3": float(rs["Legacy_cellnorm_expa_S3"]),
        "panmictic_perm_expected_shared_clones": float(rp["panmictic_perm_expected_mean"]),
        "panmictic_perm_p_ge": float(rp["panmictic_perm_p_ge"]),
        "panmictic_perm_p_le": float(rp["panmictic_perm_p_le"]),
        "true_3gene_CD3_TRAC_allzero_in_726_T1clones_pct": round(100.0 * true_t0_cnt / len(same_clone_t4), 2),
        "true_CD8AB_allzero_in_726_T1clones_pct": round(100.0 * true_cd8_0_cnt / len(same_clone_t4), 2),
        "S1_S3_operational_definition": "S1: (TCF7|LEF1|CCR7|SELL|IL7R)>0 AND GZMB=PRF1=GNLY=0; S3: (GZMB|PRF1|GNLY)>0; S2: remaining cells. Single-lesion (N=1) cross-sectional somatic sharing only; NOT interchangeable with coronary C2/C2b membership and cannot prove unidirectional differentiation.",
    })
pd.DataFrame(s5_rows).to_csv(T / "S5_GSE222318_TCR_SingleLesion_Errata_v3.csv", index=False, encoding="utf-8-sig")

# ==============================================================================
# PHASE 3: AUDIT R1 ULM (266/266) vs AUCELL (241/266; 25 REPRESSOR TFs) — NO IMPUTATION!
# ==============================================================================
r1_v2 = pd.read_csv(T_V2 / "R1_GSE314596_TF_regulon_6state_summary_v2.csv")
doro = pd.read_csv(R_V2 / "resources/dorothea_ABC_human_official.csv.gz")
pos_counts = doro[doro["mor"] > 0].groupby("source")["target"].nunique().to_dict()
neg_counts = doro[doro["mor"] < 0].groupby("source")["target"].nunique().to_dict()
all_counts = doro.groupby("source")["target"].nunique().to_dict()

cov_rows = []
for col in r1_v2.columns:
    if col.startswith(("ULM_mean_", "ULM_pos_pct_", "AUCell_mean_")):
        n_ok = int(r1_v2[col].notna().sum())
        n_na = int(r1_v2[col].isna().sum())
        method = "ULM (all MoR, min_n=5)" if col.startswith("ULM_") else "AUCell (positive MoR > 0 only, min_n=5)"
        cov_rows.append({
            "record_type": "Column_Coverage_Summary",
            "column_or_TF": col,
            "method_scope": method,
            "evaluable_TFs": n_ok,
            "missing_NaN_TFs": n_na,
            "total_TFs_in_table": len(r1_v2),
            "dorothea_all_targets": np.nan,
            "dorothea_pos_MoR_targets": np.nan,
            "dorothea_neg_MoR_targets": np.nan,
            "note": "Zero missing applies strictly to ULM (266/266); AUCell NaNs preserved un-imputed (241/266)."
        })

missing_aucell_tfs = sorted(r1_v2.loc[r1_v2["AUCell_mean_ISG"].isna(), "TF"].tolist())
assert len(missing_aucell_tfs) == 25
for tf in missing_aucell_tfs:
    n_pos_t = int(pos_counts.get(tf, 0))
    n_neg_t = int(neg_counts.get(tf, 0))
    n_all_t = int(all_counts.get(tf, 0))
    cov_rows.append({
        "record_type": "AUCell_Not_Returned_TF_25",
        "column_or_TF": tf,
        "method_scope": "AUCell (mor > 0, min_n = 5)",
        "evaluable_TFs": 0,
        "missing_NaN_TFs": 6,
        "total_TFs_in_table": 6,
        "dorothea_all_targets": n_all_t,
        "dorothea_pos_MoR_targets": n_pos_t,
        "dorothea_neg_MoR_targets": n_neg_t,
        "note": f"Not returned by AUCell across all 6 states because positive-MoR targets ({n_pos_t}) < min_n=5 (transcriptional repressor; ULM evaluates signed targets n={n_all_t}). Preserved as NaN.",
    })
pd.DataFrame(cov_rows).to_csv(T / "R1_GSE314596_TF_regulon_coverage_and_AUCell_missing25_v3.csv", index=False, encoding="utf-8-sig")

# ==============================================================================
# PHASE 4: N2 / N3 FILTERED-INTERSECTION & COMPLEX-MAPPING AUDIT TABLE
# ==============================================================================
n2_all = pd.read_csv(T_V2 / "N2_GSE314596_AdaptedCellChat_all_significant_LR_v2.csv.gz")
n2_cd8 = pd.read_csv(T_V2 / "N2_GSE314596_AdaptedCellChat_CD8_states_focused_LR_v2.csv")
n3_all = pd.read_csv(T_V2 / "N3_GSE131778_WirkaPlaque_AdaptedCellChat_significant_LR_v2.csv.gz")
r_done = json.loads((R_V2 / "remote/r_compute_done.json").read_text(encoding="utf-8"))

n2_scope_rows = [
    {
        "cohort": "GSE314596 (26 human coronary arteries)",
        "item": "Network_Export_Filter_and_Intersection_Scope",
        "value": (f"nonzero_tested_edges={r_done['g314_cellchat_nonzero_tested_edges']}; "
                  f"exported_global_p_le_005={len(n2_all)} (global_FDR_le_005={int((n2_all['fdr_global']<=0.05).sum())}); "
                  f"WITHIN_exported_40632_intersection: donor_strat_p_le_005={int((n2_all['pval_donor_strat']<=0.05).sum())}, "
                  f"donor_strat_FDR_le_005={int((n2_all['fdr_donor_strat']<=0.05).sum())}"),
        "audit_clarification": "38,955 and 38,622 are intersection counts within the 40,632 exported edges passing pval_global<=0.05 (NOT unfiltered 60,326-edge whole-network donor-stratified totals, which were not exported in v2). BH-FDR was computed across all 60,326 non-zero tested edges prior to filtering.",
    },
    {
        "cohort": "GSE131778 (Wirka human coronary plaque merged RDS)",
        "item": "Single_Label_Global_Permutation_Only",
        "value": (f"orig_ident_labels=1; nonzero_tested_edges={r_done['wirka_cellchat_nonzero_tested_edges']}; "
                  f"exported_global_p_le_005={len(n3_all)} (global_FDR_le_005={int((n3_all['fdr_global']<=0.05).sum())}); "
                  f"donor_strat_executed=False (all NA)"),
        "audit_clarification": "Merged RDS contains only 1 orig.ident label (NOT biological donor count); only 1,000-perm global Phipson-Smyth test was performed.",
    },
]
for src, tgt, inter_nm, disp_label in [
    ("Lymphatic", "CD8_C2b_TrStem", "IL7_IL7R_IL2RG", "Lymphatic -> C2b: IL7 -> (IL7R+IL2RG)"),
    ("Lymphatic", "CD8_C2b_TrStem", "CCL21_CCR7", "Lymphatic -> C2b: CCL21 -> CCR7"),
    ("Lymphatic", "CD8_C2b_TrStem", "LAMA4_ITGA6_ITGB1", "Lymphatic -> C2b: LAMA4 -> (ITGA6+ITGB1)"),
    ("CD8_C2b_TrStem", "cDC1_XCR1_CLEC9A", "XCL1_XCR1", "C2b -> cDC1: XCL1 -> XCR1"),
    ("CD8_C2b_TrStem", "cDC1_XCR1_CLEC9A", "FLT3L_FLT3", "C2b -> cDC1: FLT3L -> FLT3"),
    ("CD8_C2b_TrStem", "cDC1_XCR1_CLEC9A", "CD40LG_CD40", "C2b -> cDC1: CD40LG -> CD40"),
    ("CD8_C2b_TrStem", "cDC1_XCR1_CLEC9A", "LTA_LTB_LTBR", "C2b -> cDC1: LTa1b2 (LTA+LTB) -> LTBR"),
]:
    row_m = n2_cd8[(n2_cd8["source"] == src) & (n2_cd8["target"] == tgt) & (n2_cd8["interaction_name"] == inter_nm)].iloc[0]
    n2_scope_rows.append({
        "cohort": "GSE314596_Key_Candidate_Axis",
        "item": disp_label,
        "value": (f"ligand={row_m['ligand']}, receptor={row_m['receptor']}, prob={row_m['prob']:.4f}, "
                  f"p_global={row_m['pval_global']:.6f}, FDR_global={row_m['fdr_global']:.5f}, "
                  f"p_donor_strat={row_m['pval_donor_strat']:.6f}, FDR_donor_strat={row_m['fdr_donor_strat']:.5f}, "
                  f"coexpr_arteries={int(row_m['n_donors_both_expressed'])}/{int(row_m['n_donors_both_present'])}, "
                  f"ge3cells_arteries={int(row_m['n_donors_ge3cells_both_expr'])}"),
        "audit_clarification": "Denominator is arteries where BOTH source and target are present (25 for Lymphatic, 26 for C2b/cDC1). Note LTA_LTB_LTBR has ligand=LTa1b2 and receptor=LTBR (correcting upstream CellChatDB interaction_name_2 string 'LTA - (LTB+LTBR)'). Candidate transcriptional axis only; spatial proximity & functional causality remain to be validated.",
    })
pd.DataFrame(n2_scope_rows).to_csv(T / "N2_N3_AdaptedCellChat_Scope_and_Audit_Summary_v3.csv", index=False, encoding="utf-8-sig")

# ==============================================================================
# PHASE 5: E0 v3 CALIBRATION LEDGER & E1 CELL-DEFINITION SCOPE + UMAP BOUNDARY
# ==============================================================================
e0_v3_rows = [
    {
        "revision_item": "Item_1_TCR_STARTRAC_and_Old_v1_Calibration",
        "v2_issue_flagged_by_audit": "0.374472 (Bhattacharyya sum(sqrt(pa*pb))) mislabeled as STARTRAC_pIndex_tran; expa normalized by log2(N_cells) instead of log2(N_clonotypes); v2 E0 misquoted old buggy v1 gate as '6/7 & 3/3'.",
        "v3_resolution": (f"Retained verified Tier 1=737, 47/56 (83.93%), 25/29 (86.21%), 2/726 (0.28%). Implemented official Zhang et al. Nature 2018 formulas (Japrin/STARTRAC R/startrac.R L130-137, L236-250; independent Python code): Tier 1 STARTRAC_pIndex_tran=0.310930, expa S1/S2/S3=0.0393/0.0235/0.0810; separately labeled Bhattacharyya_overlap=0.374472 and Legacy_cellnorm_expa=0.1050/0.0591/0.1736 across all 4 tiers + TRB-only. Programmatically calibrated old buggy v1 gate (n=103): broad S1=7/9 (77.78%), strict4=6/7 (85.71%), strict TCF7-only=6/7 (85.71%), old S5 any-TCF7=10/11 (90.91%); retracted unverified v2 E0 '3/3' transcription error."),
        "verification_files": "L2_GSE222318_STARTRAC_and_Bhattacharyya_v3.csv; S5_GSE222318_TCR_SingleLesion_Errata_v3.csv; Fig04_v3; Fig06_v3; Fig09_v3",
    },
    {
        "revision_item": "Item_2_R1_ULM_vs_AUCell_Coverage",
        "v2_issue_flagged_by_audit": "Claimed '0 NaN' for R1 ISG without restricting to ULM; AUCell actually has 241/266 (25 NaNs across all 6 states).",
        "v3_resolution": "Explicitly restricted zero-missing statement strictly to ULM (266/266 in all 6 states; ISG STAT1=2.5147, IRF1=3.9227). Documented AUCell evaluable coverage=241/266 and exported all 25 unreturned repressor TFs (<5 positive-MoR DoRothEA targets) without imputing NaNs.",
        "verification_files": "R1_GSE314596_TF_regulon_coverage_and_AUCell_missing25_v3.csv; Fig08_v3",
    },
    {
        "revision_item": "Item_3_CellChat_Intersection_GSE131778_and_Fig07CD",
        "v2_issue_flagged_by_audit": "38,955/38,622 donor-strat counts were computed inside the 40,632 exported global edges (not unfiltered 60,326); GSE131778 had 1 orig.ident label (global perm only); Fig07C legend implied uniform /26 denominator; Fig07D misdisplayed LTB on receptor side.",
        "v3_resolution": "Explicitly labeled 38,955/38,622 as the intersection within the 40,632 exported globally significant edges (unfiltered 60,326 donor-strat total unverified/not claimed). Noted GSE131778 single orig.ident -> global 1,000-perm only. Updated Fig07_v3 Panel C to per-axis denominator (25 for Lymphatic, 26 for others) and Panel D to 'LTa1b2 (LTA+LTB) -> LTBR -> cDC1'.",
        "verification_files": "N2_N3_AdaptedCellChat_Scope_and_Audit_Summary_v3.csv; Fig07_v3",
    },
    {
        "revision_item": "Item_4_HTML_Broken_Links_Fig03_Fig05_and_P00561",
        "v2_issue_flagged_by_audit": "v2 HTML Fig01-03 pointed to non-existent filenames; old Fig03 hyped ACS 4.56x (df=0 pooled); old Fig05 claimed MI 'caused' OXPHOS 'collapse' & plotted pooled LVEF slope; Fig06/09 called P=0.0561 'borderline' without explicitly stating >0.05 alongside C2b P=0.1601.",
        "v3_resolution": "Rendered revised Fig03_v3 & Fig05_v3 (removing causal verbs & ACS population inference; showing flat within-HF CD127 slope & Unique-22 C2 P=0.0561 / C2b P=0.1601 both >0.05). Updated Fig06_v3 & Fig09_v3 to explicitly state C2 P=0.0561 & C2b P=0.1601 (both > 0.05). Built v3 9-figure HTML with exact verified Fig01/02 v1 filenames + Fig03_v3..Fig09_v3 and automated existence assertion on every <img> and <a> link.",
        "verification_files": "Fig03_v3..Fig09_v3; reports/收官勘误最终闭环与复核交接_20261124_v3/01_九图全链最终修订总览.html",
    },
    {
        "revision_item": "Item_5_Cell_Definition_Scope_and_UMAP_Boundary",
        "v2_issue_flagged_by_audit": "Needed explicit non-interchangeable scope separation between Luo Fig 3.11 cluster definition, project coronary C2 & C2b, and external single-lesion TCR S1/S3 rule; needed explicit statement that errata did not add new UMAP tightness controls.",
        "v3_resolution": "Created E1_Cell_Definition_Scope_and_UMAP_Boundary_v3.csv and explicit scope table in handoff doc & Fig06_v3 separating all 5 cell-definition scopes, and explicitly stated that original CD8 UMAP boundary tightness cause was NOT re-tested in v2/v3 and remains undetermined.",
        "verification_files": "E1_Cell_Definition_Scope_and_UMAP_Boundary_v3.csv; Fig06_v3; 00_交接给GPT最终复核验收稿_v3.md",
    },
    {
        "revision_item": "Item_6_Scoped_Preservation_and_Clinical_Crosswalk",
        "v2_issue_flagged_by_audit": "Preservation claims should strictly match audited manifests/runtime receipts; 4 non-unique ICM clinical samples (sample19/26/37/47) should be stated as verification requirement with outreach decided by project lead.",
        "v3_resolution": "Strictly scoped preservation claims in delivery_QA_v3.json & handoff to verified SHA manifests (AGENTS.md, 12 frozen inputs, 3 v1 manifests [26/51/33], full v2 package [22 tables + 10 figs + 30 remote files]) plus archived runtime server pre/post RDS hashes (no server reconnect in local v3). Listed sample19/26/37/47 clinical crosswalk solely as verification requirement to be decided by project lead.",
        "verification_files": "results/LUO_CLOSURE_ERRATA_v3/run01/delivery_QA_v3.json; 00_交接给GPT最终复核验收稿_v3.md",
    },
]
pd.DataFrame(e0_v3_rows).to_csv(T / "E0_Errata_v3_Calibration_Ledger.csv", index=False, encoding="utf-8-sig")

e1_rows = [
    {
        "definition_layer": "1. 罗论文人颈动脉图 3.11 原文簇级定义",
        "applicable_cells_and_cohort": "罗学位论文人颈动脉 CD8A+ 重聚类 9 簇中之簇 5（原文观察比例 35.7%）",
        "operational_rule": "簇级 TCF7 检出率最高，同时群体表达 CCR7、SELL、CD44",
        "interchangeable_with_other_layers": "否（仅作跨队列簇级识别逻辑参照，35.7% 为原队列观察值）",
        "validated_vs_pending": "已核对原文（论文第 32–33 页，PDF 第 48–49 页）",
    },
    {
        "definition_layer": "2. 本项目冠脉纯 RNA 入口 C2 簇（LUO_CD8AB）",
        "applicable_cells_and_cohort": "GSE314596 26 条人冠脉 16,657 纯 CD8αβ+ 中的 C2（2,440 细胞，14.65%，26/26 检出，25/26 >=10）",
        "operational_rule": "沿用罗图 3.11 簇级识别逻辑：11 簇中 TCF7 检出率最高（65.49%），同时表达 CCR7 (64.51%)、SELL (65.98%)、CD44 (72.17%)",
        "interchangeable_with_other_layers": "否（为本项目冠脉纯 RNA 入口簇；原 CD8 UMAP 边界紧密主因未在本轮勘误中新增高维邻域对照，仍属未定）",
        "validated_vs_pending": "已验证簇级 marker 与 26 样本复现；UMAP 紧密主因待定，功能性干性待验证",
    },
    {
        "definition_layer": "3. 本项目蛋白质控 + CD69/CD95 辅助细分 C2b",
        "applicable_cells_and_cohort": "GSE314596 蛋白质控后 15,973 单阳 CD8 中的 C2 (2,153) → C2b (704, 4.41%, 26/26) vs C2a (1,449)",
        "operational_rule": "本项目新增 CITE-seq 蛋白细分：C2 内 CD69.1 >= 2.06 且 CD95 >= 1.95 CLR；未参与分组的 CD45RO 在 20/21 可比样本中 C2b 更高",
        "interchangeable_with_other_layers": "否（属于本项目蛋白细分定义，非罗论文原文定义）",
        "validated_vs_pending": "已验证蛋白细分与正交 CD45RO 复现；体内自我更新能力与流式活细胞分选功能待验证",
    },
    {
        "definition_layer": "4. 外部单病变主动脉逐细胞 TCR 状态规则（GSE222318）",
        "applicable_cells_and_cohort": "GSE222318_AZ_AT3 单个升主动脉病变（N=1），修正 Tier 1 = 737 配对 TCR 纯 CD8αβ+ 细胞",
        "operational_rule": "逐细胞规则：S1 = (TCF7|LEF1|CCR7|SELL|IL7R)>0 且 GZMB=PRF1=GNLY=0；S3 = (GZMB|PRF1|GNLY)>0；S2 = 其余细胞；另设严格 TCF7>0 非杀伤子集",
        "interchangeable_with_other_layers": "否（与冠脉 C2/C2b 成员资格不可互换；仅反映单病变横断面同源克隆共存）",
        "validated_vs_pending": "已验证共享计数 47/56、25/29 及官方 STARTRAC-tran=0.3109；分化方向与多病变复现待验证",
    },
    {
        "definition_layer": "5. 外部颈动脉配对斑块核心单基因检出观察（GSE159677）",
        "applicable_cells_and_cohort": "GSE159677 3 例患者同体配对斑块核心 AC vs 邻近血管 PA（共 6,450 CD8 细胞）",
        "operational_rule": "逐患者比较 CD8 中 TCF7 单基因 RNA 检出率（7.01% vs 3.28%；9.30% vs 8.62%；15.64% vs 11.17%）及 CD8_TEM 比例",
        "interchangeable_with_other_layers": "否（衡量单基因检出率，不可直接换算为冠脉 C2b 丰度）",
        "validated_vs_pending": "已验证 3/3 患者同向高于邻近血管；大样本量复现待验证",
    },
]
pd.DataFrame(e1_rows).to_csv(T / "E1_Cell_Definition_Scope_and_UMAP_Boundary_v3.csv", index=False, encoding="utf-8-sig")

summary_out = {
    "status": "REBUILD_TCR_AND_AUDITS_V3_COMPLETE",
    "Tier1_737_S1_to_S3": f"{int(t1_s13['expanded_S1_clones_shared_with_S3'])}/{int(t1_s13['expanded_S1_clones'])} ({t1_s13['expanded_S1_to_S3_sharing_pct']}%)",
    "Tier1_737_STARTRAC_pIndex_tran_author": float(t1_s13["STARTRAC_pIndex_tran_author_formula"]),
    "Tier1_737_Bhattacharyya_overlap": float(t1_s13["Bhattacharyya_overlap_coef"]),
    "Tier1_737_STARTRAC_expa_author_S1_S2_S3": [
        float(t1_s13["STARTRAC_expa_author_S1"]),
        float(t1_s13["STARTRAC_expa_author_S2"]),
        float(t1_s13["STARTRAC_expa_author_S3"]),
    ],
    "Old_Buggy_103_calibrated": {
        "broad_S1_to_S3": f"{int(old_s13['expanded_S1_clones_shared_with_S3'])}/{int(old_s13['expanded_S1_clones'])} ({old_s13['expanded_S1_to_S3_sharing_pct']}%)",
        "strict_TCF7only_noncyto": f"{int(old_s13['strict_TCF7only_noncyto_to_S3_clones'])}/{int(old_s13['strict_TCF7only_noncyto_exp_clones'])} ({old_s13['strict_TCF7only_noncyto_to_S3_pct']}%)",
        "any_TCF7pos": f"{int(old_s13['any_TCF7pos_to_S3_clones'])}/{int(old_s13['any_TCF7pos_exp_clones'])} ({old_s13['any_TCF7pos_to_S3_pct']}%)",
    },
    "R1_ULM_evaluable": "266/266 (0 NaN)",
    "R1_AUCell_evaluable": "241/266 (25 repressor TFs NaN preserved)",
    "N2_filtered_intersection": f"{int((n2_all['pval_donor_strat']<=0.05).sum())} / {len(n2_all)} exported global edges",
}
dump(R / "v3_tcr_and_audits_done.json", summary_out)
print(json.dumps(summary_out, ensure_ascii=False, indent=2))
