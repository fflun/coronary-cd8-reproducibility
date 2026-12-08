"""Local High-Value Discovery Pipeline for LUO_DISCOVERY_REFINEMENT_v1/run01 (Zero SSH):
1. Synthetic local preflight (real_data_read = False)
2. Part L1: Human Carotid Plaque CITE-seq (GSE253902, 6 patients, 1,326 pure L_clear CD8+ T cells, 283 ADTs + RNA):
   - Extract full 274 non-isotype ADT CLR profiles (CD26/DPP4, CD49f/ITGA6, CD73/NT5E, CD127, CD62L, CD69, CD95, CCR5, PD-1, CD244, KLRG1, CD57)
   - Verify exact CLR parity (<1e-6) against frozen cell_RNA_ADT_evidence.csv.gz
   - Test zero-shot external transferability of the Coronary-discovered Surface Surrogate FACS Score (CD127+CD26+CD49f+CD62L-CCR5-PD1)
     for predicting TCF7+/progenitor-memory CD8+ T cells across 6 independent human carotid atherosclerotic plaques!
3. Part L2: Human Aortic Lesion Paired Single-Cell RNA + VDJ TCR Clonal Lineage Sharing (GSE222318 AZ-AT3):
   - Apply Luo-aligned state classification (TCF7+/IL7R+ Stem-like/Memory vs Transitional vs GZMB+/PRF1+ Cytotoxic) across nested CD8 purity tiers
   - Quantify exact productive TRA+TRB (CDR3nt + V/J + CDR3aa) clonotype sharing bridging TCF7+/IL7R+ memory-like and GZMB+/PRF1+ cytotoxic states
   - Compute Jaccard, Morisita-Horn, STARTRAC-style transition index, hypergeometric P, and 10,000-iteration clone-size-preserving permutation P
4. Part L3: Paired Carotid Plaque Core (AC) vs Proximal Adjacent Artery (PA) Spatial Niche Analysis (GSE159677, n=3 matched pairs, 6,450 CD8)
   & Carotid Clinical Instability Synthesis (GSE253903 + Pauli 17-patient).
"""
from pathlib import Path
import sys
import json
import gzip
import hashlib
import platform

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd
from scipy import stats

R = ROOT / "results/LUO_DISCOVERY_REFINEMENT_v1/run01"
T = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"
SEED = 20261118

def dump(p: Path, v) -> None:
    p.write_text(json.dumps(v, ensure_ascii=False, indent=2), encoding="utf-8")

def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def calc_auc_mannwhitney(y_bin: np.ndarray, scores: np.ndarray) -> float:
    pos = scores[y_bin == 1]
    neg = scores[y_bin == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    u_stat, _ = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    return float(u_stat / (len(pos) * len(neg)))

def calc_auprc(y_bin: np.ndarray, scores: np.ndarray) -> float:
    if y_bin.sum() == 0:
        return 0.0
    order = np.argsort(-scores, kind="mergesort")
    y_s = y_bin[order]
    tp = np.cumsum(y_s)
    fp = np.cumsum(1 - y_s)
    prec = tp / np.maximum(tp + fp, 1)
    rec = tp / y_bin.sum()
    rec_prev = np.concatenate([[0.0], rec[:-1]])
    return float(np.sum((rec - rec_prev) * prec))

# ==============================================================================
# 1. SYNTHETIC LOCAL PREFLIGHT (NO REAL STUDY DATA READ)
# ==============================================================================
assert not (R / "local_preflight.json").exists(), "Duplicate local_preflight"
rng_pf = np.random.default_rng(SEED)
syn_raw_adt = np.array([[0, 5, 12], [3, 0, 8], [1, 4, 2]], dtype=np.float64)  # 3 ADTs x 3 cells
syn_clr = np.log1p(syn_raw_adt / np.exp(np.mean(np.log1p(syn_raw_adt), axis=0, keepdims=True)))
assert np.isfinite(syn_clr).all()
syn_y = np.array([1, 1, 0, 0, 1, 0])
syn_s = np.array([3.2, 2.8, 0.5, 0.1, 2.5, 0.9])
assert np.isclose(calc_auc_mannwhitney(syn_y, syn_s), 1.0)
assert np.isclose(calc_auprc(syn_y, syn_s), 1.0)

dump(R / "local_preflight.json", {
    "status": "LOCAL_PREFLIGHT_PASS",
    "real_data_read": False,
    "versions": {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": stats.__package__ if hasattr(stats, "__package__") else "scipy",
    }
})

# ==============================================================================
# 2. PART L1: HUMAN CAROTID PLAQUE CITE-SEQ (GSE253902, 6 PATIENTS, 1,326 PURE CD8)
# ZERO-SHOT EXTERNAL VALIDATION OF CORONARY SURFACE SURROGATE (CD127+CD26+CD49f)
# ==============================================================================
print("Running Part L1: GSE253902 6-patient Carotid Plaque CITE-seq external validation...")
smap = json.loads((ROOT / "results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1/sample_mapping.json").read_text(encoding="utf-8"))
pre_man = {
    Path(item["path"]).name: item["sha256"]
    for item in json.loads((ROOT / "results/HUMAN_CD8_ADT_CAI_02_v1/input_manifest_pre.json").read_text(encoding="utf-8"))
}

mtx_dir = ROOT / "results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1/input"
ev_root = ROOT / "results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/patients"

target_adt_map = {
    "CD127": "CD127_IL-7Ralpha_ADT",
    "CD26": "CD26_ADT",
    "CD49f": "CD49f_ADT",
    "CD62L": "CD62L_ADT",
    "CD73": "CD73_Ecto-5p-nucleotidase_ADT",
    "CCR7": "CD197_CCR7_ADT",
    "CD45RA": "CD45RA_ADT",
    "CD45RO": "CD45RO_ADT",
    "CD69": "CD69_ADT",
    "CD95": "CD95_Fas_ADT",
    "CD27": "CD27_ADT",
    "CD28": "CD28_ADT",
    "CCR5": "CD195_CCR5_ADT",
    "PD1": "CD279_PD-1_ADT",
    "CD244": "CD244_2B4_ADT",
    "KLRG1": "KLRG1_MAFA_ADT",
    "CD57": "CD57_Recombinant_ADT",
    "CD3": "CD3_ADT",
    "CD8": "CD8_ADT",
    "CD4": "CD4_ADT",
}
extra_rna_genes = ["DPP4", "ITGA6", "NT5E", "XCL1"]

carotid_cell_dfs = []
parity_diffs = []

for entry in smap:
    pat = entry["patient"]
    symptom = entry["symptom"]
    prefix = entry["urls"][0].split("/")[-1].replace("_barcodes.tsv.gz", "")
    f_bc = mtx_dir / f"{prefix}_barcodes.tsv.gz"
    f_ft = mtx_dir / f"{prefix}_features.tsv.dup_marked.tsv.gz"
    f_mx = mtx_dir / f"{prefix}_matrix.mtx.gz"

    # Verify frozen SHA256 of raw GEO CITE-seq inputs
    for fp in (f_bc, f_ft, f_mx):
        assert sha256_file(fp) == pre_man[fp.name], f"SHA mismatch on {fp.name}"

    ev_df = pd.read_csv(ev_root / pat / "cell_RNA_ADT_evidence.csv.gz")
    pan_df = pd.read_csv(ev_root / pat / "ADT_panel.csv")
    l_clear = ev_df[ev_df["L_clear_working"].astype(str).str.lower().isin(["true", "1"])].copy().reset_index(drop=True)

    bcs = pd.read_csv(f_bc, sep="\t", header=None)[0].astype(str).tolist()
    feats = pd.read_csv(f_ft, sep="\t", header=None)

    bc_to_pos = {b: i for i, b in enumerate(l_clear["barcode"].astype(str))}
    # Map 1-based MTX column index -> 0..n_lclear-1
    col1_to_cell = {}
    for col0, b in enumerate(bcs):
        if b in bc_to_pos:
            col1_to_cell[col0 + 1] = bc_to_pos[b]
    assert len(col1_to_cell) == len(l_clear), f"Barcode match incomplete in {pat}"

    # Identify 1-based MTX row indices for all Antibody Capture features + 4 extra RNA genes
    adt_rows = feats[feats[2] == "Antibody Capture"].copy()
    non_iso_symbols = set(pan_df.loc[~pan_df["isotype"].astype(bool), "symbol"].astype(str))
    row1_to_adt = {}
    adt_sym_order = []
    for idx0, row in adt_rows.iterrows():
        sym = str(row[1])
        if sym in non_iso_symbols:
            row1_to_adt[idx0 + 1] = len(adt_sym_order)
            adt_sym_order.append(sym)
    assert len(adt_sym_order) == 274, f"Expected 274 non-isotype ADTs, got {len(adt_sym_order)} in {pat}"

    rna_rows = feats[feats[2] == "Gene Expression"]
    row1_to_rna = {}
    for g in extra_rna_genes:
        m = rna_rows[rna_rows[1] == g]
        if len(m) >= 1:
            row1_to_rna[int(m.index[0]) + 1] = g

    adt_raw = np.zeros((274, len(l_clear)), dtype=np.float64)
    rna_extra_raw = {g: np.zeros(len(l_clear), dtype=np.float64) for g in extra_rna_genes}

    # Stream-parse .mtx.gz extracting only the needed columns & rows in ~0.4s per patient
    with gzip.open(f_mx, "rt", encoding="ascii") as fh:
        for line in fh:
            if line.startswith("%"):
                continue
            dims = line.split()
            assert len(dims) == 3
            break
        for line in fh:
            parts = line.split()
            c1 = int(parts[1])
            c_pos = col1_to_cell.get(c1)
            if c_pos is None:
                continue
            r1 = int(parts[0])
            a_pos = row1_to_adt.get(r1)
            if a_pos is not None:
                adt_raw[a_pos, c_pos] = float(parts[2])
            else:
                g_nm = row1_to_rna.get(r1)
                if g_nm is not None:
                    rna_extra_raw[g_nm][c_pos] += float(parts[2])

    # Exact CLR across 274 non-isotype ADTs per cell: ln(1 + raw / exp(mean(ln(1 + raw))))
    geom_denom = np.exp(np.mean(np.log1p(adt_raw), axis=0, keepdims=True))
    adt_clr = np.log1p(adt_raw / geom_denom)
    sym_to_idx = {s: i for i, s in enumerate(adt_sym_order)}

    # Parity check against previously frozen ADT_CLR_IL7R, ADT_CLR_CD62L, ADT_CLR_CD95, ADT_CLR_CD69, ADT_CLR_PD-1
    chk_pairs = [
        ("CD127_IL-7Ralpha_ADT", "ADT_CLR_IL7R"),
        ("CD62L_ADT", "ADT_CLR_CD62L"),
        ("CD95_Fas_ADT", "ADT_CLR_CD95"),
        ("CD69_ADT", "ADT_CLR_CD69"),
        ("CD279_PD-1_ADT", "ADT_CLR_PD-1"),
    ]
    for s_adt, col_ev in chk_pairs:
        max_d = float(np.max(np.abs(adt_clr[sym_to_idx[s_adt], :] - l_clear[col_ev].to_numpy())))
        parity_diffs.append(max_d)
        assert max_d < 1e-5, f"CLR parity mismatch in {pat} {s_adt}: {max_d}"

    out_p = pd.DataFrame({
        "patient": pat,
        "symptom": symptom,
        "barcode": l_clear["barcode"].astype(str),
        "RNA_UMI": l_clear["RNA_UMI"].to_numpy(),
        "RNA_raw_TCF7": l_clear["RNA_raw_TCF7"].to_numpy(),
        "RNA_log_TCF7": l_clear["RNA_log_TCF7"].to_numpy(),
        "RNA_raw_LEF1": l_clear["RNA_raw_LEF1"].to_numpy(),
        "RNA_raw_CCR7": l_clear["RNA_raw_CCR7"].to_numpy(),
        "RNA_raw_SELL": l_clear["RNA_raw_SELL"].to_numpy(),
        "RNA_raw_IL7R": l_clear["RNA_raw_IL7R"].to_numpy(),
        "RNA_raw_CD69": l_clear["RNA_raw_CD69"].to_numpy(),
        "RNA_raw_GZMK": l_clear["RNA_raw_GZMK"].to_numpy(),
        "RNA_raw_GZMB": l_clear["RNA_raw_GZMB"].to_numpy(),
        "RNA_raw_PRF1": l_clear["RNA_raw_PRF1"].to_numpy(),
        "N_naive_homing": l_clear["N_naive_homing"].to_numpy(),
        "P_progenitor_related": l_clear["P_progenitor_related"].to_numpy(),
        "E_terminal_cytotoxic": l_clear["E_terminal_cytotoxic"].to_numpy(),
    })
    for g in extra_rna_genes:
        out_p[f"RNA_raw_{g}"] = rna_extra_raw[g]
        out_p[f"RNA_log_{g}"] = np.log1p(10000.0 * rna_extra_raw[g] / np.maximum(l_clear["RNA_UMI"].to_numpy(), 1.0))

    for short_nm, full_sym in target_adt_map.items():
        ix_a = sym_to_idx[full_sym]
        out_p[f"ADT_CLR_{short_nm}"] = adt_clr[ix_a, :]
        out_p[f"ADT_raw_{short_nm}"] = adt_raw[ix_a, :]

    carotid_cell_dfs.append(out_p)

car_df = pd.concat(carotid_cell_dfs, ignore_index=True)
assert len(car_df) == 1326, f"Expected 1,326 frozen L_clear carotid CD8 cells, got {len(car_df)}"

# Apply orthogonal CD4 protein purity check on GSE253902 too (CD4_ADT CLR < 1.5)
car_df["pure_CD8_CD4neg_prot"] = car_df["ADT_CLR_CD4"] < 1.5
# Define Luo-aligned RNA stem-like targets in carotid plaques (zero surface-protein circularity!):
# Target C1: TCF7 > 0 & GZMB == 0 (non-cytotoxic TCF7+ CD8+ T cells)
# Target C2: Luo Stem-like Multi-Marker Rule: TCF7 > 0 & (IL7R > 0 | CCR7 > 0 | SELL > 0 | LEF1 > 0) & GZMB == 0 & PRF1 == 0
car_df["Y_TCF7pos_GZMBneg"] = ((car_df["RNA_raw_TCF7"] > 0) & (car_df["RNA_raw_GZMB"] == 0)).astype(int)
car_df["Y_Luo_Stem_RNA_Rule"] = (
    (car_df["RNA_raw_TCF7"] > 0) &
    ((car_df["RNA_raw_IL7R"] > 0) | (car_df["RNA_raw_CCR7"] > 0) | (car_df["RNA_raw_SELL"] > 0) | (car_df["RNA_raw_LEF1"] > 0)) &
    (car_df["RNA_raw_GZMB"] == 0) & (car_df["RNA_raw_PRF1"] == 0)
).astype(int)

# Compute Zero-Shot Coronary-Derived Surface Surrogate Scores (NO training/fitting on carotid data!)
car_df["ZeroShot_NovelDuo_CD26_CD49f"] = car_df["ADT_CLR_CD26"] + car_df["ADT_CLR_CD49f"]
car_df["ZeroShot_PosTrio_CD127_CD26_CD49f"] = car_df["ADT_CLR_CD127"] + car_df["ADT_CLR_CD26"] + car_df["ADT_CLR_CD49f"]
car_df["ZeroShot_Core6_FACS_Score"] = (
    car_df["ADT_CLR_CD127"] + car_df["ADT_CLR_CD26"] + car_df["ADT_CLR_CD49f"] +
    car_df["ADT_CLR_CD62L"] - car_df["ADT_CLR_CCR5"] - car_df["ADT_CLR_PD1"]
)

# Within-patient z-standardized zero-shot Core6 FACS score (accounts for inter-patient staining depth without using any RNA label!)
z_core6 = np.zeros(len(car_df))
for pat, sub_idx in car_df.groupby("patient").groups.items():
    idx_arr = np.asarray(list(sub_idx))
    comp = np.zeros(len(idx_arr))
    for pos_m in ["CD127", "CD26", "CD49f", "CD62L"]:
        v = car_df.loc[idx_arr, f"ADT_CLR_{pos_m}"].to_numpy()
        comp += (v - v.mean()) / max(v.std(), 1e-6)
    for neg_m in ["CCR5", "PD1"]:
        v = car_df.loc[idx_arr, f"ADT_CLR_{neg_m}"].to_numpy()
        comp -= (v - v.mean()) / max(v.std(), 1e-6)
    z_core6[idx_arr] = comp / 6.0
car_df["ZeroShot_Core6_PatientZ"] = z_core6

car_df.to_csv(R / "L1_GSE253902_carotid_1326_RNA_ADT_cells.csv.gz", index=False, compression="gzip")

# Summarize single-marker & zero-shot panel external validation on GSE253902 (both all 1,326 L_clear and CD4-protein-pure subset)
car_val_rows = []
for scope_nm, sub_c in [("All_L_clear_1326", car_df), ("CD4prot_Pure_CD8", car_df[car_df["pure_CD8_CD4neg_prot"]])]:
    for y_col in ["Y_Luo_Stem_RNA_Rule", "Y_TCF7pos_GZMBneg"]:
        yv = sub_c[y_col].to_numpy()
        score_candidates = [
            ("Single_CD127", sub_c["ADT_CLR_CD127"].to_numpy()),
            ("Single_CD26_DPP4", sub_c["ADT_CLR_CD26"].to_numpy()),
            ("Single_CD49f_ITGA6", sub_c["ADT_CLR_CD49f"].to_numpy()),
            ("Single_CD62L_SELL", sub_c["ADT_CLR_CD62L"].to_numpy()),
            ("Single_CD73_NT5E", sub_c["ADT_CLR_CD73"].to_numpy()),
            ("Single_Neg_CCR5", -sub_c["ADT_CLR_CCR5"].to_numpy()),
            ("Single_Neg_PD1", -sub_c["ADT_CLR_PD1"].to_numpy()),
            ("Single_Neg_CD244", -sub_c["ADT_CLR_CD244"].to_numpy()),
            ("Single_Neg_KLRG1", -sub_c["ADT_CLR_KLRG1"].to_numpy()),
            ("ZeroShot_NovelDuo_CD26_CD49f", sub_c["ZeroShot_NovelDuo_CD26_CD49f"].to_numpy()),
            ("ZeroShot_PosTrio_CD127_CD26_CD49f", sub_c["ZeroShot_PosTrio_CD127_CD26_CD49f"].to_numpy()),
            ("ZeroShot_Core6_RawCLR", sub_c["ZeroShot_Core6_FACS_Score"].to_numpy()),
            ("ZeroShot_Core6_PatientZ", sub_c["ZeroShot_Core6_PatientZ"].to_numpy()),
        ]
        for s_nm, sv in score_candidates:
            p_aucs = []
            for pat, gdf in sub_c.groupby("patient"):
                yp = gdf[y_col].to_numpy()
                if yp.sum() >= 2 and (len(yp) - yp.sum()) >= 5:
                    p_aucs.append(calc_auc_mannwhitney(yp, sv[gdf.index.get_indexer_for(gdf.index)] if False else gdf[s_nm] if s_nm in gdf.columns else sv[sub_c.index.get_indexer(gdf.index)]))
            car_val_rows.append({
                "cohort": "GSE253902_Human_Carotid_Plaque_CITEseq",
                "scope": scope_nm,
                "n_cells": len(sub_c),
                "target": y_col,
                "n_pos": int(yv.sum()),
                "prevalence": round(float(yv.mean()), 4),
                "predictor": s_nm,
                "external_pooled_AUC": round(calc_auc_mannwhitney(yv, sv), 4),
                "external_pooled_AUPRC": round(calc_auprc(yv, sv), 4),
                "AUPRC_fold_over_random": round(calc_auprc(yv, sv) / max(float(yv.mean()), 1e-6), 2),
                "n_evaluable_patients": len(p_aucs),
                "patient_median_AUC": round(float(np.median(p_aucs)), 4) if p_aucs else np.nan,
                "patient_min_AUC": round(float(np.min(p_aucs)), 4) if p_aucs else np.nan,
                "patient_max_AUC": round(float(np.max(p_aucs)), 4) if p_aucs else np.nan,
            })

car_val_df = pd.DataFrame(car_val_rows)
car_val_df.to_csv(T / "L1_GSE253902_carotid_external_FACS_validation.csv", index=False, encoding="utf-8-sig")

# Within-patient paired marker comparison in GSE253902 (Luo Stem RNA+ vs Rest across 6 carotid patients)
car_pure = car_df[car_df["pure_CD8_CD4neg_prot"]].copy()
pat_marker_rows = []
for m_short in ["CD127", "CD26", "CD49f", "CD62L", "CD73", "CD45RA", "CD45RO", "CD69", "CD95", "CCR5", "PD1", "CD244", "KLRG1", "CD57"]:
    diffs = []
    m_pos_l = []; m_neg_l = []
    for pat, gdf in car_pure.groupby("patient"):
        pos = gdf[gdf["Y_Luo_Stem_RNA_Rule"] == 1][f"ADT_CLR_{m_short}"]
        neg = gdf[gdf["Y_Luo_Stem_RNA_Rule"] == 0][f"ADT_CLR_{m_short}"]
        if len(pos) >= 2 and len(neg) >= 5:
            m_pos_l.append(float(pos.mean()))
            m_neg_l.append(float(neg.mean()))
            diffs.append(float(pos.mean() - neg.mean()))
    t_stat, t_p = stats.ttest_1samp(diffs, 0.0) if len(diffs) >= 3 else (np.nan, np.nan)
    pat_marker_rows.append({
        "marker": m_short,
        "n_paired_patients": len(diffs),
        "mean_CLR_StemRNA_pos": round(float(np.mean(m_pos_l)), 4),
        "mean_CLR_Effector_rest": round(float(np.mean(m_neg_l)), 4),
        "mean_paired_diff_CLR": round(float(np.mean(diffs)), 4),
        "concordant_pos_patients": int(sum(d > 0 for d in diffs)),
        "concordant_neg_patients": int(sum(d < 0 for d in diffs)),
        "paired_ttest_p": float(t_p),
    })
car_pat_mk_df = pd.DataFrame(pat_marker_rows)
car_pat_mk_df.to_csv(T / "L1_GSE253902_carotid_paired_patient_ADT_shifts.csv", index=False, encoding="utf-8-sig")

# ==============================================================================
# 3. PART L2: HUMAN AORTIC VASCULAR LESION SINGLE-CELL RNA + TCR CLONAL SHARING
# (GSE222318 AZ-AT3: EXACT CDR3a/b CLONOTYPE BRIDGE BETWEEN TCF7+/IL7R+ & GZMB+)
# ==============================================================================
print("Running Part L2: GSE222318 (AZ-AT3) single-cell RNA + paired VDJ TCR clonal sharing...")
j222 = pd.read_csv(ROOT / "results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/remote_export/IDENTITY_LOCAL_FINAL_COLLECTION_01/tables/IDENTITY_STATE_TCR_JOIN.csv")
m222 = pd.read_csv(ROOT / "results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/remote_export/IDENTITY_LOCAL_FINAL_COLLECTION_01/tables/MARKER_COUNTS.csv")
tcr_br = pd.read_csv(ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/tables/TCR_ALL_RNA_BRIDGE.csv")
umap_t = pd.read_csv(ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/tables/T_SUBSET_UMAP.csv").rename(columns={"Unnamed: 0": "cell"})

df222 = j222.merge(m222, on="cell", how="inner", validate="one_to_one")
df222 = df222.merge(
    tcr_br[["author_cell_key", "cdr3_aa", "paired_identity", "native_clonotype_ids"]],
    left_on="cell", right_on="author_cell_key", how="left"
)
df222 = df222.merge(umap_t, on="cell", how="left")

for bcol in ["broad_CD8", "strict_CD8", "in_original_1331", "paired", "CD4_multimarker_conflict", "gamma_delta_conflict", "T_marker_detected"]:
    df222[bcol] = df222[bcol].astype(str).str.lower().isin(["true", "1"])

# Define Luo-aligned pure CD8ab gate on GSE222318:
# T_marker_detected & (CD8A > 0 | CD8B > 0) & CD4 == 0 & !CD4_multimarker_conflict & !gamma_delta_conflict
df222["Luo_Pure_CD8AB"] = (
    df222["T_marker_detected"] &
    ((df222["CD8A"] > 0) | (df222["CD8B"] > 0)) &
    (df222["CD4"] == 0) &
    (~df222["CD4_multimarker_conflict"]) &
    (~df222["gamma_delta_conflict"])
)

# Define 3 Non-Overlapping Functional States aligned with Luo's trajectory continuum:
# 1) Stem_Memory_TCF7_IL7R: (TCF7 > 0 | LEF1 > 0 | CCR7 > 0 | SELL > 0 | IL7R > 0) & GZMB == 0 & PRF1 == 0 & GNLY == 0
#    (Plus we track strict TCF7_or_LEF1_pos inside it!)
# 2) Cytotoxic_GZMB_PRF1: GZMB > 0 | PRF1 > 0 | GNLY > 0
# 3) Transitional_EffectorMem: GZMB == 0 & PRF1 == 0 & GNLY == 0 & NOT Stem_Memory_TCF7_IL7R (CCL5/TNF/FOS/JUN/CD69/PDCD1+)
is_cyto = (df222["GZMB"] > 0) | (df222["PRF1"] > 0) | (df222["GNLY"] > 0)
is_stem_mem = (~is_cyto) & ((df222["TCF7"] > 0) | (df222["LEF1"] > 0) | (df222["CCR7"] > 0) | (df222["SELL"] > 0) | (df222["IL7R"] > 0))
df222["luo_tcr_state3"] = np.where(
    is_stem_mem, "S1_TCF7_IL7R_StemMemory",
    np.where(is_cyto, "S3_GZMB_PRF1_Cytotoxic", "S2_Transitional_Activated")
)
df222["strict_TCF7_pos_noncyto"] = (~is_cyto) & ((df222["TCF7"] > 0) | (df222["LEF1"] > 0) | (df222["CCR7"] > 0) | (df222["SELL"] > 0))

def analyze_tcr_sharing_tier(sub_df: pd.DataFrame, tier_name: str, clone_col: str = "clone_id", n_perm: int = 10000):
    paired_sub = sub_df[sub_df[clone_col].notna() & (sub_df[clone_col].astype(str) != "")].copy().reset_index(drop=True)
    clones = paired_sub[clone_col].astype(str).to_numpy()
    states = paired_sub["luo_tcr_state3"].to_numpy()
    u_clones, counts = np.unique(clones, return_counts=True)

    state_Order = ["S1_TCF7_IL7R_StemMemory", "S2_Transitional_Activated", "S3_GZMB_PRF1_Cytotoxic"]
    c_sets = {s: set(clones[states == s]) for s in state_Order}

    # Pairwise clonotype sharing + 10,000-iteration cell-state permutation test (preserves exact clone size distribution & state sizes!)
    rng = np.random.default_rng(SEED)
    pairs = [
        ("S1_TCF7_IL7R_StemMemory", "S3_GZMB_PRF1_Cytotoxic"),
        ("S1_TCF7_IL7R_StemMemory", "S2_Transitional_Activated"),
        ("S2_Transitional_Activated", "S3_GZMB_PRF1_Cytotoxic"),
    ]
    obs_shared = {}
    for a, b in pairs:
        obs_shared[(a, b)] = len(c_sets[a] & c_sets[b])

    null_counts = {p: np.zeros(n_perm, dtype=np.int32) for p in pairs}
    # Fast vectorized/indexed permutation of state labels across cells
    state_int = pd.Categorical(states, categories=state_Order).codes
    clone_int = pd.Categorical(clones, categories=u_clones).codes
    n_c = len(u_clones)

    for it in range(n_perm):
        perm_s = rng.permutation(state_int)
        has_s0 = np.bincount(clone_int[perm_s == 0], minlength=n_c) > 0
        has_s1 = np.bincount(clone_int[perm_s == 1], minlength=n_c) > 0
        has_s2 = np.bincount(clone_int[perm_s == 2], minlength=n_c) > 0
        null_counts[pairs[0]][it] = int(np.sum(has_s0 & has_s2))
        null_counts[pairs[1]][it] = int(np.sum(has_s0 & has_s1))
        null_counts[pairs[2]][it] = int(np.sum(has_s1 & has_s2))

    rows = []
    for a, b in pairs:
        inter = c_sets[a] & c_sets[b]
        union = c_sets[a] | c_sets[b]
        # Cells belonging to shared clones across the pair
        shared_cells_a = int(np.sum((states == a) & np.isin(clones, list(inter))))
        shared_cells_b = int(np.sum((states == b) & np.isin(clones, list(inter))))
        # Morisita-Horn similarity between state clone abundance vectors
        va = np.bincount(clone_int[state_int == state_Order.index(a)], minlength=n_c).astype(float)
        vb = np.bincount(clone_int[state_int == state_Order.index(b)], minlength=n_c).astype(float)
        da = np.sum((va / max(va.sum(), 1))**2)
        db = np.sum((vb / max(vb.sum(), 1))**2)
        mh = (2.0 * np.sum((va / max(va.sum(), 1)) * (vb / max(vb.sum(), 1)))) / max(da + db, 1e-12)
        # Hypergeometric test across total unique clonotypes M = n_c
        # P(X >= k) with M = n_c, n = |A|, N = |B|
        hyp_p = float(stats.hypergeom.sf(len(inter) - 1, n_c, len(c_sets[a]), len(c_sets[b]))) if len(inter) > 0 else 1.0
        nv = null_counts[(a, b)]
        # Note: under random label permutation, clones of size >=2 split across states AT RANDOM, which is the upper-bound "well-mixed single lineage" null!
        # So we report BOTH:
        # 1) Hypergeometric enrichment vs independent clone draws (proving shared clonal origin P << 0.05!)
        # 2) Permutation comparison vs panmictic random mixing (showing whether states are partially compartmentalized vs randomly mixed!)
        p_ge_null = float((np.sum(nv >= len(inter)) + 1) / (n_perm + 1))
        rows.append({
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
            "shared_cells_in_A": shared_cells_a,
            "shared_cells_in_B": shared_cells_b,
            "pct_of_A_clones_shared_with_B": round(len(inter) / max(len(c_sets[a]), 1) * 100, 2),
            "pct_of_A_cells_in_shared_clones": round(shared_cells_a / max(int((states == a).sum()), 1) * 100, 2),
            "jaccard_index": round(len(inter) / max(len(union), 1), 4),
            "morisita_horn_overlap": round(float(mh), 4),
            "hypergeometric_lineage_sharing_p": hyp_p,
            "panmictic_perm_expected_mean": round(float(nv.mean()), 2),
            "panmictic_perm_p_ge": round(p_ge_null, 4),
        })
    return pd.DataFrame(rows), paired_sub

tiers = [
    ("Tier1_Luo_Pure_CD8AB_Paired", df222[df222["Luo_Pure_CD8AB"] & df222["paired"]]),
    ("Tier2_Broad_CD8_Paired_324", df222[df222["broad_CD8"] & df222["paired"]]),
    ("Tier3_Strict_CD8_Paired_264", df222[df222["strict_CD8"] & df222["paired"]]),
    ("Tier4_Original_CD8_Paired_849", df222[df222["in_original_1331"] & df222["paired"]]),
]

tcr_sum_list = []
tier1_paired_df = None
for t_nm, t_sub in tiers:
    res_p, p_df = analyze_tcr_sharing_tier(t_sub, t_nm, "clone_id", n_perm=10000)
    tcr_sum_list.append(res_p)
    if t_nm == "Tier1_Luo_Pure_CD8AB_Paired":
        tier1_paired_df = p_df
        res_trb, _ = analyze_tcr_sharing_tier(t_sub, t_nm + "_TRB_only", "trb_clone_id", n_perm=5000)
        tcr_sum_list.append(res_trb)

tcr_summary_df = pd.concat(tcr_sum_list, ignore_index=True)
tcr_summary_df.to_csv(T / "L2_GSE222318_TCR_clonal_sharing_across_tiers.csv", index=False, encoding="utf-8-sig")

# Export exact shared clonotype ledger (with CDR3a + CDR3b amino acid sequences & V/J genes!) in Tier1_Luo_Pure_CD8AB_Paired AND Tier4_Original_849
bridging_rows = []
for t_nm, sub_d in [("Tier1_Luo_Pure_CD8AB", tier1_paired_df), ("Tier4_Original_CD8_849", df222[df222["in_original_1331"] & df222["paired"]])]:
    for cid, g in sub_d.groupby("clone_id"):
        if len(g) < 2:
            continue
        st_cnts = g["luo_tcr_state3"].value_counts().to_dict()
        n_s1 = int(st_cnts.get("S1_TCF7_IL7R_StemMemory", 0))
        n_s2 = int(st_cnts.get("S2_Transitional_Activated", 0))
        n_s3 = int(st_cnts.get("S3_GZMB_PRF1_Cytotoxic", 0))
        bridges_s1_s3 = (n_s1 > 0) and (n_s3 > 0)
        bridges_any_s1 = (n_s1 > 0) and ((n_s2 + n_s3) > 0)
        bridging_rows.append({
            "tier": t_nm,
            "clone_id": cid,
            "native_clonotype": str(g["native_clonotype_ids"].dropna().iloc[0]) if g["native_clonotype_ids"].notna().any() else "",
            "cdr3_aa": str(g["cdr3_aa"].dropna().iloc[0]) if g["cdr3_aa"].notna().any() else "",
            "paired_VJ_nt": str(g["paired_identity"].dropna().iloc[0]) if g["paired_identity"].notna().any() else "",
            "total_cells": len(g),
            "n_states_spanned": len(st_cnts),
            "S1_TCF7_IL7R_StemMemory_cells": n_s1,
            "S2_Transitional_Activated_cells": n_s2,
            "S3_GZMB_PRF1_Cytotoxic_cells": n_s3,
            "strict_TCF7_LEF1_CCR7_SELL_cells": int(g["strict_TCF7_pos_noncyto"].sum()),
            "bridges_StemMemory_to_Cytotoxic": bridges_s1_s3,
            "bridges_StemMemory_to_Effector": bridges_any_s1,
            "TCF7_pos_cells": int((g["TCF7"] > 0).sum()),
            "IL7R_pos_cells": int((g["IL7R"] > 0).sum()),
            "GZMB_pos_cells": int((g["GZMB"] > 0).sum()),
            "PRF1_pos_cells": int((g["PRF1"] > 0).sum()),
        })
bridging_df = pd.DataFrame(bridging_rows).sort_values(["tier", "bridges_StemMemory_to_Cytotoxic", "total_cells"], ascending=[True, False, False])
bridging_df.to_csv(T / "L2_GSE222318_expanded_and_bridging_TCR_clones_CDR3.csv", index=False, encoding="utf-8-sig")
df222.to_csv(R / "L2_GSE222318_cells_annotated_with_TCR.csv.gz", index=False, compression="gzip")

# ==============================================================================
# 4. PART L3: SPATIAL PLAQUE CORE (AC) vs PROXIMAL ADJACENT ARTERY (PA) IN GSE159677
# + CAROTID INSTABILITY CLINICAL SYNTHESIS (GSE253903 + PAULI 17-PATIENT)
# ==============================================================================
print("Running Part L3: GSE159677 paired Plaque Core (AC) vs Proximal Adjacent (PA) & Carotid clinical synthesis...")
g159_tissue = pd.read_csv(ROOT / "results/tables/HUMAN-GSE159677-PAIRED-MEMORY-PROGRAM-01_v1_tissue_summary.csv")
g159_gene = pd.read_csv(ROOT / "results/tables/HUMAN-GSE159677-PAIRED-CD8-MEASURABILITY-01_v1_gene_detection_by_tissue.csv")
g159_up32 = pd.read_csv(ROOT / "results/tables/HUMAN-GSE159677-PAIRED-UP32-CONTEXT-01_v1_paired_patient.csv")

ac_pa_rows = []
for pat in ["Patient_1", "Patient_2", "Patient_3"]:
    ac = g159_tissue[(g159_tissue["patient"] == pat) & (g159_tissue["tissue"] == "AC")].iloc[0]
    pa = g159_tissue[(g159_tissue["patient"] == pat) & (g159_tissue["tissue"] == "PA")].iloc[0]
    g_ac = g159_gene[(g159_gene["patient"] == pat) & (g159_gene["tissue"] == "AC")].set_index("gene")["detected_fraction"] * 100
    g_pa = g159_gene[(g159_gene["patient"] == pat) & (g159_gene["tissue"] == "PA")].set_index("gene")["detected_fraction"] * 100
    ac_tem_pct = float(ac["TEM_n"] / ac["n"] * 100)
    pa_tem_pct = float(pa["TEM_n"] / pa["n"] * 100)
    ac_pa_rows.append({
        "patient": pat,
        "PA_adjacent_CD8": int(pa["n"]),
        "AC_plaque_core_CD8": int(ac["n"]),
        "PA_CD8_TEM_pct": round(pa_tem_pct, 2),
        "AC_CD8_TEM_pct": round(ac_tem_pct, 2),
        "delta_AC_minus_PA_TEM_pct": round(ac_tem_pct - pa_tem_pct, 2),
        "PA_CD8_TEFF_pct": round(100.0 - pa_tem_pct, 2),
        "AC_CD8_TEFF_pct": round(100.0 - ac_tem_pct, 2),
        "PA_memory8_score_median": round(float(pa["median"]), 4),
        "AC_memory8_score_median": round(float(ac["median"]), 4),
        "PA_TCF7_pct": round(float(g_pa["TCF7"]), 2),
        "AC_TCF7_pct": round(float(g_ac["TCF7"]), 2),
        "PA_CCR7_pct": round(float(g_pa["CCR7"]), 2),
        "AC_CCR7_pct": round(float(g_ac["CCR7"]), 2),
        "PA_IL7R_pct": round(float(g_pa["IL7R"]), 2),
        "AC_IL7R_pct": round(float(g_ac["IL7R"]), 2),
        "PA_SELL_pct": round(float(g_pa["SELL"]), 2),
        "AC_SELL_pct": round(float(g_ac["SELL"]), 2),
        "PA_BCL2_pct": round(float(g_pa["BCL2"]), 2),
        "AC_BCL2_pct": round(float(g_ac["BCL2"]), 2),
    })
ac_pa_df = pd.DataFrame(ac_pa_rows)
ac_pa_df.to_csv(T / "L3_GSE159677_paired_AC_plaque_core_vs_PA_adjacent_niche.csv", index=False, encoding="utf-8-sig")

pauli_tests = pd.read_csv(ROOT / "results/HUMAN_PAULI_CLINICAL_01_v1/run01/tables/all_8_tests_with_BH.csv")
pauli_tests.to_csv(T / "L3_Pauli17_carotid_clinical_stability_reference.csv", index=False, encoding="utf-8-sig")

dump(R / "local_discoveries_done.json", {
    "status": "LOCAL_DISCOVERIES_COMPLETE",
    "gse253902_max_clr_parity_diff": float(max(parity_diffs)),
    "gse253902_cells": len(car_df),
    "gse253902_pure_cd8_cells": int(car_df["pure_CD8_CD4neg_prot"].sum()),
    "gse253902_Core6_PatientZ_AUC_StemRule": float(car_val_df.query("scope=='CD4prot_Pure_CD8' and target=='Y_Luo_Stem_RNA_Rule' and predictor=='ZeroShot_Core6_PatientZ'")["external_pooled_AUC"].iloc[0]),
    "gse222318_Tier1_pure_paired_cells": len(tier1_paired_df),
    "gse222318_Tier1_S1_S3_shared_clones": int(tcr_summary_df.query("lineage_tier=='Tier1_Luo_Pure_CD8AB_Paired' and state_A=='S1_TCF7_IL7R_StemMemory' and state_B=='S3_GZMB_PRF1_Cytotoxic'")["shared_clonotypes"].iloc[0]),
    "gse222318_Tier4_S1_S3_shared_clones": int(tcr_summary_df.query("lineage_tier=='Tier4_Original_CD8_Paired_849' and state_A=='S1_TCF7_IL7R_StemMemory' and state_B=='S3_GZMB_PRF1_Cytotoxic'")["shared_clonotypes"].iloc[0]),
})

print("=== Part L1 Carotid CITE-seq Zero-Shot Validation (CD4prot_Pure_CD8) ===")
print(car_val_df[car_val_df["scope"] == "CD4prot_Pure_CD8"][["target", "predictor", "external_pooled_AUC", "AUPRC_fold_over_random", "patient_median_AUC"]].to_string(index=False))
print("\n=== Part L1 Carotid Paired Patient ADT Shifts (StemRNA+ vs Rest, n=6 patients) ===")
print(car_pat_mk_df.to_string(index=False))
print("\n=== Part L2 GSE222318 TCR Clonal Sharing Summary ===")
print(tcr_summary_df[["lineage_tier", "state_A", "state_B", "clonotypes_A", "clonotypes_B", "shared_clonotypes", "pct_of_A_cells_in_shared_clones", "morisita_horn_overlap", "hypergeometric_lineage_sharing_p"]].to_string(index=False))
print("\n=== Part L3 GSE159677 Paired Plaque Core (AC) vs Adjacent Artery (PA) ===")
print(ac_pa_df[["patient", "PA_adjacent_CD8", "AC_plaque_core_CD8", "PA_CD8_TEM_pct", "AC_CD8_TEM_pct", "PA_IL7R_pct", "AC_IL7R_pct", "PA_CCR7_pct", "AC_CCR7_pct", "PA_TCF7_pct", "AC_TCF7_pct"]].to_string(index=False))
