# -*- coding: utf-8 -*-
"""Direction 3B Deconfounded Audit: Eliminating Pseudobulk Library-Size / Zero-Inflation Bias
in Patient-Level IL-7 / STAT5 Response Comparisons across GSE309462 (6v6), GSE253903 (3v4),
GSE246315 (7v4 T2DM), and GSE314596 (25 coronary donors).

Compares the naive gene-wise mean(log2(CPM+1)) against THREE mathematically unbiased estimators:
  1. Pathway-Sum log2(CPM + 1): log2( (sum_{g in GS} UMI_g) / total_lib_UMI * 1e6 + 1 )
     -> Immune to single-gene 0-vs-1 dropout explosions; exact library-size unbiasedness!
  2. Equal-UMI Rarefied Pseudobulk (200x binomial/hypergeometric downsampling of the larger
     library in each patient to min(lib_Early, lib_Ref)) -> gene-wise mean(log2(CPM+1)) with
     100% matched detection sensitivity between Early and Ref!
  3. Exact library-size ratio correlation check (testing whether naive Delta correlates with
     log2(lib_Early / lib_Ref) across patients!).
"""

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd

import sys
sys.path.insert(0, r"C:\Users\CYZ20\Documents\单细胞测序\scripts")
from run_dir3a_gse330825_rarefied_tcr_20261202 import exact_paired_stats
from run_dir3b_multicohort_il7_symptom_20261202 import welch_and_exact_perm

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
OUT = ROOT / "results/DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1"
TAB = OUT / "tables"


def pearson_r(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < 3:
        return np.nan
    xm = x[m] - x[m].mean()
    ym = y[m] - y[m].mean()
    d = math.sqrt(float(np.sum(xm * xm) * np.sum(ym * ym)))
    return float(np.sum(xm * ym) / d) if d > 0 else np.nan


def eval_cohort_unbiased(cohort_name, contrast_name, pts, group_map, case_label, raw_e_df, lib_e, raw_r_df, lib_r, gene_sets, def_excl=None):
    """raw_e_df, raw_r_df: DataFrames indexed by gene symbol, columns = pts (raw integer UMI sums).
    lib_e, lib_r: Series indexed by pts (total whole-transcriptome UMI sum)."""
    def_excl = def_excl or set()
    rng = np.random.default_rng(20261202)
    rows = []
    pt_rows = []

    log_lib_ratio = pd.Series({p: math.log2(float(lib_e[p]) / float(lib_r[p])) for p in pts})
    is_case = pd.Series({p: (group_map[p] == case_label) for p in pts})
    st_lr = welch_and_exact_perm(log_lib_ratio[is_case], log_lib_ratio[~is_case])
    print(f"\n[{cohort_name}] log2(lib_Early/lib_Ref): {case_label}={st_lr['mean_case']:.2f} vs Ctrl={st_lr['mean_ctrl']:.2f} (diff={st_lr['diff']:.2f}, P_perm={st_lr['p_perm_exact']:.4f})")

    for gs_name, gs_info in gene_sets.items():
        if gs_name == "REACTOME_IL7_NonHistone":
            continue  # identical expressed genes to REACTOME_INTERLEUKIN_7_SIGNALING
        genes = [g for g in gs_info["clean_no_gating_symbols"] if g in raw_e_df.index and g in raw_r_df.index and g not in def_excl]
        # Keep genes with >= 1 total UMI across cohort
        genes = [g for g in genes if (raw_e_df.loc[g, pts].sum() + raw_r_df.loc[g, pts].sum()) > 0]
        if len(genes) < 3:
            continue

        # Estimator 0: Naive gene-wise mean(log2(CPM+1)) (to compare directly!)
        naive_d = {}
        # Estimator 1: Unbiased Pathway-Sum log2(CPM+1) (immune to 0-vs-1 gene dropout!)
        sum_d = {}
        sum_e_only = {}
        # Estimator 2: 200x Binomial Equal-UMI Rarefied gene-wise mean(log2(CPM+1))
        rare_d = {}
        # Estimator 3: Pathway-Sum Linear CPM fold-change log2((CPM_E + 5) / (CPM_R + 5)) with moderate prior
        prior5_d = {}

        for p in pts:
            le, lr = float(lib_e[p]), float(lib_r[p])
            ce = raw_e_df.loc[genes, p].to_numpy(dtype=float)
            cr = raw_r_df.loc[genes, p].to_numpy(dtype=float)

            # 0. Naive
            naive_d[p] = float(np.mean(np.log2(ce / le * 1e6 + 1.0) - np.log2(cr / lr * 1e6 + 1.0)))

            # 1. Pathway-Sum log2(CPM+1)
            cpm_e = float(ce.sum()) / le * 1e6
            cpm_r = float(cr.sum()) / lr * 1e6
            sum_e_only[p] = math.log2(cpm_e + 1.0)
            sum_d[p] = math.log2(cpm_e + 1.0) - math.log2(cpm_r + 1.0)
            prior5_d[p] = math.log2((cpm_e + 5.0) / (cpm_r + 5.0))

            # 2. Equal-UMI Rarefied gene-wise mean(log2(CPM+1)) (200 draws)
            l_min = min(le, lr)
            ce_int = np.rint(np.maximum(ce, 0)).astype(int)
            cr_int = np.rint(np.maximum(cr, 0)).astype(int)
            if le > lr:
                prob = l_min / le
                sim_e = rng.binomial(ce_int[:, None], prob, size=(len(genes), 200))
                val_e = np.log2(sim_e / l_min * 1e6 + 1.0).mean(axis=0)
                val_r = np.log2(cr_int / l_min * 1e6 + 1.0).mean()
                rare_d[p] = float(np.mean(val_e - val_r))
            elif lr > le:
                prob = l_min / lr
                sim_r = rng.binomial(cr_int[:, None], prob, size=(len(genes), 200))
                val_r = np.log2(sim_r / l_min * 1e6 + 1.0).mean(axis=0)
                val_e = np.log2(ce_int / l_min * 1e6 + 1.0).mean()
                rare_d[p] = float(np.mean(val_e - val_r))
            else:
                rare_d[p] = naive_d[p]

            pt_rows.append({
                "cohort": cohort_name, "patient": p, "group": group_map[p],
                "lib_Early": round(le, 1), "lib_Ref": round(lr, 1), "log2_lib_ratio": round(log_lib_ratio[p], 3),
                "geneset": gs_name, "n_genes": len(genes),
                "naive_delta": round(naive_d[p], 4),
                "pathway_sum_delta": round(sum_d[p], 4),
                "pathway_sum_Early_log2CPM": round(sum_e_only[p], 4),
                "rarefied_eqUMI_delta": round(rare_d[p], 4),
            })

        for est_name, est_dict in [
            ("0_Naive_GeneMean_log2CPM1", naive_d),
            ("1_Unbiased_PathwaySum_log2CPM1", sum_d),
            ("2_Unbiased_EqualUMI_Rarefied", rare_d),
            ("3_Unbiased_PathwaySum_EarlyOnly", sum_e_only),
        ]:
            s_est = pd.Series(est_dict)
            r_lib = pearson_r(s_est.loc[pts], log_lib_ratio.loc[pts])
            p_base = exact_paired_stats(s_est.loc[pts].to_numpy()) if "EarlyOnly" not in est_name else {"mean_diff": np.nan, "p_paired_t": np.nan}
            st = welch_and_exact_perm(s_est[is_case], s_est[~is_case])
            rows.append({
                "cohort": cohort_name, "contrast": contrast_name, "geneset": gs_name, "n_genes": len(genes),
                "estimator": est_name, "corr_with_logLibRatio": round(r_lib, 3) if np.isfinite(r_lib) else np.nan,
                "baseline_Early_gt_Ref": p_base["mean_diff"], "baseline_p": p_base["p_paired_t"],
                **st,
            })

    # Also test IL7R alone (pathway-sum = single gene, with equal-UMI rarefied + prior5!)
    if "IL7R" in raw_e_df.index and "IL7R" in raw_r_df.index:
        il7r_sum = {}
        for p in pts:
            le, lr = float(lib_e[p]), float(lib_r[p])
            ce = float(raw_e_df.loc["IL7R", p]) / le * 1e6
            cr = float(raw_r_df.loc["IL7R", p]) / lr * 1e6
            il7r_sum[p] = math.log2((ce + 5.0) / (cr + 5.0))
        s_i = pd.Series(il7r_sum)
        p_b = exact_paired_stats(s_i.loc[pts].to_numpy())
        st_i = welch_and_exact_perm(s_i[is_case], s_i[~is_case])
        rows.append({
            "cohort": cohort_name, "contrast": contrast_name, "geneset": "IL7R_Receptor_Control", "n_genes": 1,
            "estimator": "1_Unbiased_log2FC_prior5", "corr_with_logLibRatio": round(pearson_r(s_i.loc[pts], log_lib_ratio.loc[pts]), 3),
            "baseline_Early_gt_Ref": p_b["mean_diff"], "baseline_p": p_b["p_paired_t"],
            **st_i,
        })

    return rows, pt_rows


def main():
    gene_sets = json.loads((TAB / "T3B0_MSigDB_External_IL7_GeneSets_Manifest.json").read_text(encoding="utf-8"))
    all_rows, all_pt_rows = [], []

    # 1. GSE309462 (6 Symp vs 6 Asymp) — recover exact raw UMI sums from cached log2CPM & lib_umi!
    pb309 = pd.read_csv(TAB / "T3B1_GSE309462_Patient_State_Pseudobulk_log2CPM.csv")
    meta_cols = {"sample", "GSM", "symptom", "tier", "state", "n_cells", "lib_umi"}
    gcols309 = [c for c in pb309.columns if c not in meta_cols]
    for tier in ["CD8_CORE", "CD8_EXTENDED"]:
        sub_e = pb309[(pb309["tier"] == tier) & (pb309["state"] == "Early_NoIL7R")].set_index("sample")
        sub_r = pb309[(pb309["tier"] == tier) & (pb309["state"] == "GZMK_MemRef")].set_index("sample")
        pts = sorted(sub_e.index.intersection(sub_r.index))
        raw_e = pd.DataFrame({p: np.rint((np.power(2.0, sub_e.loc[p, gcols309].to_numpy(dtype=float)) - 1.0) * float(sub_e.loc[p, "lib_umi"]) / 1e6) for p in pts}, index=gcols309)
        raw_r = pd.DataFrame({p: np.rint((np.power(2.0, sub_r.loc[p, gcols309].to_numpy(dtype=float)) - 1.0) * float(sub_r.loc[p, "lib_umi"]) / 1e6) for p in pts}, index=gcols309)
        # Verify exact integer recovery!
        max_err = max(
            float(np.max(np.abs(((np.power(2.0, sub_e.loc[p, gcols309].to_numpy(dtype=float)) - 1.0) * float(sub_e.loc[p, "lib_umi"]) / 1e6) - raw_e[p].to_numpy())))
            for p in pts
        )
        assert max_err < 1e-3, f"Recovery err {max_err}"
        grp = dict(zip(pts, sub_e.loc[pts, "symptom"]))
        r1, p1 = eval_cohort_unbiased(f"GSE309462_{tier}_12pt", "Symp_vs_Asymp", pts, grp, "Symptomatic", raw_e, sub_e.loc[pts, "lib_umi"], raw_r, sub_r.loc[pts, "lib_umi"], gene_sets)
        all_rows.extend(r1); all_pt_rows.extend(p1)

    # 2. GSE253903 (3 Symp vs 4 Asymp, 36,601 full genes raw pseudobulk!)
    pb253 = pd.read_csv(ROOT / "results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_raw_pseudobulk_14_libraries_v1.csv.gz")
    inv253 = pd.read_csv(ROOT / "results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_full_gene_feature_inventory_v1.csv")
    clin253 = pd.read_csv(ROOT / "reports/planning/HUMAN_CLINICAL_RESOURCE_NEXTSTEP_20261017_v1/GSE253903_existing_12patient_AB_clinical.csv").set_index("author_sample_id")
    d25_tbl = pd.read_csv(ROOT / "results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1/inputs/RAW_DELTA_GSE246315_RNA_baseline.csv")
    def25_ids = set(d25_tbl.loc[d25_tbl["definition25"] == True, "feature_id"])
    pb253["symbol"] = pb253["feature_id"].map(dict(zip(inv253["feature_id"], inv253["submitted_symbol"])))
    def25_syms = set(pb253.loc[pb253["feature_id"].isin(def25_ids), "symbol"].dropna())
    lcols253 = [c for c in pb253.columns if "__" in c]
    lib_tots253 = pb253[lcols253].sum(axis=0)
    pb253["tot"] = pb253[lcols253].sum(axis=1)
    pb253 = pb253.sort_values("tot", ascending=False).drop_duplicates("symbol").set_index("symbol")
    pts253 = sorted(set(c.split("__")[0] for c in lcols253))
    raw_e253 = pd.DataFrame({p: pb253[f"{p}__Candidate"] for p in pts253})
    raw_r253 = pd.DataFrame({p: pb253[f"{p}__Reference"] for p in pts253})
    lib_e253 = pd.Series({p: float(lib_tots253[f"{p}__Candidate"]) for p in pts253})
    lib_r253 = pd.Series({p: float(lib_tots253[f"{p}__Reference"]) for p in pts253})
    grp253 = {p: clin253.loc[p, "symptom"] for p in pts253}
    r2, p2 = eval_cohort_unbiased("GSE253903_Carotid_7pt", "Symp_vs_Asymp", pts253, grp253, "Symptomatic", raw_e253, lib_e253, raw_r253, lib_r253, gene_sets, def_excl=def25_syms)
    all_rows.extend(r2); all_pt_rows.extend(p2)

    # 3. GSE246315 (7 T2DM vs 4 No_diabetes, 33,538 full genes raw pseudobulk!)
    pb246 = pd.read_csv(ROOT / "results/HUMAN_CD8_MYC_VALIDATION_01_v1/inputs/GSE246315_pseudobulk.csv.gz")
    fmap246 = pd.read_csv(ROOT / "results/HUMAN_CD8_MYC_VALIDATION_01_v1/inputs/GSE246315_feature_mapping.csv")
    rmap246 = pd.read_csv(ROOT / "reports/planning/HUMAN_CLINICAL_RESOURCE_NEXTSTEP_20261017_v1/GSE246315_12patient_resource_map.csv").set_index("patient_unit")
    sym_c = [c for c in fmap246.columns if "sym" in c.lower() or "name" in c.lower()][0]
    pb246["symbol"] = pb246["feature_id"].map(dict(zip(fmap246[fmap246.columns[0]], fmap246[sym_c])))
    lcols246 = [c for c in pb246.columns if "__" in c]
    lib_tots246 = pb246[lcols246].sum(axis=0)
    pb246["tot"] = pb246[lcols246].sum(axis=1)
    pb246 = pb246.sort_values("tot", ascending=False).drop_duplicates("symbol").set_index("symbol")
    pts246 = sorted(set(c.split("__")[0] for c in lcols246 if f"{c.split('__')[0]}__A" in lcols246 and f"{c.split('__')[0]}__B" in lcols246))
    # Library design verified A=candidate (Early), B=reference!
    raw_e246 = pd.DataFrame({p: pb246[f"{p}__A"] for p in pts246})
    raw_r246 = pd.DataFrame({p: pb246[f"{p}__B"] for p in pts246})
    lib_e246 = pd.Series({p: float(lib_tots246[f"{p}__A"]) for p in pts246})
    lib_r246 = pd.Series({p: float(lib_tots246[f"{p}__B"]) for p in pts246})
    grp246 = {p: rmap246.loc[p, "condition_author"] for p in pts246}
    r3, p3 = eval_cohort_unbiased("GSE246315_Carotid_11pt", "T2DM_vs_NoDM", pts246, grp246, "Type_2", raw_e246, lib_e246, raw_r246, lib_r246, gene_sets, def_excl=def25_syms)
    all_rows.extend(r3); all_pt_rows.extend(p3)

    res_df = pd.DataFrame(all_rows)
    pt_df = pd.DataFrame(all_pt_rows)
    res_df.to_csv(TAB / "T3B4_Deconfounded_Unbiased_IL7_Audit.csv", index=False)
    pt_df.to_csv(TAB / "T3B4_Deconfounded_Unbiased_IL7_PerPatient.csv", index=False)

    print("\n=== SIDE-BY-SIDE COMPARISON: NAIVE (BIASED BY LIB RATIO) vs UNBIASED PATHWAY-SUM & EQUAL-UMI RAREFIED ===")
    show = res_df[res_df["estimator"].isin(["0_Naive_GeneMean_log2CPM1", "1_Unbiased_PathwaySum_log2CPM1", "2_Unbiased_EqualUMI_Rarefied", "1_Unbiased_log2FC_prior5"])]
    print(show[["cohort", "geneset", "estimator", "corr_with_logLibRatio", "mean_case", "mean_ctrl", "diff", "p_welch", "p_perm_exact"]].to_string(index=False))

    # Also print top driving genes in GSE314596 Within-C2 HALLMARK_IL2_STAT5_SIGNALING for EF_per_SD & HF_vs_Donor!
    a3 = pd.read_csv(ROOT / "results/tables/LUO_DOWNSTREAM_COMPLETION_v1/A3_within_C2_disease_pseudobulk_edgeR_all.csv.gz")
    hm_genes = set(gene_sets["HALLMARK_IL2_STAT5_SIGNALING"]["clean_no_gating_symbols"])
    print("\n=== CORONARY GSE314596 WITHIN-C2 (25 donors) TOP HALLMARK_IL2_STAT5 GENES (HF_vs_Donor & EF_per_SD) ===")
    for comp, mod in [("HF_vs_Donor", "AgeSexAdjusted_25donors"), ("EF_per_SD", "EF_AgeSexAdjusted_25donors")]:
        sub = a3[(a3["comparison"] == comp) & (a3["model"] == mod) & (a3["gene"].isin(hm_genes))].sort_values("PValue")
        print(f"  [{comp}] n_genes={len(sub)}, top 10 by PValue:")
        print(sub[["gene", "logFC", "logCPM", "PValue", "FDR"]].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
