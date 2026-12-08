# -*- coding: utf-8 -*-
"""15-second technical closure verification addressing the 3 valid catches from
冠脉CosMx方向一二独立复核_20261202_v1/复核意见.md:
  1. Re-run blind Media fitting + 5-zone segmentation AFTER applying Campos et al. QC
     (nCount_RNA >= 20, FOV mean nCount >= 35, nCount_negprobes <= 2).
  2. Compare executed zoning rule (100 um B>=8, 3,059 cells) vs prose rule (50 um B>=5 or 100 um B>=15, 2,846 cells).
  3. Centered conditional within-FOV permutation (|obs - mu_null|) splitting
     CCL21/CCL19+ stroma vs IL7+ stroma separately (plus B cells), both pre-QC and post-Campos-QC!
"""

import math, sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, r"C:\Users\CYZ20\Documents\单细胞测序\scripts")
from run_cosmx_coronary_spatial_cd8_20261202 import (
    load_cosmx, annotate_t_and_cd8_states, blind_zone_severe_section,
    count_neighbors_grid, nearest_dist_grid, fisher_exact_2x2_2sided,
)

OUT = Path(r"C:\Users\CYZ20\Documents\单细胞测序\results\CORONARY_COSMX_SPATIAL_CD8_20261202_v1\tables")


def centered_fov_perm(df_cd8, val_col, grp_col, n_perm=2000, seed=20261202):
    """Exact two-sided within-FOV conditional permutation centered at null expectation mu_null."""
    sub = df_cd8[df_cd8[grp_col].isin([0, 1]) & df_cd8[val_col].notna()].copy()
    if (sub[grp_col] == 1).sum() < 5 or (sub[grp_col] == 0).sum() < 5:
        return dict(n1=0, n0=0, med1=np.nan, med0=np.nan, obs_diff=np.nan, null_mean=np.nan, p_centered=np.nan)
    vals = sub[val_col].to_numpy(dtype=float)
    grps = sub[grp_col].to_numpy(dtype=int)
    fovs = sub["fov"].to_numpy()
    obs_diff = float(vals[grps == 1].mean() - vals[grps == 0].mean())
    med1 = float(np.median(vals[grps == 1]))
    med0 = float(np.median(vals[grps == 0]))

    fov_blocks = []
    for f in np.unique(fovs):
        idx = np.where(fovs == f)[0]
        n1 = int(np.sum(grps[idx] == 1))
        fov_blocks.append((idx, n1))
    n1_tot = int(np.sum(grps == 1))
    n0_tot = len(grps) - n1_tot
    tot_sum = float(np.sum(vals))

    # Exact analytical null expectation under within-FOV shuffling!
    exp_s1 = sum(n1 * float(vals[idx].mean()) for idx, n1 in fov_blocks if n1 > 0)
    mu_null = exp_s1 / n1_tot - (tot_sum - exp_s1) / n0_tot

    rng = np.random.default_rng(seed)
    perm_diffs = np.empty(n_perm, dtype=float)
    for b in range(n_perm):
        s1 = 0.0
        for idx, n1 in fov_blocks:
            if n1 == 0:
                continue
            if n1 == len(idx):
                s1 += float(np.sum(vals[idx]))
            else:
                s1 += float(np.sum(vals[rng.choice(idx, size=n1, replace=False)]))
        perm_diffs[b] = s1 / n1_tot - (tot_sum - s1) / n0_tot

    obs_dev = abs(obs_diff - mu_null)
    p_cent = float((np.sum(np.abs(perm_diffs - mu_null) >= obs_dev - 1e-12) + 1.0) / (n_perm + 1.0))
    return dict(n1=n1_tot, n0=n0_tot, med1=round(med1, 2), med0=round(med0, 2), obs_diff=round(obs_diff, 2), null_mean=round(mu_null, 2), p_centered=round(p_cent, 4))


def summarize_zoning(sec3_df, tag):
    rows = []
    for pop_lbl, pcol in [("Strict_CD8", "is_Strict_CD8"), ("UltraClean_CD8", "is_UltraClean_CD8"), ("Broad_CD8_Clean", "is_Broad_CD8_Clean")]:
        sp = sec3_df[sec3_df[pcol] == 1]
        g_e = sp[sp["blind_zone"] == "1_Adv_ELS_Aggregate"]
        g_na = sp[sp["blind_zone"] == "3_Adv_NonAggregate"]
        g_pl = sp[sp["blind_zone"] == "5_Plaque_Intima"]
        p_na = fisher_exact_2x2_2sided(int(g_e["is_Early_Any4_NonCyto"].sum()), len(g_e)-int(g_e["is_Early_Any4_NonCyto"].sum()),
                                       int(g_na["is_Early_Any4_NonCyto"].sum()), len(g_na)-int(g_na["is_Early_Any4_NonCyto"].sum()))
        p_pl = fisher_exact_2x2_2sided(int(g_e["is_Early_Any4_NonCyto"].sum()), len(g_e)-int(g_e["is_Early_Any4_NonCyto"].sum()),
                                       int(g_pl["is_Early_Any4_NonCyto"].sum()), len(g_pl)-int(g_pl["is_Early_Any4_NonCyto"].sum()))
        rows.append({
            "pipeline": tag, "pop": pop_lbl,
            "n_ELS_cells_all": int((sec3_df["blind_zone"] == "1_Adv_ELS_Aggregate").sum()),
            "ELS_k_n": f"{int(g_e['is_Early_Any4_NonCyto'].sum())}/{len(g_e)} ({100*g_e['is_Early_Any4_NonCyto'].mean():.1f}%)",
            "NonAggAdv_k_n": f"{int(g_na['is_Early_Any4_NonCyto'].sum())}/{len(g_na)} ({100*g_na['is_Early_Any4_NonCyto'].mean():.1f}%)",
            "Plaque_k_n": f"{int(g_pl['is_Early_Any4_NonCyto'].sum())}/{len(g_pl)} ({100*g_pl['is_Early_Any4_NonCyto'].mean():.1f}%)",
            "P_ELS_vs_NonAggAdv": round(p_na, 5),
            "P_ELS_vs_Plaque": round(p_pl, 5),
        })
    return rows


def main():
    df_sev, _, _ = load_cosmx("Severe_S496626")
    df_sev = annotate_t_and_cd8_states(df_sev)
    sec3_raw = df_sev[df_sev["section_id"] == 3].copy()

    # 1. Original executed pipeline (100 um B>=8)
    s3_orig = blind_zone_severe_section(sec3_raw, 3, (9.45, 14.85), half_media_mm=0.22)

    # 2. Alternative prose rule (50 um B>=5 OR 100 um B>=15) on same geometry
    s3_alt = s3_orig.copy()
    b_pts = s3_alt[s3_alt["is_Bcell_ref"] == 1]
    nb50 = count_neighbors_grid(s3_alt["x_um"].to_numpy(), s3_alt["y_um"].to_numpy(), b_pts["x_um"].to_numpy(), b_pts["y_um"].to_numpy(), 50.0)
    nb100 = s3_alt["n_Bcell_100um"].to_numpy()
    is_adv = s3_alt["radial_offset_mm"].to_numpy() > 0.22
    z_alt = np.array(s3_alt["blind_zone"], dtype=object)
    z_alt[is_adv] = "3_Adv_NonAggregate"
    z_alt[is_adv & ((nb50 >= 1) | (nb100 >= 2))] = "2_Adv_B_Enriched_Mild"
    z_alt[is_adv & ((nb50 >= 5) | (nb100 >= 15))] = "1_Adv_ELS_Aggregate"
    s3_alt["blind_zone"] = z_alt

    # 3. Full Campos-style pre-QC BEFORE fitting Media ring, B-cell neighbors, and zones!
    fov_means = sec3_raw.groupby("fov")["nCount_RNA"].mean()
    keep_fovs = set(fov_means[fov_means >= 35.0].index)
    sec3_qc = sec3_raw[(sec3_raw["nCount_RNA"] >= 20) & (sec3_raw["nCount_negprobes"] <= 2) & (sec3_raw["fov"].isin(keep_fovs))].copy()
    s3_campos = blind_zone_severe_section(sec3_qc, 3, (9.45, 14.85), half_media_mm=0.22)
    print(f"Sec 3 raw cells={len(sec3_raw):,} (FOVs={sec3_raw['fov'].nunique()}) -> post-Campos-QC cells={len(sec3_qc):,} ({100*len(sec3_qc)/len(sec3_raw):.1f}%, FOVs={sec3_qc['fov'].nunique()})")

    z_rows = []
    z_rows.extend(summarize_zoning(s3_orig, "1_Orig_Code(100um_B>=8)"))
    z_rows.extend(summarize_zoning(s3_alt, "2_ProseRule(50um>=5_or_100um>=15)"))
    z_rows.extend(summarize_zoning(s3_campos, "3_PostCamposQC(UMI>=20,FOV>=35,Neg<=2)"))
    zdf = pd.DataFrame(z_rows)
    zdf.to_csv(OUT / "C5_CamposQC_And_RuleSensitivity_Closure.csv", index=False)
    print("\n=== CHECK 1 & 2: ZONING RULE & FULL CAMPOS PRE-QC SENSITIVITY (SEVERE SEC 3) ===")
    print(zdf.to_string(index=False))

    # 4. Centered conditional within-FOV permutation splitting CCL21/CCL19+ vs IL7+ stroma (raw & post-Campos-QC!)
    nb_rows = []
    for tag, s3 in [("Orig_Sec3", s3_orig), ("PostCamposQC_Sec3", s3_campos)]:
        non_t = (s3["CD3D"] == 0) & (s3["CD3E"] == 0) & (s3["CD3G"] == 0) & (s3["CD8A"] == 0) & (s3["CD8B"] == 0) & (s3["CD4"] == 0)
        stroma_base = non_t & ((s3["DCN"] + s3["LUM"] + s3["COL1A1"] + s3["PECAM1"] + s3["ACKR1"]) >= 2)
        partners = {
            "Bcell(MS4A1/CD79A/CD19>=2)": s3[(s3["is_Bcell_ref"] == 1) & non_t],
            "CCL21_CCL19_Chemokine_Stroma": s3[stroma_base & ((s3["CCL21"] + s3["CCL19"]) >= 1)],
            "IL7_Only_Stroma": s3[stroma_base & (s3["IL7"] >= 1)],
            "Combined_CCL21_CCL19_IL7_Stroma": s3[stroma_base & ((s3["CCL21"] + s3["CCL19"] + s3["IL7"]) >= 1)],
        }
        cd8 = s3[(s3["is_Broad_CD8_Clean"] == 1) & (s3["blind_zone"].isin(["1_Adv_ELS_Aggregate", "2_Adv_B_Enriched_Mild", "3_Adv_NonAggregate"]))].copy()
        cd8["e_vs_cy"] = np.where(cd8["is_Early_Any4_NonCyto"] == 1, 1, np.where(cd8["is_Cyto_Eff"] == 1, 0, -1))
        cd8["ti_vs_rest"] = (((cd8["TCF7"] > 0) | (cd8["IL7R"] > 0)) & (cd8["is_Cyto_Eff"] == 0)).astype(int)
        for pname, pdf in partners.items():
            dcol = f"d_{pname}"
            cd8[dcol] = nearest_dist_grid(cd8["x_um"].to_numpy(), cd8["y_um"].to_numpy(), pdf["x_um"].to_numpy(), pdf["y_um"].to_numpy())
            for ccol, clbl in [("e_vs_cy", "Adv_EarlyAny4_vs_CytoEff"), ("ti_vs_rest", "Adv_TCF7IL7R_vs_Rest")]:
                res = centered_fov_perm(cd8, dcol, ccol, n_perm=2000)
                nb_rows.append({"pipeline": tag, "contrast": clbl, "partner": pname, "n_partner": len(pdf), **res})
    ndf = pd.DataFrame(nb_rows)
    ndf.to_csv(OUT / "C5b_Centered_FOVPerm_CCL21_vs_IL7_Split.csv", index=False)
    print("\n=== CHECK 3: CENTERED WITHIN-FOV PERMUTATION (B vs CCL21/CCL19 vs IL7 SEPARATELY) ===")
    print(ndf.to_string(index=False))


if __name__ == "__main__":
    main()
