"""Render Publication-Grade 300-DPI PNG + SVG Master Figures (Fig07, Fig08, Fig09)
for LUO_NICHE_REGULON_CLOSURE_v1/run01:
- Fig07: Whole-Coronary 150,339-Cell Multimodal Ecosystem & CellChat v2 Vascular Stem-like Niche (GSE314596 + GSE131778 Wirka Plaque)
- Fig08: Upstream TF Regulon Network Architecture (DoRothEA + decoupler ULM/AUCell across Coronary, Coronary Plaque, and Carotid Plaque)
- Fig09: Five Reviewer-Defense Statistical Sensitivity, Non-Circularity & Technical Deconfounding Audits (S1-S5)
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans"],
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.labelsize": 9.5,
    "axes.titlesize": 10.5,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})

T = ROOT / "results/tables/LUO_NICHE_REGULON_CLOSURE_v1"
T_PREV = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"
F = ROOT / "results/figures/LUO_NICHE_REGULON_CLOSURE_v1"
F.mkdir(parents=True, exist_ok=True)

def save_pair(fig, stem: str):
    fig.savefig(F / f"{stem}.png", dpi=300, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(F / f"{stem}.svg", bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    print(f"Saved {stem}.png & .svg")

# ==============================================================================
# FIGURE 07: WHOLE-CORONARY 150,339-CELL ECOSYSTEM & CELLCHAT v2 VASCULAR NICHE
# ==============================================================================
print("Rendering Fig07...")
umap_eco = pd.read_csv(T / "N1_whole_coronary_umap_plot_coords.csv.gz")
eco_sum = pd.read_csv(T / "N1_whole_coronary_150339_celltype_summary.csv")
eco26 = pd.read_csv(T / "N1_coronary_26sample_ecosystem_proportions.csv")
cc_cd8 = pd.read_csv(T / "N2_GSE314596_CellChat_CD8_states_focused_LR.csv")
cc_all = pd.read_csv(T / "N2_GSE314596_CellChat_all_significant_LR.csv.gz")
cc_wirka = pd.read_csv(T / "N3_GSE131778_WirkaPlaque_CD8_Stem_focused_LR.csv")
pb_niche = pd.read_csv(T / "N2_GSE314596_donor26_niche_pseudobulk.csv.gz")

fig = plt.figure(figsize=(21.0, 12.0))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.36, wspace=0.58, width_ratios=[1.08, 1.0, 1.02])

# --- Panel A: Whole-Coronary 150,339-cell WNN UMAP highlighting C2b & cDC1 & Stromal Niche ---
axA = fig.add_subplot(gs[0, 0])
broad_map = {
    "CD8_C2b_TrStem": ("CD8 C2b: Tr-Stem (704)", "#DC2626", 14.0, 6),
    "CD8_C2a_Naive": ("CD8 C2a: Naive (1,449)", "#38BDF8", 4.5, 4),
    "CD8_GZMK_Trans": ("CD8 GZMK+ / Cyto (13,820)", "#93C5FD", 1.8, 2),
    "CD8_PRF1_GZMB_Cyto": ("CD8 GZMK+ / Cyto (13,820)", "#93C5FD", 1.8, 2),
    "CD8_Prolif": ("CD8 GZMK+ / Cyto (13,820)", "#93C5FD", 1.8, 2),
    "CD4_Tconv": ("CD4+ T / Treg / NK (30,048)", "#CBD5E1", 1.2, 1),
    "CD4_Treg": ("CD4+ T / Treg / NK (30,048)", "#CBD5E1", 1.2, 1),
    "NK_Innate": ("CD4+ T / Treg / NK (30,048)", "#CBD5E1", 1.2, 1),
    "T_Other_Unassigned": ("CD4+ T / Treg / NK (30,048)", "#CBD5E1", 1.2, 1),
    "cDC1_XCR1_CLEC9A": ("cDC1: XCR1+CLEC9A+ (258)", "#7C3AED", 14.0, 5),
    "cDC2_CD1C": ("cDC2 / pDC (2,600)", "#C084FC", 3.0, 3),
    "pDC": ("cDC2 / pDC (2,600)", "#C084FC", 3.0, 3),
    "Macro_Foamy_TREM2": ("Foamy/Inflam/Res Macro (21,196)", "#F59E0B", 1.8, 2),
    "Macro_Inflam_IL1B": ("Foamy/Inflam/Res Macro (21,196)", "#F59E0B", 1.8, 2),
    "Macro_Resident_LYVE1": ("Foamy/Inflam/Res Macro (21,196)", "#F59E0B", 1.8, 2),
    "Mono_CD14_CD16": ("Foamy/Inflam/Res Macro (21,196)", "#F59E0B", 1.8, 2),
    "Endothelium": ("Vascular Endothelium (19,241)", "#10B981", 1.6, 2),
    "Lymphatic": ("Lymphatic IL7+CCL21+ (780)", "#059669", 9.0, 4),
    "SMCPericyte": ("SMC / Pericyte (20,302)", "#94A3B8", 1.4, 1),
    "ModSMC": ("FAP+ Modulated SMC (6,199)", "#EC4899", 2.5, 3),
    "Fibroblast1": ("Fibroblast 1/2 (21,162)", "#FDBA74", 1.5, 1),
    "Fibroblast2": ("Fibroblast 1/2 (21,162)", "#FDBA74", 1.5, 1),
    "BCells": ("B / Plasma / Mast / Glia (12,580)", "#E2E8F0", 1.2, 1),
    "PlasmaCells": ("B / Plasma / Mast / Glia (12,580)", "#E2E8F0", 1.2, 1),
    "Mast": ("B / Plasma / Mast / Glia (12,580)", "#E2E8F0", 1.2, 1),
    "Glia": ("B / Plasma / Mast / Glia (12,580)", "#E2E8F0", 1.2, 1),
    "Proliferating": ("B / Plasma / Mast / Glia (12,580)", "#E2E8F0", 1.2, 1),
}

umap_eco["plot_label"] = umap_eco["fine_compartment"].map(lambda k: broad_map.get(k, ("Other", "#E2E8F0", 1.0, 1))[0])
umap_eco["plot_z"] = umap_eco["fine_compartment"].map(lambda k: broad_map.get(k, ("Other", "#E2E8F0", 1.0, 1))[3])
seen_leg = {}
for fc, (_, col, sz, z) in sorted(broad_map.items(), key=lambda x: x[1][3]):
    lbl = broad_map[fc][0]
    if lbl in seen_leg:
        continue
    seen_leg[lbl] = (col, sz, z)

for lbl, (col, sz, z) in sorted(seen_leg.items(), key=lambda x: x[1][2]):
    sub = umap_eco[umap_eco["plot_label"] == lbl]
    if len(sub) == 0:
        continue
    axA.scatter(
        sub["wnnUMAP_1"], sub["wnnUMAP_2"],
        s=sz, c=col, alpha=0.88 if z >= 4 else 0.45,
        edgecolors="black" if z >= 5 else "none", linewidths=0.25 if z >= 5 else 0.0,
        label=lbl, zorder=z, rasterized=True
    )
axA.set_title("A  Whole Human Coronary Artery Multimodal Atlas\n(GSE314596: 150,339 Cells, 26 Coronary Arteries, WNN UMAP)", fontweight="bold", loc="left")
axA.set_xlabel("WNN UMAP 1 (RNA + 279 CITE-seq ADTs)")
axA.set_ylabel("WNN UMAP 2")
axA.legend(loc="lower left", fontsize=6.8, frameon=True, facecolor="white", framealpha=0.92, markerscale=1.4, ncol=1)

# --- Panel B: 26-Artery Whole-Coronary Cellular Ecosystem by HF Etiology (Donor / NICM / ICM) ---
axB = fig.add_subplot(gs[0, 1])
comp_groups = [
    ("Endothelium", ["pct_Endothelium", "pct_Lymphatic"], "#10B981"),
    ("SMC/Pericyte", ["pct_SMCPericyte"], "#64748B"),
    ("FAP+ ModSMC", ["pct_ModSMC"], "#EC4899"),
    ("Fibroblasts", ["pct_Fibroblast1", "pct_Fibroblast2"], "#F97316"),
    ("Macrophages/Mono", ["pct_Macro_Foamy_TREM2", "pct_Macro_Inflam_IL1B", "pct_Macro_Resident_LYVE1", "pct_Mono_CD14_CD16"], "#F59E0B"),
    ("cDC1/cDC2/pDC", ["pct_cDC1_XCR1_CLEC9A", "pct_cDC2_CD1C", "pct_pDC"], "#8B5CF6"),
    ("CD4+ T / NK / B", ["pct_CD4_Tconv", "pct_CD4_Treg", "pct_NK_Innate", "pct_BCells", "pct_PlasmaCells"], "#94A3B8"),
    ("CD8 Effector/Naive", ["pct_CD8_GZMK_Trans", "pct_CD8_PRF1_GZMB_Cyto", "pct_CD8_C2a_Naive", "pct_CD8_Prolif"], "#3B82F6"),
    ("CD8 C2b (Tr-Stem)", ["pct_CD8_C2b_TrStem"], "#DC2626"),
]
hf_order = ["Donor", "NICM", "ICM"]
x_pos = np.arange(len(hf_order))
bottoms = np.zeros(len(hf_order))
for lbl_c, cols_c, col_hex in comp_groups:
    present_cols = [c for c in cols_c if c in eco26.columns]
    vals = []
    for hfg in hf_order:
        sub_h = eco26[eco26["HF_group"] == hfg]
        vals.append(float(sub_h[present_cols].sum(axis=1).mean()))
    vals = np.array(vals)
    axB.bar(x_pos, vals, bottom=bottoms, width=0.56, color=col_hex, edgecolor="white", linewidth=0.6, label=lbl_c)
    bottoms += vals

axB.set_xticks(x_pos)
axB.set_xticklabels(["Non-Failing\nDonor (n=5)", "NICM Coronary\n(n=9)", "ICM Coronary\n(n=12, 100% Stent/CABG)"])
axB.set_ylabel("Mean % of Total Coronary Artery Cells (150,339)")
axB.set_ylim(0, 115)
axB.set_title("B  Whole-Coronary Lineage Architecture Across Disease\n(ModSMC Expands in ICM; C2b Resides in All 26 Arteries)", fontweight="bold", loc="left")
axB.legend(loc="upper center", bbox_to_anchor=(0.5, 0.995), fontsize=6.7, frameon=True, ncol=3)

# --- Panel C: Incoming Stromal Survival & Basement-Membrane Niche Signals INTO CD8 Substates ---
axC = fig.add_subplot(gs[0, 2])
in_cd8 = cc_cd8[cc_cd8["target"].isin(["CD8_C2a_Naive", "CD8_C2b_TrStem", "CD8_GZMK_Trans", "CD8_PRF1_GZMB_Cyto"])].copy()
in_cd8["pair_lbl"] = in_cd8["source"].str.replace("_XCR1_CLEC9A", "") + ": " + in_cd8["interaction_name_2"].fillna(in_cd8["interaction_name"])
curated_in_pairs = [
    "Lymphatic: IL7 - (IL7R+IL2RG)",
    "Lymphatic: CCL21 - CCR7",
    "Fibroblast1: CXCL12 - CXCR4",
    "ModSMC: CXCL12 - CXCR4",
    "Endothelium: CXCL12 - CXCR4",
    "Fibroblast1: LAMA2 - (ITGA6+ITGB1)",
    "Lymphatic: LAMA4 - (ITGA6+ITGB1)",
    "Fibroblast1: LAMC1 - (ITGA6+ITGB1)",
    "Endothelium: LAMB2 - (ITGA6+ITGB1)",
    "ModSMC: FN1 - CD44",
]
top_in_pairs = [p for p in curated_in_pairs if p in set(in_cd8["pair_lbl"])]

cd8_cols = ["CD8_C2a_Naive", "CD8_C2b_TrStem", "CD8_GZMK_Trans", "CD8_PRF1_GZMB_Cyto"]
cd8_short = ["C2a\nNaive", "C2b\nTr-Stem", "GZMK+\nTrans", "PRF1+\nCyto"]
mat_in = np.zeros((len(top_in_pairs), len(cd8_cols)))
for i, pl in enumerate(top_in_pairs):
    for j, ct in enumerate(cd8_cols):
        m = in_cd8[(in_cd8["pair_lbl"] == pl) & (in_cd8["target"] == ct)]
        if len(m) > 0:
            mat_in[i, j] = float(m["prob"].max())
# Row-normalize by max so both abundant ECM (CXCL12/FN1) and potent cytokine/integrin (IL7/LAMA4) display clearly
mat_in_rel = mat_in / np.maximum(mat_in.max(axis=1, keepdims=True), 1e-9)

short_in_map = {
    "Lymphatic: IL7 - (IL7R+IL2RG)": "Lymph: IL7 -> IL7R+IL2RG",
    "Lymphatic: CCL21 - CCR7": "Lymph: CCL21 -> CCR7",
    "Fibroblast1: CXCL12 - CXCR4": "Fibro1: CXCL12 -> CXCR4",
    "ModSMC: CXCL12 - CXCR4": "ModSMC: CXCL12 -> CXCR4",
    "Endothelium: CXCL12 - CXCR4": "Endo: CXCL12 -> CXCR4",
    "Fibroblast1: LAMA2 - (ITGA6+ITGB1)": "Fibro1: LAMA2 -> CD49f/B1",
    "Lymphatic: LAMA4 - (ITGA6+ITGB1)": "Lymph: LAMA4 -> CD49f/B1",
    "Fibroblast1: LAMC1 - (ITGA6+ITGB1)": "Fibro1: LAMC1 -> CD49f/B1",
    "Endothelium: LAMB2 - (ITGA6+ITGB1)": "Endo: LAMB2 -> CD49f/B1",
    "ModSMC: FN1 - CD44": "ModSMC: FN1 -> CD44",
}
imC = axC.imshow(mat_in_rel, aspect="auto", cmap="YlOrRd", vmin=0, vmax=1.0)
axC.set_xticks(range(len(cd8_short)))
axC.set_xticklabels(cd8_short, fontweight="bold")
axC.set_yticks(range(len(top_in_pairs)))
axC.set_yticklabels([short_in_map.get(p, p) for p in top_in_pairs], fontsize=7.8)
axC.set_title("C  Stromal Survival & Basement-Membrane Niche -> CD8\n(CellChat v2 p<0.001: IL7-CD127, CXCL12, Laminin-CD49f)", fontweight="bold", loc="left")
cbC = plt.colorbar(imC, ax=axC, fraction=0.045, pad=0.03)
cbC.set_label("Rel. CellChat Strength", fontsize=8)

# --- Panel D: Outgoing Immunoregulatory Divergence FROM CD8 Substates INTO Myeloid/Stromal ---
axD = fig.add_subplot(gs[1, 0])
out_cd8 = cc_cd8[cc_cd8["source"].isin(cd8_cols)].copy()
out_cd8["out_lbl"] = out_cd8["interaction_name_2"].fillna(out_cd8["interaction_name"]) + " -> " + out_cd8["target"].str.replace("_XCR1_CLEC9A", " (cDC1)").str.replace("Macro_", "Mac_")
curated_out_pairs = [
    "FLT3L - FLT3 -> cDC1 (cDC1)",
    "CD40LG - CD40 -> cDC1 (cDC1)",
    "LTA - (LTB+LTBR) -> cDC1 (cDC1)",
    "XCL1 - XCR1 -> cDC1 (cDC1)",
    "XCL2 - XCR1 -> cDC1 (cDC1)",
    "IFNG - (IFNGR1+IFNGR2) -> cDC1 (cDC1)",
    "IFNG - (IFNGR1+IFNGR2) -> Mac_Foamy_TREM2",
    "IFNG - (IFNGR1+IFNGR2) -> Mac_Inflam_IL1B",
    "IFNG - (IFNGR1+IFNGR2) -> ModSMC",
    "CCL5 - CCR1 -> Mac_Foamy_TREM2",
    "CCL5 - CCR5 -> Mac_Inflam_IL1B",
]
sel_out = [p for p in curated_out_pairs if p in set(out_cd8["out_lbl"])]

mat_out = np.zeros((len(sel_out), len(cd8_cols)))
for i, ol in enumerate(sel_out):
    for j, cs in enumerate(cd8_cols):
        m = out_cd8[(out_cd8["out_lbl"] == ol) & (out_cd8["source"] == cs)]
        if len(m) > 0:
            mat_out[i, j] = float(m["prob"].max())
mat_out_rel = mat_out / np.maximum(mat_out.max(axis=1, keepdims=True), 1e-9)

imD = axD.imshow(mat_out_rel, aspect="auto", cmap="PuBuGn", vmin=0, vmax=1.0)
axD.set_xticks(range(len(cd8_short)))
axD.set_xticklabels(cd8_short, fontweight="bold")
axD.set_yticks(range(len(sel_out)))
axD.set_yticklabels([s.replace("cDC1 (cDC1)", "cDC1") for s in sel_out], fontsize=7.6)
axD.set_title("D  Outgoing Switch: C2b Licenses cDC1 (FLT3L/CD40LG/\nLT/XCL1) vs Effector IFNG/CCL5 Plaque Storm", fontweight="bold", loc="left")
cbD = plt.colorbar(imD, ax=axD, fraction=0.045, pad=0.03)
cbD.set_label("Rel. CellChat Strength", fontsize=8)

# --- Panel E: Independent Cross-Plaque Niche Replication in Wirka Coronary Plaque (GSE131778) ---
axE = fig.add_subplot(gs[1, 1])
w_sub = cc_wirka[
    (~cc_wirka["pathway_name"].isin(["MHC-I", "CD99"])) &
    ((cc_wirka["target"] == "Plaque_CD8_RPCA_C6_Stem") | (cc_wirka["source"] == "Plaque_CD8_RPCA_C6_Stem"))
].copy()
w_sub["dir_lbl"] = np.where(
    w_sub["target"] == "Plaque_CD8_RPCA_C6_Stem",
    "[In] " + w_sub["source"].str.replace("_Fibromyocyte", "").str.replace("SMC_Contractile", "SMC") + ": " + w_sub["interaction_name_2"].fillna(w_sub["interaction_name"]),
    "[Out] " + w_sub["interaction_name_2"].fillna(w_sub["interaction_name"]).str.replace(" - ", "->") + " (" + w_sub["target"].str.replace("_XCR1_CLEC9A", "").str.replace("Macro_Foamy_TREM2", "FoamyMac").str.replace("BCells_Plasma", "BCell") + ")"
)
w_top = w_sub.sort_values("prob", ascending=False).drop_duplicates("dir_lbl").head(11).iloc[::-1]
bars_w = axE.barh(
    range(len(w_top)), w_top["prob"],
    color=["#DC2626" if s.startswith("[Out]") else "#2563EB" for s in w_top["dir_lbl"]],
     alpha=0.86, edgecolor="#1E293B", linewidth=0.6
)
axE.set_yticks(range(len(w_top)))
axE.set_yticklabels([s[:30] for s in w_top["dir_lbl"]], fontsize=7.6)
axE.set_xlabel("CellChat v2 Communication Probability (p <= 0.05)")
axE.set_title("E  Cross-Plaque Niche Replication in Wirka RCA Plaque\n(GSE131778 Whole Plaque -> RPCA_C6 Stem CD8)", fontweight="bold", loc="left")
axE.set_xlim(0, max(float(w_top["prob"].max()) * 1.22, 0.05) if len(w_top) else 0.1)

# --- Panel F: 26-Artery Stromal/DC Niche Expression Profile Across Coronary Compartments ---
axF = fig.add_subplot(gs[1, 2])
niche_order = ["Lymphatic", "Endothelium", "Fibroblast1", "ModSMC", "cDC1_XCR1_CLEC9A", "Macro_Foamy_TREM2", "CD8_C2b_TrStem", "CD8_PRF1_GZMB_Cyto"]
niche_genes_f = ["IL7", "CCL21", "CXCL12", "LAMA4", "XCR1", "CLEC9A", "XCL1", "IFNG"]
niche_genes_f = [g for g in niche_genes_f if g in pb_niche.columns]
mat_f = np.zeros((len(niche_order), len(niche_genes_f)))
for i, nc in enumerate(niche_order):
    sub_n = pb_niche[pb_niche["compartment"] == nc]
    if len(sub_n) > 0:
        mat_f[i, :] = [float(sub_n[g].mean()) for g in niche_genes_f]
# Column-wise z-score for clear cross-compartment localization display
mat_fz = (mat_f - mat_f.mean(axis=0, keepdims=True)) / np.maximum(mat_f.std(axis=0, keepdims=True), 1e-6)
imF = axF.imshow(mat_fz, aspect="auto", cmap="RdBu_r", vmin=-2.0, vmax=2.0)
axF.set_xticks(range(len(niche_genes_f)))
axF.set_xticklabels(niche_genes_f, rotation=35, ha="right", fontweight="bold")
axF.set_yticks(range(len(niche_order)))
axF.set_yticklabels([n.replace("_XCR1_CLEC9A", " (cDC1)").replace("Macro_Foamy_TREM2", "Foamy Mac").replace("CD8_", "") for n in niche_order], fontsize=8.0)
axF.set_title("F  26-Artery Donor Pseudobulk Niche Specialization\n(Lymphatic IL7/CCL21, Endo LAMA4, C2b XCL1->cDC1 XCR1)", fontweight="bold", loc="left")
cbF = plt.colorbar(imF, ax=axF, fraction=0.045, pad=0.03)
cbF.set_label("Z-score (26 Arteries)", fontsize=8)

fig.suptitle("Figure 7 | Whole-Human Coronary Artery 150,339-Cell Ecosystem & Vascular Stem-Like CD8+ T-Cell Niche Architecture",
             fontsize=13.2, fontweight="bold", y=0.995)
save_pair(fig, "Fig07_WholeCoronary_150k_Ecosystem_and_CellChat_StemNiche")

# ==============================================================================
# FIGURE 08: UPSTREAM TF REGULON NETWORK ARCHITECTURE ACROSS 3 VASCULAR ATLASES
# ==============================================================================
print("Rendering Fig08...")
r1_sum = pd.read_csv(T / "R1_GSE314596_TF_regulon_6state_summary.csv")
r1_pair = pd.read_csv(T / "R1_GSE314596_TF_regulon_paired_comparisons.csv")
r1_bins = pd.read_csv(T / "R1_GSE314596_TF_regulon_DPT30bins.csv")
r1_surf = pd.read_csv(T / "R1_GSE314596_Core6_predicts_TF_regulons.csv")
r2_cor4 = pd.read_csv(T / "R2_Coronary4_3029_TF_regulon_summary.csv")
r3_car = pd.read_csv(T / "R3_GSE253902_Carotid_TF_regulon_paired_patients.csv")

fig = plt.figure(figsize=(18.5, 11.6))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.36, wspace=0.33)

# --- Panel A: 6-State Coronary CD8 TF Regulon Activity Heatmap (GSE314596, n=15,973) ---
axA = fig.add_subplot(gs[0, 0])
panel_tfs = [t for t in [
    "FOXO1", "LEF1", "TCF7", "MYB", "ETS1", "STAT5A", "NR3C1",
    "JUN", "FOS", "NFKB1", "MYC", "TBX21", "EOMES", "PRDM1", "RUNX3", "STAT1"
] if t in set(r1_sum["TF"])]
st_cols = ["ULM_mean_C2a_Naive", "ULM_mean_C2b_TrStem", "ULM_mean_GZMK_Trans", "ULM_mean_PRF1_GZMB_Cyto", "ULM_mean_Prolif"]
st_lbls = ["C2a\nNaive", "C2b\nTr-Stem", "GZMK+\nTrans", "PRF1+\nCyto", "Prolif\nCD8"]
sub_r1 = r1_sum.set_index("TF").loc[panel_tfs, st_cols].to_numpy(dtype=float)
sub_r1z = (sub_r1 - np.nanmean(sub_r1, axis=1, keepdims=True)) / np.maximum(np.nanstd(sub_r1, axis=1, keepdims=True), 1e-6)

im8A = axA.imshow(sub_r1z, aspect="auto", cmap="RdBu_r", vmin=-1.8, vmax=1.8)
axA.set_xticks(range(len(st_lbls)))
axA.set_xticklabels(st_lbls, fontweight="bold")
axA.set_yticks(range(len(panel_tfs)))
axA.set_yticklabels(panel_tfs, fontsize=8.3, fontweight="bold")
axA.set_title("A  DoRothEA A-C Regulon Activity (decoupler ULM)\nAcross Purified Coronary CD8+ Substates (n=15,973)", fontweight="bold", loc="left")
cb8A = plt.colorbar(im8A, ax=axA, fraction=0.045, pad=0.03)
cb8A.set_label("Row Z-score (ULM t)", fontsize=8)

# --- Panel B: 23-Donor Paired C2b (Tr-Stem) vs Effector & C2b vs C2a Regulon Shifts ---
axB = fig.add_subplot(gs[0, 1])
p_c2b_eff = r1_pair[r1_pair["contrast"] == "C2b_TrStem_vs_Effector"].copy()
p_c2b_eff["neglog10_FDR"] = -np.log10(np.maximum(p_c2b_eff["paired_ttest_FDR"].to_numpy(), 1e-16))
axB.scatter(p_c2b_eff["mean_paired_diff_ULM"], p_c2b_eff["neglog10_FDR"],
            c=np.where((p_c2b_eff["paired_ttest_FDR"] < 0.05) & (p_c2b_eff["mean_paired_diff_ULM"] > 0), "#DC2626",
                       np.where((p_c2b_eff["paired_ttest_FDR"] < 0.05) & (p_c2b_eff["mean_paired_diff_ULM"] < 0), "#2563EB", "#94A3B8")),
            s=32, alpha=0.85, edgecolors="white", linewidths=0.4)
axB.axhline(-np.log10(0.05), ls="--", color="#64748B", lw=0.9)
axB.axvline(0, ls=":", color="#64748B", lw=0.9)

# Annotate 10 key biological TFs with explicit clean offsets so zero labels overlap
vol_offsets = {
    "MYC": (0.05, 0.35),
    "STAT3": (0.06, 0.25),
    "ZEB2": (0.06, 0.15),
    "E2F4": (0.08, -0.10),
    "FOXO1": (0.08, -0.45),
    "JUN": (0.06, 0.10),
    "RFX5": (0.06, 0.30),
    "IRF3": (-0.06, 0.35),
    "IRF1": (-0.08, -0.15),
    "RELA": (-0.08, -0.48),
}
p_indexed = p_c2b_eff.set_index("TF")
for tf_nm, (dx, dy) in vol_offsets.items():
    if tf_nm in p_indexed.index:
        xv = float(p_indexed.loc[tf_nm, "mean_paired_diff_ULM"])
        yv = float(p_indexed.loc[tf_nm, "neglog10_FDR"])
        axB.annotate(
            tf_nm, xy=(xv, yv), xytext=(xv + dx, yv + dy),
            fontsize=7.8, fontweight="bold",
            ha="left" if dx > 0 else "right", va="center", color="#0F172A",
            arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.6)
        )
axB.set_xlim(-1.85, 1.58)
axB.set_ylim(-0.4, 11.6)

axB.set_xlabel("Paired Donor Mean ULM Regulon Difference (C2b Tr-Stem - Effector)")
axB.set_ylabel("-log10(Paired Donor BH-FDR, n=23 Arteries)")
axB.set_title("B  23-Donor Paired Regulon Volcano: C2b Tr-Stem\nActivates Stem/Survival & Represses Effector Regulons", fontweight="bold", loc="left")

# --- Panel C: Continuous 30-Bin DPT Pseudotime Regulon Switch ---
axC = fig.add_subplot(gs[0, 2])
x_bins = r1_bins["bin"].to_numpy()
traj_curves = [
    ("FOXO1", "#DC2626", "FOXO1 (Stem/Longevity, Lvl A)"),
    ("LEF1", "#F97316", "LEF1 (Wnt/Stem, Lvl A)"),
    ("TCF7", "#EAB308", "TCF7 (Stemness)"),
    ("NR3C1", "#8B5CF6", "NR3C1 (Memory Residency, Lvl A)"),
    ("TBX21", "#2563EB", "TBX21 / T-bet (Cytotoxic)"),
    ("PRDM1", "#0F766E", "PRDM1 / Blimp-1 (Terminal)"),
]
for tf_k, col_k, lbl_k in traj_curves:
    c_nm = f"ULM_{tf_k}"
    if c_nm in r1_bins.columns:
        v = r1_bins[c_nm].to_numpy(dtype=float)
        vz = (v - v.mean()) / max(v.std(), 1e-6)
        # 3-point rolling smooth for clean visual trend while plotting exact points
        vs = pd.Series(vz).rolling(3, center=True, min_periods=1).mean().to_numpy()
        axC.plot(x_bins, vs, lw=2.1, color=col_k, label=lbl_k)
axC.axhline(0, ls=":", color="#94A3B8", lw=0.8)
axC.set_xlabel("Pseudotime Continuum (30 Equal-Size DPT Bins: C2a -> C2b -> GZMK+ -> PRF1+GZMB+)")
axC.set_ylabel("Standardized Regulon Activity (Z-ULM)")
axC.set_title("C  4-Stage Pseudotime Master Transcriptional Switch\n(Stem/Memory Regulon Decay -> Blimp-1/T-bet Rise)", fontweight="bold", loc="left")
axC.legend(loc="best", fontsize=7.2, frameon=True)

# --- Panel D: Non-Circular Validation: Live-Cell Core6 Surface Score vs TF Regulons ---
axD = fig.add_subplot(gs[1, 0])
s_core6 = r1_surf[r1_surf["surface_predictor"] == "LODO_prob_Y1_Core6"].copy()
s_core6 = s_core6.sort_values("pooled_Spearman_rho", ascending=True)
y_d = np.arange(len(s_core6))
cols_d = ["#DC2626" if r > 0 else "#2563EB" for r in s_core6["pooled_Spearman_rho"]]
axD.barh(y_d, s_core6["pooled_Spearman_rho"], color=cols_d, alpha=0.86, edgecolor="#1E293B", height=0.62)
axD.axvline(0, color="#334155", lw=0.9)
for i, (_, rw) in enumerate(s_core6.iterrows()):
    rv = float(rw["pooled_Spearman_rho"])
    off = 0.012 if rv >= 0 else -0.012
    axD.text(rv + off, i, f"r={rv:+.2f} (AUC={rw['pooled_AUC_predicting_active_regulon']:.2f})",
             va="center", ha="left" if rv >= 0 else "right", fontsize=7.6, fontweight="bold")
axD.set_yticks(y_d)
axD.set_yticklabels(s_core6["target_TF_regulon"], fontweight="bold")
r_min, r_max = float(s_core6["pooled_Spearman_rho"].min()), float(s_core6["pooled_Spearman_rho"].max())
axD.set_xlim(min(r_min - 0.25, -0.35), max(r_max + 0.28, 0.45))
axD.set_xlabel("Out-of-Fold LODO Core6 Surface Score Spearman r with TF Regulon")
axD.set_title("D  Zero-Overlap Surface-to-Regulon Validation\n(6 Surface ADTs Predict Level-A FOXO1/LEF1 Regulons)", fontweight="bold", loc="left")

# --- Panel E: Cross-Cohort Replication in 4-Dataset Pure Coronary Plaque Atlas (3,029 Cells) ---
axE = fig.add_subplot(gs[1, 1])
c4_sel = [t for t in ["LEF1", "FOXO1", "TCF7", "MYB", "ETS1", "NR3C1", "JUN", "NFKB1", "STAT1", "EOMES", "PRDM1", "TBX21"] if t in set(r2_cor4["TF"])]
c4_sub = r2_cor4.set_index("TF").loc[c4_sel].sort_values("diff_ULM_C6_vs_Effector", ascending=True)
y_e = np.arange(len(c4_sub))
axE.barh(y_e, c4_sub["diff_ULM_C6_vs_Effector"],
         color=["#DC2626" if v > 0 else "#2563EB" for v in c4_sub["diff_ULM_C6_vs_Effector"]],
         alpha=0.86, edgecolor="#1E293B", height=0.64)
axE.axvline(0, color="#334155", lw=0.9)
axE.set_yticks(y_e)
axE.set_yticklabels(c4_sub.index, fontweight="bold")
axE.set_xlabel("Mean ULM Difference: RPCA_C6 Pure Stem vs Plaque Effector (n=3,029)")
axE.set_title("E  Pure Coronary Wall/Plaque 4-Cohort Replication\n(CORONARY4 RPCA_C6 Stem Cluster Regulon Signature)", fontweight="bold", loc="left")

# --- Panel F: Cross-Vascular Carotid Plaque 6-Patient Paired Regulon Shift (GSE253902) ---
axF = fig.add_subplot(gs[1, 2])
car_sig = pd.concat([
    r3_car[r3_car["mean_paired_diff_ULM"] > 0].sort_values("paired_ttest_p").head(6),
    r3_car[r3_car["mean_paired_diff_ULM"] < 0].sort_values("paired_ttest_p").head(6),
]).sort_values("mean_paired_diff_ULM", ascending=True)
y_f = np.arange(len(car_sig))
axF.barh(y_f, car_sig["mean_paired_diff_ULM"],
         color=["#DC2626" if v > 0 else "#2563EB" for v in car_sig["mean_paired_diff_ULM"]],
         alpha=0.86, edgecolor="#1E293B", height=0.64)
axF.axvline(0, color="#334155", lw=0.9)
for i, (_, rw) in enumerate(car_sig.iterrows()):
    v = float(rw["mean_paired_diff_ULM"])
    conc = int(rw["concordant_pos_patients_of_6"] if v > 0 else rw["concordant_neg_patients_of_6"])
    axF.text(v + (0.04 if v >= 0 else -0.04), i, f"{conc}/6 pts (p={rw['paired_ttest_p']:.3g})",
             va="center", ha="left" if v >= 0 else "right", fontsize=7.3)
axF.set_yticks(y_f)
axF.set_yticklabels(car_sig["TF"], fontweight="bold")
axF.set_xlim(float(car_sig["mean_paired_diff_ULM"].min()) - 0.98, float(car_sig["mean_paired_diff_ULM"].max()) + 0.98)
axF.set_xlabel("6-Patient Paired Mean ULM Diff (Carotid Stem RNA+ vs Plaque Effector)")
axF.set_title("F  Human Carotid Plaque Replication (GSE253902, n=6)\n(FOXO1/TCF7L2/RUNX3 Up 6/6; IRF1/NFKB1/JUN Down 6/6)", fontweight="bold", loc="left")

fig.suptitle("Figure 8 | Conserved Upstream Transcription Factor Regulon Network Governing Pan-Vascular Stem-Like CD8+ T Cells",
             fontsize=13.2, fontweight="bold", y=0.995)
save_pair(fig, "Fig08_MultiCohort_DoRothEA_Decoupler_TF_Regulon_Network")

# ==============================================================================
# FIGURE 09: FIVE REVIEWER-DEFENSE STATISTICAL SENSITIVITY & DECONFOUNDING AUDITS
# ==============================================================================
print("Rendering Fig09...")
s1 = pd.read_csv(T / "S1_Coronary_GSE184073_ACS_vs_SAP_Sensitivity_Audit.csv")
s2 = pd.read_csv(T / "S2_Surface_Surrogate_NonCircular_vs_SequentialGating_Audit.csv")
s3 = pd.read_csv(T / "S3_CD127_and_OXPHOS_Subgroup_Deconfounding_Audit.csv")
s4 = pd.read_csv(T / "S4_GSE314596_26Sample_Governance_and_Niche_Master_Ledger.csv")
s5 = pd.read_csv(T / "S5_GSE222318_TCR_SingleLesion_Dropout_and_NullModel_Audit.csv")

fig = plt.figure(figsize=(18.5, 11.4))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.34)

# --- Panel A: Fix S3 & S4 — OXPHOS Collapse Deconfounding Across 6 Stringent Models ---
axA = fig.add_subplot(gs[0, 0])
r_c2 = s3[s3["endpoint"].str.startswith("C2 (Purified")].iloc[0]
r_c2b = s3[s3["endpoint"].str.startswith("C2b (Resident")].iloc[0]
strata_names = [
    "3-Group KW\n(All n=25/23)",
    "3-Group KW\n(Unique-22)",
    "Prior MI\n(Within-HF Only)",
    "Prior MI\n(Within-ICM 8v4)",
    "Prior MI OLS Adj\n(Age+Sex+UMI+MT%)",
    "Within-HF ICMvNICM\n(Mann-Whitney)",
]
p_c2 = [
    r_c2["KW_3group_All_p"], r_c2["KW_3group_Unique22_p"],
    r_c2["MW_PriorMI_WithinHF_SameProcurement_p"], r_c2["MW_PriorMI_WithinICM_Only_p"],
    r_c2["OLS_PriorMI_Adj_AgeSexUMI_PctMT_p"], r_c2["MW_WithinHF_ICM_vs_NICM_p"]
]
p_c2b = [
    r_c2b["KW_3group_All_p"], r_c2b["KW_3group_Unique22_p"],
    r_c2b["MW_PriorMI_WithinHF_SameProcurement_p"], r_c2b["MW_PriorMI_WithinICM_Only_p"],
    r_c2b["OLS_PriorMI_Adj_AgeSexUMI_PctMT_p"], r_c2b["MW_WithinHF_ICM_vs_NICM_p"]
]
y_a = np.arange(len(strata_names))
axA.barh(y_a + 0.17, -np.log10(np.maximum(p_c2, 1e-6)), height=0.33, color="#2563EB", label="Purified C2 (TCF7hi)")
axA.barh(y_a - 0.17, -np.log10(np.maximum(p_c2b, 1e-6)), height=0.33, color="#DC2626", label="Pure C2b (Tr-Stem)")
axA.axvline(-np.log10(0.05), ls="--", color="#0F172A", lw=1.1, label="p = 0.05 threshold")
axA.set_yticks(y_a)
axA.set_yticklabels(strata_names, fontsize=7.8)
axA.set_xlabel("-log10(p-value) Across Subgroup & Covariate Sensitivity Models")
axA.set_title("A  Audit Fix S3/S4: OXPHOS Collapse Survives Same-\nProcurement HF, Within-ICM, Unique-22 & UMI/MT% Adj", fontweight="bold", loc="left")
axA.legend(loc="lower right", fontsize=7.5)

# --- Panel B: Fix S3 — C2b Surface CD127 vs LVEF% Deconfounded (Binary HF Loss, Not Continuous Slope) ---
axB = fig.add_subplot(gs[0, 1])
col_hf = {"Donor": "#10B981", "NICM": "#3B82F6", "ICM": "#DC2626"}
sub_cd127 = s4.dropna(subset=["C2b_ADT_IL7R.1", "EF_pct"])
for hfg in ["Donor", "NICM", "ICM"]:
    g = sub_cd127[sub_cd127["HF_group"] == hfg]
    axB.scatter(g["EF_pct"], g["C2b_ADT_IL7R.1"], s=58, c=col_hf[hfg], edgecolors="#0F172A", linewidths=0.7, label=f"{hfg} (n={len(g)})", zorder=4)
hf_only = sub_cd127[sub_cd127["HF_group"].isin(["NICM", "ICM"])]
m_sl, b_sl = np.polyfit(hf_only["EF_pct"], hf_only["C2b_ADT_IL7R.1"], 1)
xs = np.linspace(5, 42, 50)
axB.plot(xs, m_sl * xs + b_sl, ls="--", color="#475569", lw=1.4, label="Within-HF slope (r=+0.06, p=0.80)")
axB.axhline(float(sub_cd127[sub_cd127["HF_group"] == "Donor"]["C2b_ADT_IL7R.1"].median()), ls=":", color="#10B981", lw=1.4)
axB.text(35, 2.72, "Donor median = 2.25 CLR\nHF vs Donor MW p = 0.00090", fontsize=8.0, color="#065F46", fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.25", fc="#ECFDF5", ec="#6EE7B7", alpha=0.92))
axB.set_xlabel("Left Ventricular Ejection Fraction (LVEF %)")
axB.set_ylabel("C2b Surface CD127 Protein (IL7R.1 CLR)")
axB.set_title("B  Audit Fix S3: Surface CD127 Loss Is a Binary\nHeart-Failure Shift (Avoids Two-Group LVEF Fallacy)", fontweight="bold", loc="left")
axB.legend(loc="lower right", fontsize=7.5)

# --- Panel C: Fix S2 — Strictly Non-Circular ML Benchmarks vs Step-2 Biological Residency Gate ---
axC = fig.add_subplot(gs[0, 2])
s2_lbls = [
    "Core6 -> C2 RNA\n(Coronary LODO)",
    "Core6 -> C2b\n(NO CD69/CD95!)",
    "Core6 -> FOXO1\nLvl-A Regulon",
    "Zero-Shot Frozen\n-> Carotid Plaque",
    "PanVasc 7-Marker\n-> Carotid Plaque",
    "[Step-2 Gate]\n+CD69 +CD95",
]
s2_aucs = s2["pooled_AUC"].to_numpy(dtype=float)
s2_cols = ["#1D4ED8", "#2563EB", "#3B82F6", "#0D9488", "#059669", "#F59E0B"]
y_c = np.arange(len(s2_lbls))
axC.barh(y_c, s2_aucs, color=s2_cols, alpha=0.88, edgecolor="#1E293B", height=0.60)
axC.axvline(0.5, ls=":", color="#64748B")
for i, v in enumerate(s2_aucs):
    tag = "Zero-Overlap" if i < 5 else "Bio-Gate (12.3x)"
    axC.text(v + 0.012, i, f"{v:.3f} ({tag})", va="center", fontsize=7.4, fontweight="bold")
axC.set_yticks(y_c)
axC.set_yticklabels(s2_lbls, fontsize=7.8)
axC.set_xlim(0, 1.38)
axC.set_xlabel("AUROC")
axC.set_title("C  Audit Fix S2: Separating Zero-Leakage ML AUC\nFrom Step-2 Residency Gating (+CD69/CD95)", fontweight="bold", loc="left")

# --- Panel D: Fix S1 — Coronary GSE184073 ACS vs SAP Cluster vs Gene-Rule Sensitivity ---
axD = fig.add_subplot(gs[1, 0])
g184 = s1[s1["dataset"] == "GSE184073"].set_index("condition_detail").loc[["Plaque_SAP", "Plaque_ACS"]]
metrics_d = [
    ("M1_Luo_TCF7hi_pct", "M1 Harmony\n(Batch Artifact!)", "#94A3B8"),
    ("M3_RPCA_PureStem_C6_pct", "M3 RPCA_C6\nCluster %", "#DC2626"),
    ("RNA_stem_rule_pct", "Cluster-Free\nStem RNA %", "#2563EB"),
    ("RNA_TrStem_CD69_pct", "Cluster-Free\nCD69+ Stem %", "#059669"),
]
x_d = np.arange(len(metrics_d))
sap_v = [float(g184.loc["Plaque_SAP", m[0]]) for m in metrics_d]
acs_v = [float(g184.loc["Plaque_ACS", m[0]]) for m in metrics_d]
axD.bar(x_d - 0.18, sap_v, width=0.34, color="#60A5FA", edgecolor="#1E293B", label="SAP Pool (4 pts, 1 lib; AP-1=1.59)")
axD.bar(x_d + 0.18, acs_v, width=0.34, color="#EF4444", edgecolor="#1E293B", label="ACS Pool (3 pts, 1 lib; AP-1=1.21)")
for i, (sv_i, av_i) in enumerate(zip(sap_v, acs_v)):
    axD.text(i - 0.18, sv_i + 1.8, f"{sv_i:.1f}%", ha="center", fontsize=7.3)
    axD.text(i + 0.18, av_i + 1.8, f"{av_i:.1f}%", ha="center", fontsize=7.3, fontweight="bold")
axD.set_xticks(x_d)
axD.set_xticklabels([m[1] for m in metrics_d], fontsize=7.8)
axD.set_ylim(0, 105)
axD.set_ylabel("% of Coronary Plaque CD8+ T Cells")
axD.set_title("D  Audit Fix S1: GSE184073 ACS vs SAP Sensitivity\n(df=0 Pooled Design -> Exploratory Framing Only)", fontweight="bold", loc="left")
axD.legend(loc="upper right", fontsize=7.4)

# --- Panel E: Fix S5 — GSE222318 Single-Lesion TCR Sharing & Single-Cell CD8 mRNA Dropout ---
axE = fig.add_subplot(gs[1, 1])
tiers_lbl = ["Tier 1\nPure CD8ab\n(n=103)", "Tier 3\nStrict CD8\n(n=264)", "Tier 2\nBroad CD8\n(n=324)", "Tier 4\nAll Author CD8\n(n=849)"]
tier_order = ["Tier1_Luo_Pure_CD8AB_Paired", "Tier3_Strict_CD8_Paired_264", "Tier2_Broad_CD8_Paired_324", "Tier4_Original_CD8_Paired_849"]
s5_ord = s5.set_index("lineage_tier").loc[tier_order]
x_e = np.arange(len(tiers_lbl))
vals_e = s5_ord["expanded_S1_to_S3_sharing_pct"].to_numpy(dtype=float)
axE.bar(x_e, vals_e, width=0.52, color="#7C3AED", alpha=0.86, edgecolor="#1E293B")
for i, v in enumerate(vals_e):
    c_sh = int(s5_ord["shared_S1_and_S3_Cytotoxic_clones"].iloc[i])
    c_tot = int(s5_ord["expanded_S1_StemMemory_clones"].iloc[i])
    axE.text(i, v + 2.0, f"{v:.1f}%\n({c_sh}/{c_tot})", ha="center", fontsize=7.6, fontweight="bold")
drop_pct = float(s5_ord["verified_CD8_clone_single_cell_CD8AB_mRNA_dropout_pct"].iloc[0])
axE.axhline(drop_pct, ls="--", color="#DC2626", lw=1.2)
axE.text(1.5, drop_pct - 12.0, f"Single-cell CD3 GEX mRNA dropout within\nverified CD8+ TRA/TRB clones = {drop_pct:.1f}%",
         ha="center", fontsize=7.4, color="#991B1B", bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec="#FCA5A5"))
axE.set_xticks(x_e)
axE.set_xticklabels(tiers_lbl, fontsize=7.8)
axE.set_ylim(0, 108)
axE.set_ylabel("% Expanded S1 Clones Shared with Cytotoxic S3")
axE.set_title("E  Audit Fix S5: GSE222318 (N=1 Aortic Lesion) Clonal\nOrigin Proof & Single-Cell CD3 GEX Dropout Rate", fontweight="bold", loc="left")

# --- Panel F: Master Summary Card of Complete 8-Ring Canonical Logic Closure ---
axF = fig.add_subplot(gs[1, 2])
axF.axis("off")
box = FancyBboxPatch((0.01, 0.02), 0.98, 0.94, boxstyle="round,pad=0.025", fc="#F8FAFC", ec="#1E3A8A", lw=1.4)
axF.add_patch(box)
summary_lines = [
    ("COMPLETE 8-RING PUBLICATION LOGIC SEAL", 9.0, "#1E3A8A", "bold"),
    ("1. Whole-Tissue: 150,339 coronary cells (26 arteries)", 7.4, "#0F172A", "normal"),
    ("2. Pure Gate: 15,973 CD8 -> C2b Tr-Stem (704) vs C2a", 7.4, "#0F172A", "normal"),
    ("3. Pan-Vascular: Coronary RPCA_C6 + Carotid CITE-seq", 7.4, "#0F172A", "normal"),
    ("4. Lineage: 4-stage paired DPT + TRA/TRB CDR3 sharing", 7.4, "#0F172A", "normal"),
    ("5. Regulons: FOXO1/LEF1/MYC -> NFATC2 -> TBX21/PRDM1", 7.4, "#7C2D12", "bold"),
    ("6. Stem Niche: Lymph IL7 + Laminin-CD49f + C2b->cDC1", 7.4, "#7C2D12", "bold"),
    ("7. Metabolism: Prior MI/ICM OXPHOS collapse (adj p<0.02)", 7.4, "#0F172A", "normal"),
    ("8. FACS Tool: CD127+CD26+CD49f live sort (AUC=0.938)", 7.4, "#065F46", "bold"),
    ("Wet-Lab Scope: Sorting & fate-mapping = To Validate", 7.2, "#64748B", "italic"),
]
y_pos_txt = 0.89
for txt_s, fs, col_t, fw in summary_lines:
    fstyle = "italic" if fw == "italic" else "normal"
    fweight = "bold" if fw == "bold" else "normal"
    axF.text(0.045, y_pos_txt, txt_s, fontsize=fs, color=col_t, fontweight=fweight, fontstyle=fstyle, va="center")
    y_pos_txt -= 0.091

fig.suptitle("Figure 9 | Reviewer-Grade Statistical Rigor, Covariate Deconfounding & Complete 8-Ring Logic Verification",
             fontsize=13.2, fontweight="bold", y=0.995)
save_pair(fig, "Fig09_Five_Reviewer_Defense_Statistical_Sensitivity_Audits")
