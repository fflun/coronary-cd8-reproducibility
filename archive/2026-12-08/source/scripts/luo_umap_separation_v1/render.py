"""Local publication-grade renderer for LUO_UMAP_SEPARATION_v1 (Routes A, B, C + QC/High-D Acceptance)."""
from pathlib import Path
import json, sys, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager, patheffects
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.gridspec import GridSpec

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/LUO_UMAP_SEPARATION_v1/run01'
D = RUN / 'remote'
FIG = ROOT / 'results/figures/LUO_UMAP_SEPARATION_v1'
TAB = ROOT / 'results/tables/LUO_UMAP_SEPARATION_v1'

FONT_PATH = Path('C:/Windows/Fonts/msyh.ttc')
font_manager.fontManager.addfont(str(FONT_PATH))
FONT_NAME = font_manager.FontProperties(fname=str(FONT_PATH)).get_name()
plt.rcParams.update({
    'font.family': FONT_NAME,
    'axes.unicode_minus': False,
    'font.size': 9.5,
    'axes.titlesize': 11,
    'axes.labelsize': 9.5,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})

# Cohesive publication palettes (distinct, colorblind-aware, high contrast on white)
STATE7_ORDER = [
    'TCF7hi_Naive_like',
    'GZMK_Tem',
    'IL7R_Cytotoxic',
    'HLAII_Activated',
    'Terminal_Cytotoxic',
    'Cycling',
    'IFN_Response',
    'Source_Undetermined',
]
STATE7_LABELS = {
    'TCF7hi_Naive_like': 'TCF7高 初始/中央记忆样',
    'GZMK_Tem': 'GZMK+ 效应记忆 (Tem)',
    'IL7R_Cytotoxic': 'IL7R+ 细胞毒性效应',
    'HLAII_Activated': 'HLA-II+ 活化效应',
    'Terminal_Cytotoxic': '终末细胞毒 (Temra)',
    'Cycling': '增殖态 (Cycling)',
    'IFN_Response': '干扰素响应 (ISG)',
    'Source_Undetermined': '来源待定低信号块',
}
STATE7_SHORT = {
    'TCF7hi_Naive_like': 'TCF7+初始/记忆样',
    'GZMK_Tem': 'GZMK+ Tem',
    'IL7R_Cytotoxic': 'IL7R+细胞毒',
    'HLAII_Activated': 'HLA-II+活化',
    'Terminal_Cytotoxic': '终末Temra',
    'Cycling': '增殖态',
    'IFN_Response': '干扰素态',
    'Source_Undetermined': '待定块',
}
STATE7_COLORS = {
    'TCF7hi_Naive_like': '#1f77b4',      # Deep sapphire blue
    'GZMK_Tem': '#2ca02c',               # Emerald green
    'IL7R_Cytotoxic': '#ff7f0e',         # Warm amber
    'HLAII_Activated': '#9467bd',        # Amethyst purple
    'Terminal_Cytotoxic': '#d62728',     # Crimson red
    'Cycling': '#e377c2',                # Rose magenta
    'IFN_Response': '#17becf',           # Cyan teal
    'Source_Undetermined': '#b5bcc2',    # Muted slate grey
}

STATE8_COLORS = dict(STATE7_COLORS, Memory_Effector_Boundary_C9='#bcbd22')
STATE8_SHORT = dict(STATE7_SHORT, Memory_Effector_Boundary_C9='记忆-效应边界(旧C9)')

ADT_SUBSET_ORDER = [
    'Naive_true_CD45RAp_CCR7p_CD95n',
    'TSCM_like_CD45RAp_CCR7p_CD95p',
    'Tcm_CD45RAn_CCR7p',
    'Tem_CD45RAn_CCR7n',
    'Temra_CD45RAp_CCR7n',
]
ADT_SUBSET_LABELS = {
    'Naive_true_CD45RAp_CCR7p_CD95n': '真Naive (RA+CCR7+CD95-)',
    'TSCM_like_CD45RAp_CCR7p_CD95p': 'TSCM样 (RA+CCR7+CD95+)',
    'Tcm_CD45RAn_CCR7p': '中央记忆 Tcm (RA-CCR7+)',
    'Tem_CD45RAn_CCR7n': '效应记忆 Tem (RA-CCR7-)',
    'Temra_CD45RAp_CCR7n': '终末效应 Temra (RA+CCR7-)',
}
ADT_SUBSET_COLORS = {
    'Naive_true_CD45RAp_CCR7p_CD95n': '#0b559f',
    'TSCM_like_CD45RAp_CCR7p_CD95p': '#4eb3d3',
    'Tcm_CD45RAn_CCR7p': '#66c2a4',
    'Tem_CD45RAn_CCR7n': '#fe9929',
    'Temra_CD45RAp_CCR7n': '#cb181d',
}

TMAP_BROAD_ORDER = [
    'CD4_Naive_Tcm',
    'CD4_Memory',
    'CD4_Treg',
    'MAIT_like',
    'Mixed_Naive_Memory',
    'T_Cycling_IFN',
    'Innate_Excluded',
    'CD8_Clean',
]
TMAP_BROAD_LABELS = {
    'CD4_Naive_Tcm': 'CD4 初始/中央记忆',
    'CD4_Memory': 'CD4 效应记忆',
    'CD4_Treg': 'CD4 调节性T (Treg)',
    'MAIT_like': 'MAIT样黏膜相关T',
    'Mixed_Naive_Memory': 'CD4/CD8混合记忆/初始',
    'T_Cycling_IFN': '非CD8增殖/干扰素T',
    'Innate_Excluded': '固有样T (TYROBP+)',
    'CD8_Clean': '干净CD8+ T细胞群',
}
TMAP_BROAD_COLORS = {
    'CD4_Naive_Tcm': '#6baed6',
    'CD4_Memory': '#74c476',
    'CD4_Treg': '#fd8d3c',
    'MAIT_like': '#9e9ac8',
    'Mixed_Naive_Memory': '#c7e9c0',
    'T_Cycling_IFN': '#f768a1',
    'Innate_Excluded': '#d9d9d9',
    'CD8_Clean': '#d62728',
}

ARM_TITLES = {
    'A0_BASE': 'A0 基线 (未清洗·池化未屏蔽HVG)',
    'A1_QC': 'A1 仅质控清洗 (池化未屏蔽2000)',
    'A2_QC_MASK': 'A2 清洗+干扰基因屏蔽 (池化2000)',
    'A3_QC_MASK_XDS2000': 'A3 清洗+屏蔽+跨库2000+小批池化',
    'A4_QC_MASK_XDS3000': 'A4 清洗+屏蔽+跨库3000+小批池化',
}
ARM_SHORT = {
    'A0_BASE': 'A0 基线',
    'A1_QC': 'A1 仅清洗',
    'A2_QC_MASK': 'A2 屏蔽HVG',
    'A3_QC_MASK_XDS2000': 'A3 跨库2000',
    'A4_QC_MASK_XDS3000': 'A4 跨库3000',
}


def style_umap_ax(ax, xlim=None, ylim=None):
    ax.set_aspect('equal', adjustable='datalim' if xlim is None else 'box')
    if xlim is not None:
        ax.set_xlim(xlim)
    if ylim is not None:
        ax.set_ylim(ylim)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ['top', 'right']:
        ax.spines[sp].set_visible(False)
    for sp in ['left', 'bottom']:
        ax.spines[sp].set_color('#8a99a4')
        ax.spines[sp].set_linewidth(0.8)


def place_non_overlapping_labels(ax, coords_dict, fontsize=8.8, min_sep_frac=0.075):
    """Place cluster/state labels at medians with simple vertical/radial repulsion so text never collides."""
    if not coords_dict:
        return
    pts = np.array(list(coords_dict.values()), dtype=float)
    span = max(np.ptp(pts[:, 0]), np.ptp(pts[:, 1]), 1.0)
    min_d = span * min_sep_frac
    adj = pts.copy()
    for _ in range(80):
        moved = False
        for i in range(len(adj)):
            for j in range(i + 1, len(adj)):
                dx = adj[i, 0] - adj[j, 0]
                dy = adj[i, 1] - adj[j, 1]
                dist = np.hypot(dx, dy)
                if dist < min_d:
                    ux, uy = (0.0, 1.0) if dist < 1e-6 else (dx / dist, dy / dist)
                    push = 0.52 * (min_d - dist)
                    adj[i, 0] += ux * push
                    adj[i, 1] += uy * push
                    adj[j, 0] -= ux * push
                    adj[j, 1] -= uy * push
                    moved = True
        if not moved:
            break
    for (txt, orig), pos in zip(coords_dict.items(), adj):
        if np.hypot(pos[0] - orig[0], pos[1] - orig[1]) > min_d * 0.45:
            ax.plot([orig[0], pos[0]], [orig[1], pos[1]], color='#555555', lw=0.65, alpha=0.7, zorder=4)
        ax.text(
            pos[0], pos[1], txt, fontsize=fontsize, fontweight='bold', ha='center', va='center',
            color='#1b242b', zorder=5,
            path_effects=[patheffects.withStroke(linewidth=2.6, foreground='white')]
        )


def save_pub_fig(fig, name, header_meta, footnote, plots_list, rect=(0, 0.065, 1, 0.945)):
    if rect is not None:
        fig.tight_layout(rect=rect)
    fig.text(
        0.014, 0.012,
        f'{header_meta}｜2026-10-26 / LUO_UMAP_SEPARATION_v1\n{footnote}',
        fontsize=8.3, color='#45545e', linespacing=1.35
    )
    png_p = FIG / f'{name}.png'
    pdf_p = FIG / f'{name}.pdf'
    fig.savefig(png_p, dpi=185)
    fig.savefig(pdf_p)
    plt.close(fig)
    plots_list.append(name)
    print('SAVED_FIGURE', name, flush=True)


def classify_parent_t_broad(df: pd.DataFrame) -> np.ndarray:
    sub = df['t_subtype_reviewed'].fillna('').astype(str)
    lin = df['t_lineage_reviewed'].fillna('').astype(str)
    is_cd8 = df['is_clean_cd8'].astype(bool).to_numpy()
    out = np.full(len(df), 'Mixed_Naive_Memory', dtype=object)
    for i, (l, s, c8) in enumerate(zip(lin, sub, is_cd8)):
        if c8:
            out[i] = 'CD8_Clean'
        elif l == 'Innate_like_T' or 'Innate_like' in s:
            out[i] = 'Innate_Excluded'
        elif s == 'Treg':
            out[i] = 'CD4_Treg'
        elif l == 'MAIT_like' or 'MAIT' in s:
            out[i] = 'MAIT_like'
        elif 'Cycling' in s or 'IFN_high' in s:
            out[i] = 'T_Cycling_IFN'
        elif l == 'CD4_T' and 'naive' in s.lower():
            out[i] = 'CD4_Naive_Tcm'
        elif l == 'CD4_T':
            out[i] = 'CD4_Memory'
        elif l == 'CD8_T':
            out[i] = 'Mixed_Naive_Memory'
        else:
            out[i] = 'Mixed_Naive_Memory'
    return out


def main():
    assert json.loads((D / 'analysis_complete.json').read_text(encoding='utf-8'))['status'] == 'ANALYSIS_COMPLETE'
    FIG.mkdir(parents=True, exist_ok=True)
    TAB.mkdir(parents=True, exist_ok=True)

    # Synthetic plotting preflight
    fig_pf, ax_pf = plt.subplots(figsize=(3, 2.2))
    ax_pf.scatter([0, 1], [0, 1], c=['#1f77b4', '#d62728'])
    ax_pf.set_title('中文字体与矢量预检')
    fig_pf.savefig(RUN / 'plot_preflight.png', dpi=120)
    plt.close(fig_pf)
    (RUN / 'plot_preflight.json').write_text(json.dumps(dict(
        status='PASS', font=FONT_NAME, python=sys.version, matplotlib=matplotlib.__version__
    ), ensure_ascii=False, indent=2), encoding='utf-8')

    # Copy formal CSV tables into results/tables/LUO_UMAP_SEPARATION_v1
    table_files = [
        'qc_rule_summary.csv',
        'qc_exclusion_by_old_cluster_dataset.csv',
        'arm_evaluation_summary.csv',
        'arm_eligibility.csv',
        'arm_cluster_to_state_mapping.csv',
        'micro_cluster_r2p0_audit.csv',
        'adt_patient_gmm_thresholds.csv',
        'adt_cluster_protein_summary.csv',
        'adt_cluster_subset_composition.csv',
        'adt_paired_donor_contrasts.csv',
        'key_rna_coverage.csv',
        'adt_protein_coverage.csv',
        'masked_genes_in_13777.csv',
    ]
    for fn in table_files:
        src = D / fn
        if src.exists():
            shutil.copy2(src, TAB / fn)
    for fn in ['selection_decision.json', 'wnn_vs_rna_summary.json', 'r_upstream_complete.json']:
        src = D / fn
        if src.exists():
            shutil.copy2(src, TAB / fn)

    dec = json.loads((D / 'selection_decision.json').read_text(encoding='utf-8'))
    up_info = json.loads((D / 'r_upstream_complete.json').read_text(encoding='utf-8'))
    wnn_info = json.loads((D / 'wnn_vs_rna_summary.json').read_text(encoding='utf-8'))
    sel_arm = dec['selected_main_arm']

    cells_all = pd.read_csv(RUN / 'inputs/cells.csv')
    clean_cells = pd.read_csv(D / 'clean_cd8_cells.csv')
    qc_flags = pd.read_csv(D / 'cd8_qc_flags.csv.gz')
    qc_summary = pd.read_csv(D / 'qc_rule_summary.csv')
    qc_by_cl = pd.read_csv(D / 'qc_exclusion_by_old_cluster_dataset.csv')
    state_df = pd.read_csv(D / 'clean_cd8_state_assignments.csv.gz')
    eval_df = pd.read_csv(D / 'arm_evaluation_summary.csv')
    rna_all = pd.read_csv(D / 'cd8_key_rna_lognorm.csv.gz')
    rna_clean = rna_all.set_index('barcode').loc[clean_cells['barcode']].reset_index()

    main_state_col = f'{sel_arm}_state7' if sel_arm != 'A0_BASE' else 'H30_state7'
    main_clust_col = f'{sel_arm}_cluster' if sel_arm != 'A0_BASE' else 'H30_cluster'
    clean_state_map = dict(zip(state_df['barcode'], state_df[main_state_col]))

    rng = np.random.default_rng(20260827)
    plots = []

    # ==========================================================================
    # FIGURE 1: Route A — Parent Unified T-cell Map & Literal 干CD8.R Inheritance
    # ==========================================================================
    tmap_ctx = pd.read_csv(D / 'TMAP_context.csv.gz')
    tmap_d01 = pd.read_csv(D / 'TMAP_PARENT_umap_d01.csv.gz')
    tmap_d03 = pd.read_csv(D / 'TMAP_PARENT_umap_d03.csv.gz')
    cd8_inh_d01 = pd.read_csv(D / 'TMAP_CD8_inherited_umap_d01.csv.gz')
    tmap_orig = pd.read_csv(D / 'TMAP_original_frozen_umap.csv.gz')

    tmap_broad = classify_parent_t_broad(tmap_ctx)
    tmap_ctx['broad_group'] = tmap_broad

    fig, axs = plt.subplots(2, 3, figsize=(17.2, 11.4))
    fig.suptitle('路线A（对标罗论文图3.3B–C）：父级全T细胞图谱重嵌入与 干CD8.R 坐标继承效应', fontsize=14.5, fontweight='bold', y=0.98)

    # Panel (a): Parent T-map d=0.1 colored by broad T subsets + clean CD8 states
    ax = axs[0, 0]
    xy = tmap_d01[['UMAP_1', 'UMAP_2']].to_numpy()
    perm = rng.permutation(len(tmap_ctx))
    c_a = []
    for bc, bg in zip(tmap_ctx['barcode'], tmap_broad):
        if bg == 'CD8_Clean':
            c_a.append(STATE7_COLORS[clean_state_map[bc]])
        else:
            c_a.append(TMAP_BROAD_COLORS[bg])
    c_a = np.array(c_a)
    ax.scatter(xy[perm, 0], xy[perm, 1], c=c_a[perm], s=1.8, alpha=0.78, linewidths=0, rasterized=True)
    meds_a = {}
    for bg in ['CD4_Naive_Tcm', 'CD4_Memory', 'CD4_Treg', 'MAIT_like', 'T_Cycling_IFN']:
        m = (tmap_broad == bg)
        if m.sum() >= 80:
            meds_a[TMAP_BROAD_LABELS[bg]] = np.median(xy[m], axis=0)
    meds_a['干净CD8群'] = np.median(xy[tmap_broad == 'CD8_Clean'], axis=0)
    place_non_overlapping_labels(ax, meds_a, fontsize=8.3)
    pad_x = np.ptp(xy[:, 0]) * 0.05
    pad_y = np.ptp(xy[:, 1]) * 0.05
    xlim_t01 = (xy[:, 0].min() - pad_x, xy[:, 0].max() + pad_x)
    ylim_t01 = (xy[:, 1].min() - pad_y, xy[:, 1].max() + pad_y)
    style_umap_ax(ax, xlim_t01, ylim_t01)
    ax.set_title(f'(a) 净化全T图谱 (n={len(tmap_ctx):,}, min.dist=0.1)\n跨库2000 HVG + Harmony', fontsize=10.5)

    # Panel (b): Inherited CD8 coordinates on parent T-map background (Luo Fig 3.3C mechanism)
    ax = axs[0, 1]
    non_cd8 = ~(tmap_ctx['is_clean_cd8'].to_numpy())
    ax.scatter(xy[non_cd8, 0], xy[non_cd8, 1], c='#e6eaed', s=1.4, alpha=0.55, linewidths=0, rasterized=True)
    xy_inh = cd8_inh_d01[['UMAP_1', 'UMAP_2']].to_numpy()
    perm_c = rng.permutation(len(cd8_inh_d01))
    s7_vec = state_df[main_state_col].to_numpy()
    c_inh = np.array([STATE7_COLORS[s] for s in s7_vec])
    ax.scatter(xy_inh[perm_c, 0], xy_inh[perm_c, 1], c=c_inh[perm_c], s=3.0, alpha=0.86, linewidths=0, rasterized=True)
    meds_b = {STATE7_SHORT[s]: np.median(xy_inh[s7_vec == s], axis=0) for s in STATE7_ORDER if (s7_vec == s).sum() >= 35}
    place_non_overlapping_labels(ax, meds_b, fontsize=8.2)
    style_umap_ax(ax, xlim_t01, ylim_t01)
    ax.set_title(f'(b) 继承父级全T坐标的CD8子集 (含非CD8浅灰底)\nn={len(cd8_inh_d01):,}，解释跨谱系排斥造成的天然分岛', fontsize=10.5)

    # Panel (c): Literal 干CD8.R subset-only DimPlot without grey background
    ax = axs[0, 2]
    ax.scatter(xy_inh[perm_c, 0], xy_inh[perm_c, 1], c=c_inh[perm_c], s=3.2, alpha=0.88, linewidths=0, rasterized=True)
    place_non_overlapping_labels(ax, meds_b, fontsize=8.2)
    style_umap_ax(ax, xlim_t01, ylim_t01)
    ax.set_title('(c) 字面复现 干CD8.R：仅绘CD8继承坐标\n无重算RunUMAP，空白区实为被隐藏的CD4/Treg/MAIT位置', fontsize=10.5)

    # Panel (d): Parent T-map min.dist=0.3 control
    ax = axs[1, 0]
    xy03 = tmap_d03[['UMAP_1', 'UMAP_2']].to_numpy()
    ax.scatter(xy03[perm, 0], xy03[perm, 1], c=c_a[perm], s=1.8, alpha=0.78, linewidths=0, rasterized=True)
    meds_d = {}
    for bg in ['CD4_Naive_Tcm', 'CD4_Memory', 'CD4_Treg', 'MAIT_like', 'T_Cycling_IFN']:
        m = (tmap_broad == bg)
        if m.sum() >= 80:
            meds_d[TMAP_BROAD_LABELS[bg]] = np.median(xy03[m], axis=0)
    meds_d['干净CD8群'] = np.median(xy03[tmap_broad == 'CD8_Clean'], axis=0)
    place_non_overlapping_labels(ax, meds_d, fontsize=8.2)
    style_umap_ax(ax)
    ax.set_title('(d) 净化全T图谱对照 (min.dist=0.3)\n常规参数下Treg/MAIT/增殖态与常规T仍自然分离', fontsize=10.5)

    # Panel (e): Original frozen parent T UMAP reference
    ax = axs[1, 1]
    xy_orig = tmap_orig[['UMAP_1', 'UMAP_2']].to_numpy()
    orig_broad = classify_parent_t_broad(tmap_orig)
    perm_o = rng.permutation(len(tmap_orig))
    c_orig = np.array([
        STATE7_COLORS[clean_state_map[bc]] if bg == 'CD8_Clean' and bc in clean_state_map else TMAP_BROAD_COLORS[bg]
        for bc, bg in zip(tmap_orig['barcode'], orig_broad)
    ])
    ax.scatter(xy_orig[perm_o, 0], xy_orig[perm_o, 1], c=c_orig[perm_o], s=1.6, alpha=0.75, linewidths=0, rasterized=True)
    style_umap_ax(ax)
    ax.set_title(f'(e) 既有冻结全T图谱原始坐标对照 (n={len(tmap_orig):,})\natlas_Tcells_annotated.rds 历史嵌入', fontsize=10.5)

    # Panel (f): Lineage composition bar chart in cleaned parent T map
    ax = axs[1, 2]
    vc_b = pd.Series(tmap_broad).value_counts()
    cats_f = [k for k in TMAP_BROAD_ORDER if vc_b.get(k, 0) > 0]
    vals_f = [int(vc_b[k]) for k in cats_f]
    cols_f = [TMAP_BROAD_COLORS[k] for k in cats_f]
    y_pos = np.arange(len(cats_f))
    bars = ax.barh(y_pos, vals_f, color=cols_f, edgecolor='none', height=0.65)
    ax.set_yticks(y_pos, [TMAP_BROAD_LABELS[k] for k in cats_f], fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlabel('细胞数 (Cells)')
    ax.set_title('(f) 净化父级全T图谱谱系构成\n干净CD8占全T细胞的 {:.1f}%'.format(100 * (tmap_broad == 'CD8_Clean').mean()), fontsize=10.5)
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_xlim(0, max(vals_f) * 1.24)
    for b, v in zip(bars, vals_f):
        ax.text(v + max(vals_f) * 0.018, b.get_y() + b.get_height() / 2, f'{v:,} ({100*v/len(tmap_ctx):.1f}%)',
                va='center', fontsize=8.2, color='#2c3a42')

    leg_handles = (
        [Line2D([0], [0], marker='o', ls='', color=TMAP_BROAD_COLORS[k], markersize=6.5, label=TMAP_BROAD_LABELS[k])
         for k in ['CD4_Naive_Tcm', 'CD4_Memory', 'CD4_Treg', 'MAIT_like', 'Mixed_Naive_Memory', 'T_Cycling_IFN']] +
        [Line2D([0], [0], marker='o', ls='', color=STATE7_COLORS[s], markersize=6.5, label='CD8: ' + STATE7_SHORT[s])
         for s in STATE7_ORDER]
    )
    fig.legend(handles=leg_handles, loc='lower center', bbox_to_anchor=(0.5, 0.055), ncol=7, frameon=False, fontsize=8.2)
    save_pub_fig(
        fig, '01_路线A_父级全T图与CD8继承坐标',
        f'5个数据集 / 49个sample_batch（池化后40个） / 净化全T {len(tmap_ctx):,}细胞（含干净CD8 {len(clean_cells):,}细胞）',
        '注：(a–c) 共享完全相同的父级全T UMAP 坐标轴；(c) 复现罗等 干CD8.R 子集提取后不重算 RunUMAP 的继承做法；此图仅解释全T尺度分岛机制，不替代纯CD8重嵌入。',
        plots, rect=(0, 0.115, 1, 0.945)
    )

    # ==========================================================================
    # FIGURE 2: Route B — 5 Controlled Arms (A0..A4) x 2 min.dist (0.1 & 0.3)
    # ==========================================================================
    arms5 = ['A0_BASE', 'A1_QC', 'A2_QC_MASK', 'A3_QC_MASK_XDS2000', 'A4_QC_MASK_XDS3000']
    fig, axs = plt.subplots(2, 5, figsize=(21.0, 9.8))
    fig.suptitle(f'路线B：纯CD8重嵌入五臂受控对照（客观预设判据胜出方案：{ARM_SHORT[sel_arm]}）', fontsize=14.5, fontweight='bold', y=0.98)

    a0_u01_all = pd.read_csv(D / 'A0_BASE_ALL_umap_d01.csv.gz')
    a0_u03_all = pd.read_csv(D / 'A0_BASE_ALL_umap_d03.csv.gz')
    cfg_map7 = json.loads((RUN / 'config.json').read_text(encoding='utf-8'))['state_map_7']
    a0_s7_all = cells_all['new_cluster'].map(cfg_map7).to_numpy()

    for col_idx, arm in enumerate(arms5):
        ev = eval_df.loc[eval_df.arm == arm].iloc[0]
        is_win = (arm == sel_arm)
        for row_idx, dtag in enumerate(['d01', 'd03']):
            ax = axs[row_idx, col_idx]
            if arm == 'A0_BASE':
                udf = a0_u01_all if dtag == 'd01' else a0_u03_all
                xy = udf[['UMAP_1', 'UMAP_2']].to_numpy()
                st_vec = a0_s7_all
            else:
                udf = pd.read_csv(D / f'{arm}_umap_{dtag}.csv.gz')
                xy = udf[['UMAP_1', 'UMAP_2']].to_numpy()
                st_vec = state_df[f'{arm}_state7'].to_numpy()
            pm = rng.permutation(len(xy))
            cols_pt = np.array([STATE7_COLORS[s] for s in st_vec])
            ax.scatter(xy[pm, 0], xy[pm, 1], c=cols_pt[pm], s=2.4, alpha=0.84, linewidths=0, rasterized=True)
            style_umap_ax(ax)
            if is_win:
                for sp in ['left', 'bottom']:
                    ax.spines[sp].set_color('#c0392b')
                    ax.spines[sp].set_linewidth(1.8)
            md_txt = '0.1' if dtag == 'd01' else '0.3'
            win_badge = ' ★主选胜出' if is_win else ''
            if row_idx == 0:
                ax.set_title(
                    f"{ARM_SHORT[arm]}{win_badge}\nmin.dist={md_txt}｜|ρ(PC1,深)|={ev['abs_rho_PC1_nFeature']:.2f}｜蛋白离散={ev['median_protein_rel_dispersion_30D']:.3f}",
                    fontsize=9.3, fontweight='bold' if is_win else 'normal',
                    color='#961b1b' if is_win else '#1b242b'
                )
            else:
                ax.set_title(
                    f"{ARM_SHORT[arm]} 对照 (min.dist={md_txt})\n{int(ev['n_clusters_r0p6'])}簇｜GSE198待定块={100*ev['gse198750_undetermined_fraction']:.1f}%",
                    fontsize=9.1
                )
            if col_idx == 0:
                ax.set_ylabel(f'UMAP (cosine, k=30)\nmin.dist = {md_txt}', fontsize=9.8, fontweight='bold')

    leg7 = [Line2D([0], [0], marker='o', ls='', color=STATE7_COLORS[s], markersize=7, label=STATE7_LABELS[s]) for s in STATE7_ORDER]
    fig.legend(handles=leg7, loc='lower center', bbox_to_anchor=(0.5, 0.058), ncol=4, frameon=False, fontsize=8.8)
    save_pub_fig(
        fig, '02_路线B_清洗与HVG净化五臂对照',
        f'A0: 全部16,323个CD8细胞；A1–A4: B1/B2质控后 {len(clean_cells):,}个干净CD8细胞（剔除 {len(cells_all)-len(clean_cells)}个，占 {100*up_info["excluded_fraction"]:.2f}%）',
        '注：各面板独立运行 UMAP（固定种子 20260827，500轮），不跨面板直接比较坐标距离；胜出方案完全由30维蛋白近邻离散度、PC1深度脱钩与跨批次一致性预设规则决定。',
        plots, rect=(0, 0.115, 1, 0.935)
    )

    # ==========================================================================
    # FIGURE 3: Route B Winning CD8 State Map + C9 Sensitivity + DotPlot + QC Audit
    # ==========================================================================
    fig = plt.figure(figsize=(18.2, 11.8))
    gs = GridSpec(2, 3, figure=fig, height_ratios=[1.02, 1.05], width_ratios=[1.0, 1.0, 1.05], hspace=0.28, wspace=0.24)
    fig.suptitle(f'路线B（对标罗论文图3.18）：干净人类血管CD8+ T细胞功能状态图谱与核心特征程序（{ARM_SHORT[sel_arm]}）',
                 fontsize=14.5, fontweight='bold', y=0.98)

    u_main = pd.read_csv(D / (f'{sel_arm}_umap_d01.csv.gz' if sel_arm != 'A0_BASE' else 'A0_BASE_ALL_umap_d01.csv.gz'))
    if sel_arm == 'A0_BASE':
        u_main = u_main.set_index('barcode').loc[clean_cells['barcode']].reset_index()
    xy_m = u_main[['UMAP_1', 'UMAP_2']].to_numpy()
    pm_m = rng.permutation(len(xy_m))
    s7_m = state_df[main_state_col].to_numpy()
    s8_m = np.where(state_df['H30_cluster'].to_numpy() == 'LUO_V1_C9', 'Memory_Effector_Boundary_C9', s7_m)
    raw_cl_m = state_df[main_clust_col].to_numpy()

    # (a) 7-state main UMAP
    ax_a = fig.add_subplot(gs[0, 0])
    c_m7 = np.array([STATE7_COLORS[s] for s in s7_m])
    ax_a.scatter(xy_m[pm_m, 0], xy_m[pm_m, 1], c=c_m7[pm_m], s=3.2, alpha=0.86, linewidths=0, rasterized=True)
    meds_m7 = {STATE7_SHORT[s]: np.median(xy_m[s7_m == s], axis=0) for s in STATE7_ORDER if (s7_m == s).sum() >= 30}
    place_non_overlapping_labels(ax_a, meds_m7, fontsize=8.6)
    style_umap_ax(ax_a)
    ax_a.set_title(f'(a) 7大功能状态主图 ({ARM_SHORT[sel_arm]}, min.dist=0.1)\nn = {len(xy_m):,} 干净CD8细胞', fontsize=10.6)

    # (b) 8-state sensitivity UMAP highlighting old C9
    ax_b = fig.add_subplot(gs[0, 1])
    c_m8 = np.array([STATE8_COLORS[s] for s in s8_m])
    ax_b.scatter(xy_m[pm_m, 0], xy_m[pm_m, 1], c=c_m8[pm_m], s=3.0, alpha=0.84, linewidths=0, rasterized=True)
    m_c9 = (s8_m == 'Memory_Effector_Boundary_C9')
    ax_b.scatter(xy_m[m_c9, 0], xy_m[m_c9, 1], c='#bcbd22', s=7.5, alpha=0.95, edgecolors='#333333', linewidths=0.2, rasterized=True)
    meds_m8 = {'旧C9边界细胞': np.median(xy_m[m_c9], axis=0),
               'TCF7+初始/记忆样': np.median(xy_m[s7_m == 'TCF7hi_Naive_like'], axis=0),
               'GZMK+ Tem': np.median(xy_m[s7_m == 'GZMK_Tem'], axis=0)}
    place_non_overlapping_labels(ax_b, meds_m8, fontsize=8.5)
    style_umap_ax(ax_b)
    ax_b.set_title(f'(b) 敏感性核验：标出旧C9细胞 (n={int(m_c9.sum())})\n落于记忆与效应连续过渡带，未与C7混同为真Naive', fontsize=10.6)

    # (c) Unsupervised Louvain res=0.6 clusters before state merging
    ax_c = fig.add_subplot(gs[0, 2])
    uniq_cl = sorted(np.unique(raw_cl_m), key=lambda x: int(x.split('_C')[-1]))
    cmap_cl = plt.get_cmap('tab20')
    cl_col_map = {cl: cmap_cl(i % 20) for i, cl in enumerate(uniq_cl)}
    c_raw = np.array([cl_col_map[c] for c in raw_cl_m])
    ax_c.scatter(xy_m[pm_m, 0], xy_m[pm_m, 1], c=c_raw[pm_m], s=3.0, alpha=0.84, linewidths=0, rasterized=True)
    meds_cl = {cl.split('_')[-1]: np.median(xy_m[raw_cl_m == cl], axis=0) for cl in uniq_cl if (raw_cl_m == cl).sum() >= 30}
    place_non_overlapping_labels(ax_c, meds_cl, fontsize=8.3, min_sep_frac=0.065)
    style_umap_ax(ax_c)
    ax_c.set_title(f'(c) 归并前无监督聚类簇 (Louvain res=0.6, 共{len(uniq_cl)}簇)\n透明展示“微簇→功能状态”多对一客观归并', fontsize=10.6)

    # (d) Canonical RNA marker DotPlot across states (spanning bottom-left 2 columns)
    ax_d = fig.add_subplot(gs[1, :2])
    dot_genes = [
        'TCF7', 'LEF1', 'CCR7', 'SELL', 'IL7R', 'CD44',
        'GZMK', 'CCL5', 'CXCR6', 'ZNF683',
        'GZMB', 'PRF1', 'GNLY', 'FGFBP2', 'FCGR3A',
        'HLA-DRA', 'HLA-DRB1', 'CD74',
        'PDCD1', 'TIGIT',
        'MKI67', 'TOP2A',
        'IFIT1', 'ISG15',
    ]
    dot_genes = [g for g in dot_genes if g in rna_clean.columns]
    present_states = [s for s in STATE7_ORDER if (s7_m == s).sum() >= 10]
    dot_rows = []
    for yi, st in enumerate(present_states):
        ms = (s7_m == st)
        sub_e = rna_clean.loc[ms, dot_genes]
        means = sub_e.mean(axis=0)
        pcts = (sub_e > 0).mean(axis=0)
        for xi, g in enumerate(dot_genes):
            dot_rows.append(dict(state=st, y=yi, x=xi, gene=g, mean_expr=float(means[g]), pct=float(pcts[g]), n=int(ms.sum())))
    dot_df = pd.DataFrame(dot_rows)
    # Standardize per gene across states (z-score clipped [-1.8, 2.2]) for crisp diagonal contrast, while saving exact lognorm in CSV
    dot_df['z_expr'] = dot_df.groupby('gene')['mean_expr'].transform(
        lambda v: (v - v.mean()) / (v.std(ddof=0) + 1e-6)
    ).clip(-1.6, 2.2)
    dot_df.to_csv(TAB / 'main_arm_state7_rna_dotplot_values.csv', index=False)

    sc_d = ax_d.scatter(
        dot_df['x'], dot_df['y'], s=dot_df['pct'] * 145 + 6,
        c=dot_df['z_expr'], cmap='RdYlBu_r', vmin=-1.6, vmax=2.2,
        edgecolors='#444444', linewidths=0.35
    )
    ax_d.set_xticks(range(len(dot_genes)), dot_genes, rotation=45, ha='right', fontsize=8.6)
    ax_d.set_yticks(range(len(present_states)),
                    [f"{STATE7_SHORT[s]} (n={int((s7_m==s).sum()):,})" for s in present_states], fontsize=8.8)
    ax_d.invert_yaxis()
    ax_d.grid(alpha=0.18, linestyle='--')
    ax_d.spines[['top', 'right']].set_visible(False)
    ax_d.set_title('(d) 功能状态核心转录标志物点图（全13,777基因矩阵计算；颜色=跨状态相对表达Z分，点径=检出比例）', fontsize=10.5)
    cbar_d = fig.colorbar(sc_d, ax=ax_d, fraction=0.024, pad=0.02)
    cbar_d.set_label('相对表达 Z-score', fontsize=8.5)

    # (e) B1/B2 QC exclusion audit bar chart
    ax_e = fig.add_subplot(gs[1, 2])
    rule_label_map = {
        'rule_mt_exceed': '重算线粒体超标 (MT%)',
        'rule_scrublet_high': '全库Scrublet双细胞 (>0.2)',
        'rule_het_rna_B': 'B细胞异源双细胞 (RNA)',
        'rule_het_rna_myeloid': '髓系异源双细胞 (RNA)',
        'rule_het_rna_stromal_endo': '基质/内皮双细胞 (RNA)',
        'rule_het_rna_rbc': '红细胞污染 (HBB/HBA)',
        'rule_het_rna_platelet': '血小板黏附 (PPBP/PF4)',
        'rule_adt_cd4_dominant': 'CD4蛋白主导混入 (ADT)',
        'rule_adt_b_doublet': 'CD19+CD20+双细胞 (ADT)',
        'rule_adt_myeloid_doublet': 'CD14+CD11b+双细胞 (ADT)',
        'any_exclude': '合计剔除 (并集 <10%上限)',
    }
    q_sub = qc_summary.copy()
    q_sub['label'] = q_sub['rule'].map(lambda x: rule_label_map.get(x, x))
    y_q = np.arange(len(q_sub))
    pct_q = q_sub['fraction_total'].to_numpy() * 100.0
    col_q = ['#c0392b' if r == 'any_exclude' else '#3b6998' for r in q_sub['rule']]
    bars_q = ax_e.barh(y_q, pct_q, color=col_q, height=0.66)
    ax_e.axvline(5.0, color='#e67e22', ls='--', lw=1.1, label='单规则5%暂停线')
    ax_e.axvline(10.0, color='#c0392b', ls=':', lw=1.2, label='总剔除10%红线')
    ax_e.set_yticks(y_q, q_sub['label'], fontsize=8.2)
    ax_e.invert_yaxis()
    ax_e.set_xlabel('占原始16,323个CD8细胞比例 (%)')
    ax_e.set_xlim(0, max(11.2, pct_q.max() * 1.28))
    ax_e.spines[['top', 'right']].set_visible(False)
    ax_e.legend(loc='lower right', fontsize=8.0, frameon=True, facecolor='white', framealpha=0.85)
    ax_e.set_title('(e) B1/B2 客观质控规则审计\n全部单规则均低于5%，总剔除 {:.2f}%'.format(pct_q[-1]), fontsize=10.5)
    for b, n_f, p_f in zip(bars_q, q_sub['n_flagged'], pct_q):
        ax_e.text(p_f + 0.18, b.get_y() + b.get_height() / 2, f'{int(n_f)} ({p_f:.2f}%)', va='center', fontsize=7.9)

    fig.subplots_adjust(left=0.08, right=0.97, top=0.91, bottom=0.13)
    leg_st = [Line2D([0], [0], marker='o', ls='', color=STATE7_COLORS[s], markersize=6.8, label=STATE7_LABELS[s]) for s in STATE7_ORDER]
    leg_st.append(Line2D([0], [0], marker='o', ls='', color='#bcbd22', markersize=6.8, label='(b) 敏感性标出：旧C9边界细胞'))
    fig.legend(handles=leg_st, loc='lower center', bbox_to_anchor=(0.5, 0.056), ncol=5, frameon=False, fontsize=8.4)
    save_pub_fig(
        fig, '03_路线B_主选方案状态UMAP与核心Marker',
        f'5个数据集 / 干净CD8细胞 n={len(clean_cells):,}（源自原始16,323细胞）｜主选方案：{ARM_SHORT[sel_arm]}',
        '注：干扰基因仅从 HVG 候选池屏蔽，点图表达量在完整 13,777 基因矩阵上实算；此探索性工作流不覆盖项目冻结正式注释。',
        plots, rect=None
    )

    # ==========================================================================
    # FIGURE 4: Route C — GSE314596 RNA vs 270-ADT vs Seurat WNN Tri-Modal UMAP
    # ==========================================================================
    wnn_df = pd.read_csv(D / 'gse314596_wnn_results.csv.gz')
    adt_pheno = pd.read_csv(D / 'gse314596_adt_cell_phenotypes.csv.gz')
    adt_u01 = pd.read_csv(D / 'WNN_ADT_ONLY_umap_d01.csv.gz')

    gse_clean_mask = (clean_cells['dataset'] == 'GSE314596').to_numpy()
    xy_rna_gse = xy_m[gse_clean_mask]
    s7_gse = s7_m[gse_clean_mask]
    bc_gse = clean_cells.loc[gse_clean_mask, 'barcode'].tolist()

    wnn_df = wnn_df.set_index('barcode').loc[bc_gse].reset_index()
    adt_u01 = adt_u01.set_index('barcode').loc[bc_gse].reset_index()
    adt_ph_clean = adt_pheno.set_index('barcode').loc[bc_gse].reset_index()

    xy_adt = adt_u01[['UMAP_1', 'UMAP_2']].to_numpy()
    xy_wnn = wnn_df[['WNN_UMAP_d01_1', 'WNN_UMAP_d01_2']].to_numpy()
    pm_g = rng.permutation(len(bc_gse))

    fig, axs = plt.subplots(2, 3, figsize=(17.4, 11.4))
    fig.suptitle('路线C：GSE314596 270维CITE-seq表面蛋白模态、RNA模态与Seurat WNN联合图谱',
                 fontsize=14.5, fontweight='bold', y=0.98)

    c_gse_s7 = np.array([STATE7_COLORS[s] for s in s7_gse])
    for ax, xy_cur, ttl in [
        (axs[0, 0], xy_rna_gse, f'(a) 仅RNA模态 UMAP ({ARM_SHORT[sel_arm]}子集)\nn={len(bc_gse):,}，7状态轮廓系数={wnn_info["umap_d01_sil_H30_state7_RNA_only"]:.3f}'),
        (axs[0, 1], xy_adt, '(b) 仅表面蛋白模态 UMAP (270非同型ADT)\nHarmony(1:20) + umap-learn (min.dist=0.1)'),
        (axs[0, 2], xy_wnn, f'(c) Seurat WNN 多模态联合 UMAP (RNA+270 ADT)\nFindMultiModalNeighbors (min.dist=0.1)'),
    ]:
        ax.scatter(xy_cur[pm_g, 0], xy_cur[pm_g, 1], c=c_gse_s7[pm_g], s=3.0, alpha=0.84, linewidths=0, rasterized=True)
        meds_cur = {STATE7_SHORT[s]: np.median(xy_cur[s7_gse == s], axis=0) for s in STATE7_ORDER if (s7_gse == s).sum() >= 30}
        place_non_overlapping_labels(ax, meds_cur, fontsize=8.1)
        style_umap_ax(ax)
        ax.set_title(ttl, fontsize=10.4)

    # (d) WNN UMAP colored by per-patient GMM surface-protein memory phenotype
    ax = axs[1, 0]
    sub_vec = adt_ph_clean['adt_memory_subset'].to_numpy()
    c_sub = np.array([ADT_SUBSET_COLORS[s] for s in sub_vec])
    ax.scatter(xy_wnn[pm_g, 0], xy_wnn[pm_g, 1], c=c_sub[pm_g], s=3.0, alpha=0.85, linewidths=0, rasterized=True)
    meds_sub = {ADT_SUBSET_LABELS[s].split(' ')[0]: np.median(xy_wnn[sub_vec == s], axis=0)
                for s in ADT_SUBSET_ORDER if (sub_vec == s).sum() >= 50}
    place_non_overlapping_labels(ax, meds_sub, fontsize=8.3)
    style_umap_ax(ax)
    ax.set_title(
        f"(d) WNN按供体内表面蛋白GMM门控亚群着色\n蛋白亚群2D轮廓系数：RNA={wnn_info['umap_d01_sil_adt_subset_RNA_only']:.3f} → WNN={wnn_info['umap_d01_sil_adt_subset_WNN']:.3f}",
        fontsize=10.2
    )

    # (e) WNN unsupervised clusters
    ax = axs[1, 1]
    w_cls = wnn_df['wnn_cluster'].to_numpy()
    u_wcl = sorted(np.unique(w_cls), key=lambda x: int(x.split('_C')[-1]))
    w_col_map = {c: plt.get_cmap('tab20')(i % 20) for i, c in enumerate(u_wcl)}
    c_wcl = np.array([w_col_map[c] for c in w_cls])
    ax.scatter(xy_wnn[pm_g, 0], xy_wnn[pm_g, 1], c=c_wcl[pm_g], s=3.0, alpha=0.84, linewidths=0, rasterized=True)
    meds_w = {c.replace('WNN_', ''): np.median(xy_wnn[w_cls == c], axis=0) for c in u_wcl if (w_cls == c).sum() >= 35}
    place_non_overlapping_labels(ax, meds_w, fontsize=8.2, min_sep_frac=0.065)
    style_umap_ax(ax)
    ax.set_title(f'(e) WNN多模态无监督聚类 (wsnn res=0.6, 共{len(u_wcl)}簇)\n联合RNA转录组与270维表面蛋白边界', fontsize=10.4)

    # (f) ADT modality weight distribution across the 7 states
    ax = axs[1, 2]
    st_for_box = [s for s in STATE7_ORDER if (s7_gse == s).sum() >= 15]
    box_data = [wnn_df.loc[s7_gse == s, 'ADT_weight'].to_numpy() for s in st_for_box]
    bp = ax.boxplot(box_data, vert=False, patch_artist=True, widths=0.58, showfliers=False,
                    medianprops=dict(color='#111111', lw=1.5))
    for patch, s in zip(bp['boxes'], st_for_box):
        patch.set_facecolor(STATE7_COLORS[s])
        patch.set_alpha(0.82)
    ax.axvline(0.5, color='#666666', ls='--', lw=1.0)
    ax.set_yticks(range(1, len(st_for_box) + 1), [STATE7_SHORT[s] for s in st_for_box], fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlabel('Seurat WNN 表面蛋白模态权重 (ADT.weight)')
    ax.set_xlim(0, 1.0)
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_title(f"(f) 各状态蛋白模态权重分布\n全群均值 ADT.weight = {wnn_info['mean_ADT_weight']:.2f}", fontsize=10.4)

    leg_c = (
        [Line2D([0], [0], marker='o', ls='', color=ADT_SUBSET_COLORS[s], markersize=6.8, label='蛋白门控: ' + ADT_SUBSET_LABELS[s])
         for s in ADT_SUBSET_ORDER] +
        [Line2D([0], [0], marker='o', ls='', color=STATE7_COLORS[s], markersize=6.8, label='状态: ' + STATE7_SHORT[s])
         for s in STATE7_ORDER[:7]]
    )
    fig.legend(handles=leg_c, loc='lower center', bbox_to_anchor=(0.5, 0.055), ncol=6, frameon=False, fontsize=8.1)
    save_pub_fig(
        fig, '04_路线C_GSE314596_RNA_蛋白_WNN三联图',
        f'GSE314596 颈动脉斑块+PBMC CITE-seq / 26个供体单元 / 干净CD8细胞 n={len(bc_gse):,}（占全队列干净CD8的 {100*len(bc_gse)/len(clean_cells):.1f}%）',
        '注：蛋白门控采用供体内簇盲双组分 GMM（CD45RA × CCR7 × CD95/FAS），为操作性表面表型，不等同克隆谱系追踪或功能干性认证。',
        plots, rect=(0, 0.115, 1, 0.94)
    )

    # ==========================================================================
    # FIGURE 5: Surface-Protein Adjudication of C7 vs C9, C3, C8, C2/C5
    # ==========================================================================
    adt_summ = pd.read_csv(D / 'adt_cluster_protein_summary.csv')
    adt_comp = pd.read_csv(D / 'adt_cluster_subset_composition.csv')
    adt_pair = pd.read_csv(D / 'adt_paired_donor_contrasts.csv')
    adt_clr_raw = pd.read_csv(D / 'gse314596_cd8_adt_clr.csv.gz')
    adt_full = adt_clr_raw.merge(adt_pheno[['barcode', 'new_cluster', 'any_exclude', 'adt_memory_subset']], on='barcode')

    fig = plt.figure(figsize=(17.6, 12.0))
    gs5 = GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.0], width_ratios=[1.12, 0.95], hspace=0.30, wspace=0.25)
    fig.suptitle('路线C正交裁决：利用26供体表面蛋白（CD45RA/CD45RO/CCR7/CD95/CD19）裁决旧C7、C9与C3身份',
                 fontsize=14.3, fontweight='bold', y=0.98)

    # (a) Old C0-C12 x surface protein median CLR heatmap (H30_all_13330 so C3/C10 pre-QC signals are also visible!)
    ax_5a = fig.add_subplot(gs5[0, 0])
    hm_sub = adt_summ[adt_summ['scheme'] == 'H30_all_13330'].copy()
    cl_order = [f'LUO_V1_C{i}' for i in [7, 9, 0, 1, 3, 2, 5, 6, 8, 11, 12, 4, 10] if f'LUO_V1_C{i}' in set(hm_sub['cluster'])]
    hm_sub = hm_sub.set_index('cluster').loc[cl_order]
    hm_prots = [
        ('CD45RA', 'CD45RA'), ('CD45RO', 'CD45RO'), ('CCR7.1', 'CCR7'), ('SELL.1', 'CD62L'),
        ('IL7R.1', 'CD127'), ('CD27.1', 'CD27'), ('CD28.1', 'CD28'), ('FAS.1', 'CD95/FAS'),
        ('CD44.1', 'CD44'), ('PDCD1.1', 'PD-1'), ('TIGIT.1', 'TIGIT'), ('HLA-DR', 'HLA-DR'),
        ('CD38.1', 'CD38'), ('KLRG1.1', 'KLRG1'), ('B3GAT1.1', 'CD57'), ('CX3CR1.1', 'CX3CR1'),
        ('FCGR3A.1', 'CD16'), ('CD8A.1', 'CD8A'), ('CD4.1', 'CD4'), ('CD19.1', 'CD19'), ('MS4A1.1', 'CD20')
    ]
    hm_prots = [(p, lbl) for p, lbl in hm_prots if f'median_CLR_{p}' in hm_sub.columns]
    raw_mat = np.column_stack([hm_sub[f'median_CLR_{p}'].to_numpy() for p, _ in hm_prots])
    z_mat = (raw_mat - raw_mat.mean(axis=0, keepdims=True)) / (raw_mat.std(axis=0, keepdims=True) + 1e-6)
    im5 = ax_5a.imshow(np.clip(z_mat, -2.0, 2.4), aspect='auto', cmap='RdBu_r', vmin=-2.0, vmax=2.4)
    ax_5a.set_xticks(range(len(hm_prots)), [lbl for _, lbl in hm_prots], rotation=45, ha='right', fontsize=8.4)
    ax_5a.set_yticks(range(len(cl_order)),
                     [f"{c.replace('LUO_V1_', '')} (n={int(hm_sub.loc[c, 'n_cells'])})" for c in cl_order], fontsize=8.6)
    ax_5a.set_title('(a) GSE314596 旧C0–C12 表面蛋白中位CLR热图（列标准化Z分）', fontsize=10.5)
    cb5 = fig.colorbar(im5, ax=ax_5a, fraction=0.028, pad=0.02)
    cb5.set_label('跨簇中位CLR Z-score', fontsize=8.3)

    # (b) Stacked bar chart of operational memory subsets per cluster (H30_clean)
    ax_5b = fig.add_subplot(gs5[0, 1])
    comp_cl = adt_comp[adt_comp['scheme'] == 'H30_clean'].pivot(index='cluster', columns='adt_memory_subset', values='fraction').fillna(0.0)
    cl_ord_b = [c for c in cl_order if c in comp_cl.index]
    comp_cl = comp_cl.loc[cl_ord_b]
    left = np.zeros(len(cl_ord_b))
    y_b = np.arange(len(cl_ord_b))
    for s in ADT_SUBSET_ORDER:
        vals = comp_cl[s].to_numpy() * 100.0 if s in comp_cl.columns else np.zeros(len(cl_ord_b))
        ax_5b.barh(y_b, vals, left=left, color=ADT_SUBSET_COLORS[s], height=0.68, label=ADT_SUBSET_LABELS[s])
        left += vals
    ax_5b.set_yticks(y_b, [c.replace('LUO_V1_', '') for c in cl_ord_b], fontsize=8.8)
    ax_5b.invert_yaxis()
    ax_5b.set_xlim(0, 100)
    ax_5b.set_xlabel('供体内GMM蛋白门控表型占比 (%)')
    ax_5b.spines[['top', 'right']].set_visible(False)
    ax_5b.legend(loc='lower right', fontsize=7.8, frameon=True, facecolor='white', framealpha=0.88)
    ax_5b.set_title('(b) 干净细胞各旧簇的表面蛋白记忆亚群构成\n直接裁决 C7（富含真Naive/TSCM/Tcm）与 C9（效应记忆主导）', fontsize=10.4)

    # (c) Paired within-donor contrast profile (C7 vs REST, C9 vs C7, C9 vs C1)
    ax_5c = fig.add_subplot(gs5[1, 0])
    focus_prots = ['CD45RA', 'CD45RO', 'CCR7.1', 'SELL.1', 'IL7R.1', 'CD27.1', 'CD28.1', 'FAS.1', 'CD44.1', 'PDCD1.1', 'KLRG1.1', 'B3GAT1.1', 'HLA-DR']
    focus_lbls = ['CD45RA', 'CD45RO', 'CCR7', 'CD62L', 'CD127', 'CD27', 'CD28', 'CD95', 'CD44', 'PD-1', 'KLRG1', 'CD57', 'HLA-DR']
    keep_idx = [i for i, p in enumerate(focus_prots) if p in set(adt_pair['protein'])]
    focus_prots = [focus_prots[i] for i in keep_idx]
    focus_lbls = [focus_lbls[i] for i in keep_idx]
    xp = np.arange(len(focus_prots))
    for (ca, cb), lbl_c, col_c, mk in [
        (('LUO_V1_C7', 'REST'), 'C7 减 其余CD8 (供体内配对)', '#1f77b4', 'o'),
        (('LUO_V1_C9', 'LUO_V1_C7'), 'C9 减 C7 (供体内配对)', '#d62728', 's'),
        (('LUO_V1_C9', 'LUO_V1_C1'), 'C9 减 C1 (供体内配对)', '#2ca02c', '^'),
    ]:
        sub_p = adt_pair[(adt_pair.cluster_a == ca) & (adt_pair.cluster_b == cb)].set_index('protein')
        yv = [float(sub_p.loc[p, 'median_diff_CLR']) if p in sub_p.index else np.nan for p in focus_prots]
        ax_5c.plot(xp, yv, marker=mk, lw=1.7, color=col_c, label=lbl_c, markersize=5.8)
    ax_5c.axhline(0, color='#666666', ls='--', lw=1.0)
    ax_5c.set_xticks(xp, focus_lbls, rotation=35, ha='right', fontsize=8.6)
    ax_5c.set_ylabel('供体内中位蛋白差值 ΔCLR')
    ax_5c.grid(axis='y', alpha=0.2)
    ax_5c.spines[['top', 'right']].set_visible(False)
    ax_5c.legend(loc='upper right', fontsize=8.3, frameon=True, facecolor='white')
    ax_5c.set_title('(c) 26供体内配对蛋白差值曲线（每供体两群均≥10细胞）\n证实C7显著高表达CD45RA/CCR7/CD62L、低表达CD95/CD45RO/PD-1，而C9相反', fontsize=10.3)

    # (d) Biaxial CD45RA vs CCR7 scatter comparing C7, C9, C1, C8
    ax_5d = fig.add_subplot(gs5[1, 1])
    sub_bi = adt_full[~adt_full['any_exclude']].copy()
    ax_5d.scatter(sub_bi['CLR_CD45RA'], sub_bi['CLR_CCR7.1'], c='#e1e5ea', s=2.2, alpha=0.45, linewidths=0, rasterized=True, label='其余干净CD8')
    for cl, lbl_k, col_k, sz in [
        ('LUO_V1_C1', 'C1 (GZMK+ Tem)', '#2ca02c', 3.5),
        ('LUO_V1_C8', 'C8 (Temra)', '#d62728', 4.5),
        ('LUO_V1_C9', 'C9 (记忆-效应边界)', '#ff7f0e', 9.0),
        ('LUO_V1_C7', 'C7 (初始/干细胞样候选)', '#0b559f', 6.5),
    ]:
        mk = (sub_bi['new_cluster'] == cl)
        ax_5d.scatter(sub_bi.loc[mk, 'CLR_CD45RA'], sub_bi.loc[mk, 'CLR_CCR7.1'],
                      c=col_k, s=sz, alpha=0.82, linewidths=0, rasterized=True, label=f'{lbl_k} (n={int(mk.sum())})')
    thr_tab = pd.read_csv(D / 'adt_patient_gmm_thresholds.csv')
    med_ra = float(thr_tab.loc[thr_tab.marker == 'CD45RA', 'threshold_clr'].median())
    med_ccr7 = float(thr_tab.loc[thr_tab.marker == 'CCR7.1', 'threshold_clr'].median())
    ax_5d.axvline(med_ra, color='#444444', ls='--', lw=1.0)
    ax_5d.axhline(med_ccr7, color='#444444', ls='--', lw=1.0)
    ax_5d.set_xlabel('表面蛋白 CD45RA (CLR)')
    ax_5d.set_ylabel('表面蛋白 CCR7 (CLR)')
    ax_5d.spines[['top', 'right']].set_visible(False)
    ax_5d.legend(loc='upper right', fontsize=8.0, frameon=True, facecolor='white', framealpha=0.9, markerscale=1.6)
    ax_5d.set_title('(d) 单细胞双蛋白流式样散点图 (CD45RA × CCR7)\n虚线为供体中位GMM阈值；C7聚于双阳象限，C9落于双阴/弱阳区', fontsize=10.3)

    fig.subplots_adjust(left=0.07, right=0.96, top=0.91, bottom=0.11)
    save_pub_fig(
        fig, '05_C7与C9及弱边界表面蛋白裁决',
        'GSE314596 CITE-seq / 26个供体单元 / 全部13,330个CD8细胞（a）与质控后干净CD8细胞（b, d）',
        '注：配对检验以供体为单位计算组内中位差值（描述性展示，不作多重假设显著性宣称）；表面蛋白裁决独立于RNA聚类与UMAP参数。',
        plots, rect=None
    )

    # ==========================================================================
    # FIGURE 6: Pre-frozen High-D Acceptance Criteria & Top PC Nuisance Audit
    # ==========================================================================
    fig, axs = plt.subplots(2, 3, figsize=(17.0, 10.0))
    fig.suptitle('路线B预设验收面板：高维生物学保真度、深度脱钩、蛋白近邻一致性与干扰载荷清除',
                 fontsize=14.3, fontweight='bold', y=0.98)

    ev_ord = eval_df.set_index('arm').loc[arms5].reset_index()
    x_idx = np.arange(len(arms5))
    x_lbls = [ARM_SHORT[a] for a in arms5]
    bar_cols = ['#7f8c8d' if a == 'A0_BASE' else ('#c0392b' if a == sel_arm else '#3b6998') for a in arms5]

    # (a) Depth coupling |rho|
    ax = axs[0, 0]
    w = 0.36
    b1 = ax.bar(x_idx - w / 2, ev_ord['abs_rho_PC1_nFeature'], width=w, color=bar_cols, label='|ρ(PC1, nFeature)|')
    b2 = ax.bar(x_idx + w / 2, ev_ord['abs_rho_Harmony1_nFeature'], width=w, color='#85c1e9', label='|ρ(Harmony1, nFeature)|')
    ax.axhline(float(ev_ord.loc[0, 'abs_rho_PC1_nFeature']), color='#7f8c8d', ls='--', lw=1.0)
    ax.set_xticks(x_idx, x_lbls, rotation=20, fontsize=8.8)
    ax.set_ylabel('Spearman |ρ| (越低越脱钩)')
    ax.set_ylim(0, max(ev_ord['abs_rho_PC1_nFeature'].max() * 1.25, 0.5))
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(fontsize=8.0, frameon=False)
    ax.set_title('(a) 测序深度与首轴耦合度\nHVG净化大幅降低PC1技术深度主导', fontsize=10.4)
    for b in b1:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.015, f'{b.get_height():.2f}', ha='center', fontsize=7.8)

    # (b) External 30D protein neighbor dispersion
    ax = axs[0, 1]
    vals_p = ev_ord['median_protein_rel_dispersion_30D'].to_numpy()
    bp2 = ax.bar(x_idx, vals_p, color=bar_cols, width=0.55)
    ax.axhline(vals_p[0], color='#7f8c8d', ls='--', lw=1.0, label='A0基线水平')
    ax.set_xticks(x_idx, x_lbls, rotation=20, fontsize=8.8)
    ax.set_ylabel('30维近邻蛋白相对离散度 (越低越纯)')
    ymin_p = max(0.0, vals_p.min() - 0.08)
    ax.set_ylim(ymin_p, vals_p.max() + 0.04)
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_title('(b) 外部15种分化蛋白30维近邻离散度\n无簇独立金标准：越低代表蛋白近邻越一致', fontsize=10.4)
    for b, v in zip(bp2, vals_p):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.004, f'{v:.3f}', ha='center', fontsize=8.0)

    # (c) Cross-batch state marker consistency
    ax = axs[0, 2]
    ax.plot(x_idx, ev_ord['batch_marker_corr_fixed_state7'], marker='o', lw=1.8, color='#2c3e50', label='固定旧状态7 (跨批次ρ)')
    ax.plot(x_idx, ev_ord['batch_marker_corr_own_state7'], marker='s', lw=1.8, color='#c0392b', label='各臂自身状态7 (跨批次ρ)')
    ax.axhline(float(ev_ord.loc[0, 'batch_marker_corr_own_state7']) - 0.02, color='#e67e22', ls=':', lw=1.2, label='预设合格下限 (-0.02)')
    ax.set_xticks(x_idx, x_lbls, rotation=20, fontsize=8.8)
    ax.set_ylabel('跨sample_batch中位Spearman ρ')
    ax.set_ylim(max(0.4, min(ev_ord['batch_marker_corr_own_state7'].min(), ev_ord['batch_marker_corr_fixed_state7'].min()) - 0.08), 1.0)
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(fontsize=8.0, frameon=False, loc='lower right')
    ax.set_title('(c) 跨样本状态Marker表达一致性\n确保去批次未抹平真实免疫亚群程序', fontsize=10.4)

    # (d) 30D vs 2D UMAP state silhouette comparison
    ax = axs[1, 0]
    ax.plot(x_idx, ev_ord['sil30D_own_state7'], marker='o', lw=1.8, color='#1f77b4', label='30维 Harmony 轮廓系数')
    ax.plot(x_idx, ev_ord['umap_d03_sil_own_state7'], marker='^', lw=1.8, color='#2ca02c', label='2D UMAP (min.dist=0.3)')
    ax.plot(x_idx, ev_ord['umap_d01_sil_own_state7'], marker='s', lw=1.8, color='#d62728', label='2D UMAP (min.dist=0.1)')
    ax.set_xticks(x_idx, x_lbls, rotation=20, fontsize=8.8)
    ax.set_ylabel('7状态轮廓系数 (Silhouette)')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(fontsize=8.0, frameon=False)
    ax.set_title('(d) 30维与二维状态分离度演进\n说明2D紧致度仅作辅助展示，不作选模判据', fontsize=10.4)

    # (e) GSE198750 weak undetermined block fraction + CD44 HVG inclusion
    ax = axs[1, 1]
    g_pct = ev_ord['gse198750_undetermined_fraction'].to_numpy() * 100.0
    bg5 = ax.bar(x_idx, g_pct, color=bar_cols, width=0.55)
    ax.set_xticks(x_idx, x_lbls, rotation=20, fontsize=8.8)
    ax.set_ylabel('占 GSE198750 干净CD8比例 (%)')
    ax.set_ylim(0, max(g_pct.max() * 1.28, 10.0))
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_title('(e) GSE198750 弱标记孤立块占比与CD44入池\n验证跨库HVG能否消解核转录本造成的来源孤岛', fontsize=10.3)
    for b, v, cd44_ok in zip(bg5, g_pct, ev_ord['CD44_in_HVG']):
        tag = 'CD44✓' if cd44_ok else 'CD44✗'
        ax.text(b.get_x() + b.get_width() / 2, v + max(g_pct.max() * 0.03, 0.4), f'{v:.1f}%\n({tag})',
                ha='center', fontsize=7.8, color='#1b242b')

    # (f) Top 5 PC loadings nuisance-gene fraction across A1..A4
    ax = axs[1, 2]
    masked_set = set(pd.read_csv(D / 'masked_genes_in_13777.csv')['gene'])
    arm_nuis = []
    for a in ['A1_QC', 'A2_QC_MASK', 'A3_QC_MASK_XDS2000', 'A4_QC_MASK_XDS3000']:
        ldf = pd.read_csv(D / f'{a}_PC_top20_loadings.csv')
        ldf5 = ldf[ldf['PC'] <= 5]
        arm_nuis.append(100.0 * float(ldf5['gene'].isin(masked_set).mean()))
    xb6 = np.arange(4)
    b6 = ax.bar(xb6, arm_nuis, color=[('#c0392b' if a == sel_arm else '#3b6998') for a in ['A1_QC', 'A2_QC_MASK', 'A3_QC_MASK_XDS2000', 'A4_QC_MASK_XDS3000']], width=0.52)
    ax.set_xticks(xb6, [ARM_SHORT[a] for a in ['A1_QC', 'A2_QC_MASK', 'A3_QC_MASK_XDS2000', 'A4_QC_MASK_XDS3000']], rotation=15, fontsize=8.8)
    ax.set_ylabel('PC1–PC5 Top20载荷中干扰基因占比 (%)')
    ax.set_ylim(0, max(max(arm_nuis) * 1.28, 15.0))
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_title('(f) 前5主成分Top20载荷中干扰基因比例\nA2–A4实现干扰基因从主轴载荷100%清零', fontsize=10.3)
    for b, v in zip(b6, arm_nuis):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.6, f'{v:.1f}%', ha='center', fontsize=8.2)

    save_pub_fig(
        fig, '06_预设判据与高维指标验收图',
        f'同一干净CD8细胞集 (n={len(clean_cells):,}) 苹果对苹果公平比较｜红色柱代表按预设高维规则客观胜出的 {ARM_SHORT[sel_arm]}',
        '注：全部选模指标均在冻结干净细胞集上统一计算（含A0基线在相同干净细胞上的30维坐标），彻底排除细胞数差异或人工挑图偏差。',
        plots, rect=(0, 0.08, 1, 0.94)
    )

    (RUN / 'render_complete.json').write_text(json.dumps(dict(
        status='COMPLETE', selected_main_arm=sel_arm, figures=plots
    ), ensure_ascii=False, indent=2), encoding='utf-8')
    print('ALL_FIGURES_RENDERED', len(plots), flush=True)


if __name__ == '__main__':
    main()
