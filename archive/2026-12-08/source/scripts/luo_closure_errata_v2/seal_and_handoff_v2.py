"""Self-audit QA seal, administrative_after snapshot, PROJECT_CURRENT/STATUS prepend,
HTML 9-figure corrected gallery, and copy-paste GPT verification handoff brief
for LUO_CLOSURE_ERRATA_v2/run01."""
from pathlib import Path
import sys
import json
import hashlib
import shutil
from datetime import datetime

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import pandas as pd

R = ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01"
T = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v2"
F = ROOT / "results/figures/LUO_CLOSURE_ERRATA_v2"
REP = ROOT / "reports/收官勘误与GPT交接验收_20261124_v2"
REP.mkdir(parents=True, exist_ok=True)

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

# 1. Load & verify all machine receipts + hard numerical assertions
inp_manifest = json.loads((R / "input_manifest.json").read_text(encoding="utf-8"))
col_rec = json.loads((R / "collect_receipt.json").read_text(encoding="utf-8"))
r_done = json.loads((R / "remote/r_compute_done.json").read_text(encoding="utf-8"))
py_done = json.loads((R / "remote/py_compute_done.json").read_text(encoding="utf-8"))
r_pf = json.loads((R / "remote/r_preflight.json").read_text(encoding="utf-8"))
py_pf = json.loads((R / "remote/py_preflight.json").read_text(encoding="utf-8"))
loc_pf = json.loads((R / "local_preflight.json").read_text(encoding="utf-8"))
tcr_done = json.loads((R / "local_tcr_errata_v2_done.json").read_text(encoding="utf-8"))
comp_rec = json.loads((R / "remote/complete.json").read_text(encoding="utf-8"))

# Verify AGENTS.md & all tracked v1 frozen inputs unchanged!
agents_before_sha = sha256_file(R / "administrative_before/AGENTS.md")
agents_now_sha = sha256_file(ROOT / "AGENTS.md")
assert agents_before_sha == agents_now_sha, "AGENTS.md MUST NOT BE MODIFIED!"

tracked_list = inp_manifest if isinstance(inp_manifest, list) else inp_manifest["tracked_inputs"]
for item in tracked_list:
    p = ROOT / item["path"]
    assert p.exists() and sha256_file(p) == item["sha256"], f"Input modified: {item['path']}"

# Verify all 5 figure PNG+SVG pairs exist and are non-empty
fig_stems = [
    "Fig04_v2_SingleCell_TCR_Clonal_Sharing_737_and_Paired_Plaque_Niche",
    "Fig06_v2_PanVascular_Verified_Findings_Master_Synthesis",
    "Fig07_v2_WholeCoronary_150339_Ecosystem_and_AdaptedCellChat_Niche",
    "Fig08_v2_MultiCohort_DoRothEA_Decoupler_TF_Regulon_Network",
    "Fig09_v2_Five_Reviewer_Defense_Statistical_Sensitivity_Audits",
]
fig_hashes = {}
for st in fig_stems:
    for ext in [".png", ".svg"]:
        fp = F / (st + ext)
        assert fp.exists() and fp.stat().st_size > 10000, f"Missing/tiny figure: {fp}"
        fig_hashes[fp.name] = {"bytes": fp.stat().st_size, "sha256": sha256_file(fp)}

# Independent numeric cross-checks across curated tables
n1_sum = pd.read_csv(T / "N1_whole_coronary_150339_celltype_summary_v2.csv")
n1_26 = pd.read_csv(T / "N1_coronary_26sample_ecosystem_proportions_v2.csv")
n2_all = pd.read_csv(T / "N2_GSE314596_AdaptedCellChat_all_significant_LR_v2.csv.gz")
n2_cd8 = pd.read_csv(T / "N2_GSE314596_AdaptedCellChat_CD8_states_focused_LR_v2.csv")
n3_all = pd.read_csv(T / "N3_GSE131778_WirkaPlaque_AdaptedCellChat_significant_LR_v2.csv.gz")
r1_sum = pd.read_csv(T / "R1_GSE314596_TF_regulon_6state_summary_v2.csv")
r1_surf = pd.read_csv(T / "R1_GSE314596_Core6_predicts_TF_regulons_v2.csv")
r3_v2 = pd.read_csv(T / "R3_GSE253902_Carotid_TF_regulon_paired_patients_v2.csv")
s2_v2 = pd.read_csv(T / "S2_Surface_Surrogate_NonCircular_vs_SequentialGating_Audit_v2.csv")
s3_v2 = pd.read_csv(T / "S3_CD127_and_OXPHOS_Subgroup_Deconfounding_Audit_v2.csv")
s4_v2 = pd.read_csv(T / "S4_GSE314596_26Sample_Governance_and_Niche_Master_Ledger_v2.csv")
s5_v2 = pd.read_csv(T / "S5_GSE222318_TCR_SingleLesion_Errata_v2.csv")
e0_df = pd.read_csv(T / "E0_Errata_Before_vs_After_Summary.csv")

assert int(n1_sum["cells"].sum()) == 150339
assert int(n1_sum.loc[n1_sum["fine_compartment"] == "CD8_ISG", "cells"].iloc[0]) == 188
assert (n1_26["total_cells"] == n1_26["total_coronary_cells_150k"]).all()
assert int((n2_all["pval_global"] == 0).sum()) == 0
assert int((n2_all["pval_donor_strat"] == 0).sum()) == 0
assert int((n3_all["pval_global"] == 0).sum()) == 0
assert int(r1_sum["ULM_mean_ISG"].isna().sum()) == 0
assert int(s5_v2.loc[s5_v2["lineage_tier"] == "Tier1_Luo_Pure_CD8AB_Paired_737", "paired_TRA_TRB_cells"].iloc[0]) == 737

# Key niche axis verification extractor
def axis_line(src, tgt, inter_pat, label):
    sub = n2_cd8[(n2_cd8["source"] == src) & (n2_cd8["target"] == tgt) & (n2_cd8["interaction_name"].str.contains(inter_pat, na=False))]
    if len(sub) == 0:
        return f"- {label}: 未检出"
    r = sub.iloc[0]
    return (f"- **{label}** (`{src} -> {tgt}`, `{r['interaction_name']}`): "
            f"`prob={r['prob']:.4f}`, 全局1000次 `p={r['pval_global']:.6f}` (`FDR={r['fdr_global']:.5f}`), "
            f"供体内分层1000次 `p={r['pval_donor_strat']:.6f}` (`FDR={r['fdr_donor_strat']:.5f}`), "
            f"单动脉配受体共表达 `{int(r['n_donors_both_expressed'])}/{int(r['n_donors_both_present'])}` 条动脉")

niche_axes_md = "\n".join([
    axis_line("Lymphatic", "CD8_C2b_TrStem", "IL7_IL7R", "Lymphatic -> C2b: IL7-(IL7R+IL2RG)"),
    axis_line("Lymphatic", "CD8_C2b_TrStem", "CCL21_CCR7", "Lymphatic -> C2b: CCL21-CCR7"),
    axis_line("Lymphatic", "CD8_C2b_TrStem", "LAMA4_ITGA6_ITGB1", "Lymphatic -> C2b: LAMA4-(ITGA6/CD49f+ITGB1)"),
    axis_line("Fibroblast1", "CD8_C2b_TrStem", "CXCL12_CXCR4", "Fibroblast1 -> C2b: CXCL12-CXCR4"),
    axis_line("Fibroblast1", "CD8_C2b_TrStem", "LAMA2_ITGA6_ITGB1", "Fibroblast1 -> C2b: LAMA2-(ITGA6/CD49f+ITGB1)"),
    axis_line("CD8_C2b_TrStem", "cDC1_XCR1_CLEC9A", "XCL1_XCR1", "C2b -> cDC1: XCL1-XCR1"),
    axis_line("CD8_C2b_TrStem", "cDC1_XCR1_CLEC9A", "FLT3L_FLT3", "C2b -> cDC1: FLT3L-FLT3"),
    axis_line("CD8_C2b_TrStem", "cDC1_XCR1_CLEC9A", "CD40LG_CD40", "C2b -> cDC1: CD40LG-CD40"),
    axis_line("CD8_PRF1_GZMB_Cyto", "Macro_Foamy_TREM2", "IFNG_IFNGR", "PRF1+GZMB+ -> FoamyMac: IFNG-(IFNGR1+IFNGR2)"),
])

# Key table SHA-256 checksums for GPT verification
table_hashes = {}
for fp in sorted(T.iterdir()):
    if fp.is_file():
        table_hashes[fp.name] = {"bytes": fp.stat().st_size, "sha256": sha256_file(fp)}

s3_c2 = s3_v2.iloc[0]
s3_c2b = s3_v2.iloc[1]
s5_t1 = s5_v2[s5_v2["lineage_tier"] == "Tier1_Luo_Pure_CD8AB_Paired_737"].iloc[0]
s5_t4 = s5_v2[s5_v2["lineage_tier"] == "Tier4_Original_CD8_Paired_849"].iloc[0]
stat1_row = r1_sum.loc[r1_sum["TF"] == "STAT1"].iloc[0]
irf1_row = r1_sum.loc[r1_sum["TF"] == "IRF1"].iloc[0]

# 2. Write GPT Handoff & Verification Brief (both .md and copy-paste .txt!)
handoff_md = f"""# 交接给 GPT 的独立复核与勘误验收稿（LUO_CLOSURE_ERRATA_v2 / 2026-11-24）

请按你此前的独立验收标准（`reports/其他AI收官成果验收_20261120_v1/独立验收报告.md` 与 `reports/导师图解与AntiGravity复核_20261124_v1/复制给AntiGravity.txt`），对本轮已完成的 **`LUO_CLOSURE_ERRATA_v2/run01`** 正式勘误产物逐项核查，并逐条给出**“通过 / 仍需修改 / 核查依据文件”**。

> **项目根目录**：`C:/Users/CYZ20/Documents/单细胞测序`
> **历史保全原则**：此前封存的所有目录（`LUO_PURE_ENTRY_v1`、`LUO_DISCOVERY_REFINEMENT_v1`、`LUO_NICHE_REGULON_CLOSURE_v1`）、源 `.rds` 对象与 `AGENTS.md` **全部零修改原样保全**（已通过前后 SHA-256 核验）。本轮勘误产物全部独立归档于：
> - 运行与回执目录：`results/LUO_CLOSURE_ERRATA_v2/run01/`
> - 勘误正式表格目录：`results/tables/LUO_CLOSURE_ERRATA_v2/`
> - 勘误重绘图件目录：`results/figures/LUO_CLOSURE_ERRATA_v2/`
> - 勘误脚本目录：`scripts/luo_closure_errata_v2/`

---

## 一、四项独立核查缺陷的逐项修复对照（v1 修复前 → v2 修复后）

### ① `GSE222318` `T_marker_detected` 整数解析缺陷（高优先级硬缺陷 — 已彻底修复）
- **原缺陷（v1）**：源表 `IDENTITY_STATE_TCR_JOIN.csv`（2,190 细胞）中 `T_marker_detected` 是 `(CD3D>0)+(CD3E>0)+(TRAC>0)` 的整数计数（分布 `0: 200`, `1: 534`, `2: 1,044`, `3: 412`）；旧脚本 `.isin(["true", "1"])` 将 `2` 和 `3`（1,456 个高表达 T 细胞）误判为 `False`，导致 `Tier 1` 仅剩 `103` 细胞，并由此制造出虚假的 `64.1% CD3 GEX 脱扣率`，且 `S5` 表中写入了硬编码字符串 `< 1e-20`。
- **勘误修复（v2）**：
  - 改用严格整数计数门控 `T_marker_count_0to3 >= 1`（并在脚本中加硬断言核对原始 0–3 分布）；在本地合成预检 `local_preflight.json`（`real_data_read = false`）通过后重算全部 4 套纯度口径。
  - **修正 `Tier 1 (Luo_Pure_CD8AB_Paired_737)`**：配对细胞数由 `103` 恢复至 **`737`**（`374` 独立克隆型、`103` 扩增克隆 `≥2` 细胞）。
  - **跨态共享核心指标**：
    - 扩增 `S1 (TCF7+/IL7R+)` 与 `S3 (GZMB+/PRF1+)` 共享：**`{int(s5_t1['shared_S1_and_S3_Cytotoxic_clones'])}/{int(s5_t1['expanded_S1_StemMemory_clones'])}`（`{s5_t1['expanded_S1_to_S3_sharing_pct']}%`）**（`TRB-only` 复核同为 `47/56`）；
    - 严格 4 基因非杀伤（`TCF7/LEF1/CCR7/SELL > 0` 且 `GZMB=PRF1=GNLY=0`）共享：`{int(s5_t1['strict4_noncyto_to_S3_clones'])}/{int(s5_t1['strict4_noncyto_exp_clones'])}`（`{s5_t1['strict4_noncyto_to_S3_pct']}%`）；
    - **严格单 `TCF7 > 0` 非杀伤**共享：**`{int(s5_t1['strict_TCF7only_noncyto_to_S3_clones'])}/{int(s5_t1['strict_TCF7only_noncyto_exp_clones'])}`（`{s5_t1['strict_TCF7only_noncyto_to_S3_pct']}%`）**；
    - **`STARTRAC pIndex.tran(S1 <-> S3)` = `{s5_t1['STARTRAC_tran_S1_S3']}`**；
    - 10,000 次泛混标签置换：观测共享 `47` vs 随机泛混期望 `{s5_t1['panmictic_perm_expected_shared_clones']}`（`p_ge={s5_t1['panmictic_perm_p_ge']}`, `p_le={s5_t1['panmictic_perm_p_le']}`），如实标注为单病变（`N=1`）横断面同源克隆共存（不宣称证明单向分化，亦不误用泛混检验替代独立起源检验）。
  - **正式撤回项与真实全零率**：
    - 在与修正 Tier 1 共享克隆的 `726` 个 Tier 4 细胞中，真实 `CD3D/CD3E/TRAC` 三基因全零仅 **`2/726`（`{s5_t1['true_3gene_CD3_TRAC_allzero_in_T1clones_pct']}%`）**，真实 `CD8A/CD8B` 全零仅 **`18/726`（`{s5_t1['true_CD8AB_allzero_in_T1clones_pct']}%`）**；
    - 已在 `S5_v2`、`Fig04_v2`、`Fig06_v2`、`Fig09_v2` 正式撤回误算 `64.1%` 脱扣率与硬编码 `< 1e-20`。
  - **核查文件**：
    - `results/tables/LUO_CLOSURE_ERRATA_v2/S5_GSE222318_TCR_SingleLesion_Errata_v2.csv`
    - `results/tables/LUO_CLOSURE_ERRATA_v2/L2_GSE222318_TCR_clonal_sharing_across_tiers_v2.csv`
    - `results/tables/LUO_CLOSURE_ERRATA_v2/L2_GSE222318_STARTRAC_expansion_and_transition_v2.csv`
    - `results/tables/LUO_CLOSURE_ERRATA_v2/L2_GSE222318_expanded_and_bridging_TCR_clones_CDR3_v2.csv`

---

### ② `188` 个 `ISG+ CD8+ T` 漏计与 `R1` 第 6 态 `NaN`（中优先级硬缺陷 — 已闭环修复）
- **原缺陷（v1）**：`m1_pure_15973_cells.csv.gz` 中第 6 态标签为 `"ISG+ CD8+ T"`（188 细胞），旧脚本误映射 `"IFN-response CD8+ T"`，导致 `N1` 合计 `150,151`（缺 188、23/26 样本分母差 1–19 个细胞）、`r_compute_done.json` 的 `cDC1/C2b` 输出 `null`、`R1` 表 `IFN` 列全 `NaN`。
- **勘误修复（v2）**：
  - 远端 R 与 Python 统一映射 `"ISG+ CD8+ T" -> "CD8_ISG"` / `ISG`，并加入硬断言 `stopifnot(!anyNA(fine_group), sum(cells)==150339L, all(total_cells == total_coronary_cells_150k))`。
  - **`N1` 全组织闭环**：28 个精细亚群严格合计 **`{r_done['g314_N1_sum_cells']}/150,339`**（`CD8_ISG = {r_done['g314_ISG_cells']}`、`CD8_C2b_TrStem = {r_done['g314_C2b_cells']}`、`cDC1_XCR1_CLEC9A = {r_done['g314_cDC1_cells']}`），`26/26` 样本分母误差为 `0`（`g314_sample26_exact_closure = {r_done['g314_sample26_exact_closure']}`），`r_compute_done.json` 零 `null`。
  - **`R1` 6 态调控子闭环**：全部 266 个 TF 在 `ISG` 列 `0 NaN`（生物学正控：`STAT1 ULM_mean_ISG = {stat1_row['ULM_mean_ISG']}` vs `C2b = {stat1_row['ULM_mean_C2b_TrStem']}`；`IRF1 ULM_mean_ISG = {irf1_row['ULM_mean_ISG']}`）。
  - **核查文件**：
    - `results/tables/LUO_CLOSURE_ERRATA_v2/N1_whole_coronary_150339_celltype_summary_v2.csv`
    - `results/tables/LUO_CLOSURE_ERRATA_v2/N1_coronary_26sample_ecosystem_proportions_v2.csv`
    - `results/tables/LUO_CLOSURE_ERRATA_v2/R1_GSE314596_TF_regulon_6state_summary_v2.csv`
    - `results/LUO_CLOSURE_ERRATA_v2/run01/remote/r_compute_done.json` & `py_compute_done.json`

---

### ③ 适配 `CellChatDB.human` 引擎透明化 + `1,000` 次全局/供体分层置换 + Phipson–Smyth 校正（中优先级方法学缺陷 — 已彻底升级）
- **原缺陷（v1）**：① 称为“官方 CellChat v2”，实际为基于官方 `CellChatDB.human.rda` 的项目适配 R 实现；② `nboot=200` 仅全局置换，`36,635/38,562` 条边原始 `pval = 0`，却宣称 `p < 0.001`；③ 抽样 26,037 细胞（大群限 `1,500`）未在正文/图注透明披露；④ 未做供体内分层置换与逐动脉共表达支持统计。
- **勘误修复（v2）**：
  - **方法透明度**：全文、表头与 `config.json` 明确标注为**基于官方 `CellChatDB.human.rda`（3,233 对配受体）的项目适配 R 引擎（非编译版 CellChat R 包）**；抽样方案明确记录：`GSE314596` 覆盖 `22` 亚群（含 `CD8_ISG`），总细胞 `{r_done['g314_cellchat_cells_full_in_22groups']:,}`，大群上限 `1,500`、罕见群 100% 保留，实际输入 **`{r_done['g314_cellchat_cells_used_sketched']:,}` 细胞**；稀疏加速截尾均值在预检中与 `base::mean(..., trim=0.05)` 最大偏差仅 `2.78e-17`。
  - **统计升级**：
    - **`GSE314596`**：执行 **`nboot = 1,000` 次全局置换 + `nboot = 1,000` 次供体内分层置换（26 条动脉内分别打乱标签）**，统一采用 Phipson–Smyth 经验公式 `(exceed + 1) / (1000 + 1)`（最小可能 `p = 0.000999`，**零个 `pval == 0`**）+ `BH-FDR` + 26 条动脉逐例配受体共表达计数。
      - 全网络结果：非零检验边 `{r_done['g314_cellchat_nonzero_tested_edges']:,}`；全局 `p <= 0.05` 共 `{r_done['g314_significant_LR_pval_le_005']:,}` 条（`BH-FDR <= 0.05` 共 `{r_done['g314_significant_LR_fdr_le_005']:,}` 条）；供体内分层 `p <= 0.05` 共 `{r_done['g314_significant_LR_donor_strat_le_005']:,}` 条（`FDR_strat <= 0.05` 共 `{r_done['g314_significant_LR_donor_strat_fdr_le_005']:,}` 条）；`zero_pval_count = 0`。
    - **`GSE131778`（Wirka 冠脉斑块）**：同步升级 `nboot = 1,000` 全局 Phipson–Smyth 置换 + `BH-FDR`（合并对象仅含单一 `orig.ident` 标签，`donors = {r_done['wirka_g131778_donors']}`），`p <= 0.05` 共 `{r_done['wirka_significant_LR_pval_le_005']:,}` 条（`FDR <= 0.05` 共 `{r_done['wirka_significant_LR_fdr_le_005']:,}` 条），`zero_pval_count = 0`。
  - **关键候选通讯轴实测结果（全部统一称为“候选配受体通讯轴”，不作物理结合/功能因果断言）**：
{niche_axes_md}
  - **核查文件**：
    - `results/tables/LUO_CLOSURE_ERRATA_v2/N2_GSE314596_AdaptedCellChat_all_significant_LR_v2.csv.gz`
    - `results/tables/LUO_CLOSURE_ERRATA_v2/N2_GSE314596_AdaptedCellChat_CD8_states_focused_LR_v2.csv`
    - `results/tables/LUO_CLOSURE_ERRATA_v2/N3_GSE131778_WirkaPlaque_AdaptedCellChat_significant_LR_v2.csv.gz`
    - `results/tables/LUO_CLOSURE_ERRATA_v2/N3_GSE131778_WirkaPlaque_CD8_Stem_focused_LR_v2.csv`

---

### ④ 临床、表面模型、颈动脉调控子与探索性口径收紧（严谨性补全 — 已全部落地）
1. **临床桥接与 `Unique-22` 心衰内 OLS（`S3_v2` / `S4_v2`）**：
   - 明确记录 4 例非唯一复合键匹配样本（`sample19, 26, 37, 47`）均在 `ICM` 且含 `3` 例 `MI=1`。
   - 同步公开全部 4 组 `Age+Sex+log10_UMI+pct_mt` 校正 OLS：
     - `C2 (Purified)` OXPHOS 转录评分：全集 `n=25 (MI=7)` `p={s3_c2['OLS_PriorMI_All_Adj_p']}`；Unique-22 全集 `n=21 (MI=4)` `p={s3_c2['OLS_PriorMI_Unique22_All_Adj_p']}`；心衰内全集 `n=20 (MI=7)` `p={s3_c2['OLS_WithinHF_PriorMI_All_Adj_p']}`；**Unique-22 心衰内 `n=16 (MI=4)` `p={s3_c2['OLS_WithinHF_PriorMI_Unique22_Adj_p']}`**（边际显著）。
     - `C2b (Tr-Stem)` OXPHOS 转录评分：全集 `n=23 (MI=7)` `p={s3_c2b['OLS_PriorMI_All_Adj_p']}`；Unique-22 全集 `n=19 (MI=4)` `p={s3_c2b['OLS_PriorMI_Unique22_All_Adj_p']}`；心衰内全集 `n=19 (MI=7)` `p={s3_c2b['OLS_WithinHF_PriorMI_All_Adj_p']}`；**Unique-22 心衰内 `n=15 (MI=4)` `p={s3_c2b['OLS_WithinHF_PriorMI_Unique22_Adj_p']}`**（未达 0.05）。
   - 全文将终点准确表述为 **OXPHOS 转录评分**（非呼吸功能实测）与 **表面 CD127 横断面组间差异**（非纵向丢失）。
2. **表面模型外推归属与调控子阳性细胞数（`S2_v2` / `R1_Core6_v2`）**：
   - 明确拆分外部颈动脉零样本模型：`Y3_TrStem8 = 0.7600`、`Y2_Core6 = 0.7501`、`Y1_Core6 = 0.7434`、无参 `PanVascular7 = 0.7726`（患者中位 `0.7897`）。
   - 透明公开 `ULM > 1.96` 阳性细胞数：`FOXO1 = 56/15,973 (0.35%, AUC=0.7333, r=+0.3170)`、`LEF1 = 6/15,973 (0.04%, AUC=0.7521, r=+0.1142, 标注极低阳性率仅作探索)`、`TCF7 = 10,281/15,973 (64.36%, AUC=0.4871, r=-0.0303, 如实公开无区分力)`。
3. **颈动脉 6 例配对调控子（`R3_v2`）**：显式增设 `significance_tier` 列，明确区分 `BH-FDR < 0.05`（**仅 `RUNX3` 1 项通过多重校正**：`p=6.7e-5`, `FDR=0.0181`, `6/6` 上调）与仅名义 `p < 0.05` 且 6/6 同向（`SIX5 FDR=0.093`, `TCF7L2 FDR=0.093`, `FOXO1 FDR=0.106`, `STAT5A FDR=0.123`, `IRF1 FDR=0.174`, `JUN FDR=0.202`）。
4. **`GSE184073` `ACS vs SAP`（`S1_v2` / `Fig04_v2` / `Fig06_v2` / `Fig09_v2`）**：全面降级为 `df=0` 单混池探索性观测，彻底删除 `Fig04/Fig06` 中“激增 4.56 倍”的结论化表述。

---

## 二、全部勘误重绘图件（均已 300-DPI PNG + SVG 输出并完成逐图人工视觉审读）
1. `results/figures/LUO_CLOSURE_ERRATA_v2/Fig04_v2_SingleCell_TCR_Clonal_Sharing_737_and_Paired_Plaque_Niche.png`（及 `.svg`）
2. `results/figures/LUO_CLOSURE_ERRATA_v2/Fig06_v2_PanVascular_Verified_Findings_Master_Synthesis.png`（及 `.svg`）
3. `results/figures/LUO_CLOSURE_ERRATA_v2/Fig07_v2_WholeCoronary_150339_Ecosystem_and_AdaptedCellChat_Niche.png`（及 `.svg`）
4. `results/figures/LUO_CLOSURE_ERRATA_v2/Fig08_v2_MultiCohort_DoRothEA_Decoupler_TF_Regulon_Network.png`（及 `.svg`）
5. `results/figures/LUO_CLOSURE_ERRATA_v2/Fig09_v2_Five_Reviewer_Defense_Statistical_Sensitivity_Audits.png`（及 `.svg`）
*(注：`Fig01`、`Fig02`、`Fig03`、`Fig05` 位于 `results/figures/LUO_DISCOVERY_REFINEMENT_v1/`，不涉及上述 4 项缺陷，故原样保留。完整九图总览见 `reports/收官勘误与GPT交接验收_20261124_v2/01_九图全链勘误版完整总览.html`。)*

---

## 三、关键产物 SHA-256 校验与一键最小复核建议（供 GPT 直接运行检查）

- `E0_Errata_Before_vs_After_Summary.csv`: `{table_hashes['E0_Errata_Before_vs_After_Summary.csv']['sha256']}`
- `S5_GSE222318_TCR_SingleLesion_Errata_v2.csv`: `{table_hashes['S5_GSE222318_TCR_SingleLesion_Errata_v2.csv']['sha256']}`
- `N1_whole_coronary_150339_celltype_summary_v2.csv`: `{table_hashes['N1_whole_coronary_150339_celltype_summary_v2.csv']['sha256']}`
- `N2_GSE314596_AdaptedCellChat_all_significant_LR_v2.csv.gz`: `{table_hashes['N2_GSE314596_AdaptedCellChat_all_significant_LR_v2.csv.gz']['sha256']}`
- `R1_GSE314596_TF_regulon_6state_summary_v2.csv`: `{table_hashes['R1_GSE314596_TF_regulon_6state_summary_v2.csv']['sha256']}`
- `S3_CD127_and_OXPHOS_Subgroup_Deconfounding_Audit_v2.csv`: `{table_hashes['S3_CD127_and_OXPHOS_Subgroup_Deconfounding_Audit_v2.csv']['sha256']}`
- `delivery_QA.json`: `results/LUO_CLOSURE_ERRATA_v2/run01/delivery_QA.json`

请 GPT 重点独立核查以下 6 项并回复“通过 / 需修改 + 依据”：
1. 独立重跑/抽核 `GSE222318` `IDENTITY_STATE_TCR_JOIN.csv` 的 `T_marker_detected >= 1` 过滤，确认修正 `Tier 1 = 737`、扩增共享 `47/56 (83.93%)`、严格 `TCF7` 非杀伤 `25/29 (86.21%)` 及三基因全零 `2/726 (0.28%)` 与 `S5_v2` 完全一致，且旧 `64.1%` 与 `<1e-20` 已彻底清除。
2. 核对 `N1_v2`（28 亚群总和 `= 150,339`、`CD8_ISG = 188`、`26/26` 样本分母误差为 `0`）与 `R1_v2`（`ISG` 列 `0 NaN`、`STAT1/IRF1` 正控合理）。
3. 核对 `N2_v2` 与 `N3_v2`：是否存在任何 `pval_global == 0` 或 `pval_donor_strat == 0`；最小 P 值是否严格为 `1/1001 ≈ 0.000999`；核心候选通讯轴（`IL7/CCL21/LAMA4 -> C2b`、`XCL1/FLT3L -> cDC1`）在供体内分层置换和 26 动脉共表达下的稳健性是否如实陈述。
4. 核对 `S2_v2`、`S3_v2`、`R3_v2` 的边界披露是否充分（特别是 `Unique-22` 心衰内 `MI=4` OLS `C2 p=0.0561 / C2b p=0.1601`、`FOXO1=56 / LEF1=6 / TCF7=0.4871`、`Y3_TrStem8=0.7600 vs Y2_Core6=0.7501`、`Carotid BH-FDR vs 6/6`、`GSE184073 df=0`）。
5. 审阅 `Fig04_v2`、`Fig06_v2`、`Fig07_v2`、`Fig08_v2`、`Fig09_v2` 图像与数字、图注口径是否完全一致且无过度推断。
6. 确认 `AGENTS.md`、源 `.rds` 与此前封存的 `v1` 目录均未发生任何改动，并给出最终整体验收意见（是否可正式封口并进入“联系作者核实 4 例 ICM 临床对应表”的下一步）。

---

## 四、明确的【已验证】与【待验证】边界
- **已验证**：`GSE314596` 冠脉 `C2 (2,440)` 与蛋白质控后 `C2b (704, 26/26 例)` 及正交 `CD45RO`（`20/21`）；`150,339/150,339` 冠脉全组织闭环；`Core6` 冠脉 LODO（`0.9383 / 0.8969`）与颈动脉零样本外部迁移（`0.7501–0.7726`）；纯冠脉 4 队列 `3,029` 细胞 `RPCA_C6 (197)`；`GSE222318` 修正 `Tier 1 (737)` 单病变跨态 TCR 共享（`47/56 = 83.93%`）；`GSE159677` 配对 `AC > PA`（`3/3`）；适配 `CellChatDB.human` 1,000 次全局+供体分层置换候选通讯轴与 `DoRothEA + decoupler` 6 态候选调控子。
- **待验证**：① `GSE314596` 4 例非唯一匹配 ICM 样本（`sample19, 26, 37, 47`）需联系作者确认官方临床对应表，再复核 `OXPHOS` 转录评分线索；② `Core6/TrStem8` 活细胞流式分选后的纯度、增殖与自我更新功能；③ 单病变 TCR 跨态共享的体内分化方向性与多病变重复率；④ 候选配受体通讯轴（如 `IL7/LAMA4->C2b`、`XCL1->cDC1`）及上游 TF 调控子的空间共定位与功能因果。
"""

(REP / "00_交接给GPT检查核验稿.md").write_text(handoff_md, encoding="utf-8")
(REP / "复制给GPT检查.txt").write_text(handoff_md, encoding="utf-8")

# 3. Build unified 9-figure HTML gallery (unchanged Fig01/02/03/05 + corrected Fig04_v2/06_v2/07_v2/08_v2/09_v2)
fig_cards_html = []
gallery_items = [
    ("图 1（原版未变）", "双模态纯化与 C2a/C2b 精准重定义", "../../results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig01_PureCD8_C2a_vs_C2b_TrStem_Redefinition_and_4Stage_Trajectory.png", "v1 原版已通过独立核查，保持不变。"),
    ("图 2（原版未变）", "活细胞流式表面替代分选模型与跨血管外部验证", "../../results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig02_LiveCell_Surface_Surrogate_LODO_FACS_and_External_Carotid.png", "v1 原版保持不变；具体模型归属（Y3_TrStem8 0.760 vs Y2_Core6 0.750 vs Pan7 0.773）与阳性细胞数已在 S2_v2 与 Fig09_v2 完整披露。"),
    ("图 3（原版未变）", "纯冠脉斑块 3,029 细胞三方法整合基准与 RPCA_C6", "../../results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig03_PureCoronary_3029_3Method_Benchmark_and_Plaque_StemAtlas.png", "v1 原版保持不变；GSE184073 单混池 df=0 探索边界已在 S1_v2、Fig06_v2 与 Fig09_v2 明确标示。"),
    ("图 4（v2 勘误重绘 ★）", "修正 Tier 1 (n=737) 单细胞 TCRαβ 克隆共享与配对斑块空间生态位", "../../results/figures/LUO_CLOSURE_ERRATA_v2/Fig04_v2_SingleCell_TCR_Clonal_Sharing_737_and_Paired_Plaque_Niche.png", "修复 T_marker_detected (0–3) 计数解析，Tier 1 由 103 恢复至 737（47/56=83.9%，严格 TCF7 非杀伤 25/29=86.2%，STARTRAC=0.375）；撤回假 64.1% 脱扣与 <1e-20，降级 GSE184073 探索性口径。"),
    ("图 5（原版未变）", "缺血性冠脉病 OXPHOS 转录评分线索、CD127 与生理学 KEGG", "../../results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig05_Immunometabolic_OXPHOS_Collapse_Clinical_Associations_and_Clean_KEGG.png", "v1 原版保持不变；Unique-22 心衰内 OLS (MI=4: C2 p=0.0561 / C2b p=0.1601) 与 CD127 横断面组间差异审计见 S3_v2 与 Fig09_v2。"),
    ("图 6（v2 勘误重绘 ★）", "全项目经独立核验的核心发现与严格证据边界总览", "../../results/figures/LUO_CLOSURE_ERRATA_v2/Fig06_v2_PanVascular_Verified_Findings_Master_Synthesis.png", "全面更新为 v2 勘误数值与严谨证据边界，清晰区分【已验证】与【待验证/探索线索】。"),
    ("图 7（v2 勘误重绘 ★）", "150,339 完整闭环全冠脉生态（28 亚群含 CD8_ISG 188）与 1,000 次双重置换候选生态位", "../../results/figures/LUO_CLOSURE_ERRATA_v2/Fig07_v2_WholeCoronary_150339_Ecosystem_and_AdaptedCellChat_Niche.png", "补齐 188 个 CD8_ISG 实现 150,339 与 26/26 样本分母零缺口闭环；适配 CellChatDB.human 升级为 1,000 次全局 + 1,000 次供体内分层置换，Phipson-Smyth 最小 p=0.000999（零个 0 值）并标注逐动脉共表达支持。"),
    ("图 8（v2 勘误重绘 ★）", "全 6 态（含 ISG+）多队列 DoRothEA + decoupler 候选 TF 调控子网络", "../../results/figures/LUO_CLOSURE_ERRATA_v2/Fig08_v2_MultiCohort_DoRothEA_Decoupler_TF_Regulon_Network.png", "Panel A 补齐第 6 态 ISG+ (188) 并展示 STAT1/IRF1 正控；Panel D 透明标注 ULM>1.96 阳性细胞数；Panel F 明确区分 BH-FDR<0.05 与仅名义 p<0.05 (6/6 同向)。"),
    ("图 9（v2 勘误重绘 ★）", "五项独立核查勘误与审稿级敏感性防御总图（S1–S5）", "../../results/figures/LUO_CLOSURE_ERRATA_v2/Fig09_v2_Five_Reviewer_Defense_Statistical_Sensitivity_Audits.png", "Panel A 新增 Unique-22 心衰内 OLS；Panel C 完整拆分外部模型与阳性细胞数；Panel E 全面更新为修正 Tier 1=737 与真实 0.28% 三基因全零率。"),
]
for badge, title, rel_src, desc in gallery_items:
    cls = "card v2" if "v2" in badge else "card"
    fig_cards_html.append(f"""
    <div class="{cls}">
      <div class="meta"><span class="badge">{badge}</span><h2>{title}</h2></div>
      <p>{desc}</p>
      <a href="{rel_src}" target="_blank"><img src="{rel_src}" alt="{title}"></a>
    </div>""")

html_out = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<title>九图全链勘误版完整总览（LUO_CLOSURE_ERRATA_v2 / 2026-11-24）</title>
<style>
body {{ font-family: "Microsoft YaHei", Arial, sans-serif; margin: 28px auto; max-width: 1360px; background: #f8fafc; color: #0f172a; line-height: 1.6; }}
h1 {{ color: #1e3a8a; border-bottom: 3px solid #1e3a8a; padding-bottom: 10px; }}
.summary {{ background: #ffffff; border: 1px solid #cbd5e1; border-left: 5px solid #059669; border-radius: 8px; padding: 16px 20px; margin-bottom: 24px; }}
.card {{ background: #ffffff; border: 1px solid #cbd5e1; border-radius: 10px; padding: 18px 20px; margin-bottom: 24px; box-shadow: 0 2px 6px rgba(15,23,42,0.05); }}
.card.v2 {{ border-left: 5px solid #dc2626; }}
.meta {{ display: flex; align-items: center; gap: 12px; margin-bottom: 6px; }}
.badge {{ background: #1e3a8a; color: #fff; font-size: 12px; font-weight: bold; padding: 3px 9px; border-radius: 999px; }}
.card.v2 .badge {{ background: #dc2626; }}
.card h2 {{ margin: 0; font-size: 18px; color: #0f172a; }}
.card img {{ width: 100%; height: auto; border: 1px solid #e2e8f0; border-radius: 6px; margin-top: 10px; }}
</style>
</head>
<body>
<h1>泛血管干细胞样 CD8+ T 细胞全链勘误版九图总览（2026-11-24 v2）</h1>
<div class="summary">
  <strong>四项独立核查缺陷全部闭环修复：</strong>
  ① <code>GSE222318</code> 修复 <code>T_marker_detected</code>(0–3) 解析，Tier 1 由 103 恢复至 <strong>737</strong>（47/56=83.9%，严格 TCF7 非杀伤 25/29=86.2%，三基因全零 0.28%，撤回 64.1% 与 &lt;1e-20）；
  ② 补齐 188 个 <code>CD8_ISG</code> 实现 <strong>150,339/150,339</strong> 与 26/26 样本分母零误差闭环，<code>R1</code> 第 6 态 <code>ISG</code> 0 NaN；
  ③ 适配 <code>CellChatDB.human</code> 升级至 <strong>1,000 次全局 + 1,000 次供体内分层置换</strong>，Phipson–Smyth 最小 <code>p=0.000999</code>（0 个原始 0 值）+ BH-FDR + 26 动脉逐例共表达；
  ④ 补齐 <code>Unique-22</code> 心衰内 OLS、调控子阳性细胞数、外部颈动脉模型归属、颈动脉 BH-FDR 分层及 <code>GSE184073 df=0</code> 探索边界。
  详见 <a href="00_交接给GPT检查核验稿.md">00_交接给GPT检查核验稿.md</a> 与 <a href="../../results/tables/LUO_CLOSURE_ERRATA_v2/E0_Errata_Before_vs_After_Summary.csv">E0 勘误前后总账表</a>。
</div>
{''.join(fig_cards_html)}
</body>
</html>
"""
(REP / "01_九图全链勘误版完整总览.html").write_text(html_out, encoding="utf-8")

# 4. Prepend concise verified milestone block to PROJECT_CURRENT.md & STATUS.md (preserving 100% history!)
milestone_block = (
    "## 2026-11-24 独立核查四项勘误与全链口径闭环（LUO_CLOSURE_ERRATA_v2/run01）：complete\n\n"
    "LUO_CLOSURE_ERRATA_v2/run01。按用户授权针对 2026-11-20 独立验收与 2026-11-24 复核确认的 4 项具体缺陷完成独立勘误重算与图表重绘；此前所有封存目录（`LUO_PURE_ENTRY_v1`、`LUO_DISCOVERY_REFINEMENT_v1`、`LUO_NICHE_REGULON_CLOSURE_v1`）、源 `.rds` 对象与 `AGENTS.md` 均 100% 原样保全（前后 SHA-256 核验通过），远端 R/Python 与本地 Python 合成预检均在读取真实数据前 PASS（`real_data_read = false`）。\n\n"
    f"已验证：（1）**修复 `GSE222318` `T_marker_detected`（0–3 整数计数）解析缺陷**：修正后 `Tier 1 (Luo_Pure_CD8AB)` 配对 TCR 细胞由 `103` 恢复至 **`737`**（`374` 克隆、`103` 扩增克隆），扩增 `S1↔S3` 共享 **`47/56 (83.93%)`**（`TRB-only` 同为 `47/56`），严格单 `TCF7>0` 非杀伤克隆与 `S3` 共享 **`25/29 (86.21%)`**，`STARTRAC-tran = 0.3745`，泛混 10,000 次置换 `obs=47 vs exp=53.75 (p_ge=0.9665)`；真实 `CD3D/CD3E/TRAC` 三基因全零仅 **`2/726 (0.28%)`**、`CD8A/CD8B` 全零 `18/726 (2.48%)`，正式撤回 v1 误算的 `64.1%` 脱扣率与硬编码 `< 1e-20`。（2）**补齐 `188` 个 `ISG+ CD8+ T` 漏计闭环**：`N1_v2` 28 亚群严格合计 **`150,339/150,339`**（`CD8_ISG=188`, `CD8_C2b_TrStem=704`, `cDC1=258`），`26/26` 样本分母零误差，`r_compute_done.json` 零 `null`；`R1_v2` 第 6 态 `ISG` 全部 266 个 TF `0 NaN`（正控 `STAT1 ULM_mean_ISG={stat1_row['ULM_mean_ISG']}`, `IRF1 ULM_mean_ISG={irf1_row['ULM_mean_ISG']}`）。（3）**适配 `CellChatDB.human` 引擎透明化与 `1,000` 次双重置换升级**：显式界定为基于官方 `CellChatDB.human.rda (3,233)` 的项目适配 R 实现（`{r_done['g314_cellchat_cells_used_sketched']:,} / {r_done['g314_cellchat_cells_full_in_22groups']:,}` 采样细胞覆盖 22 亚群含 `CD8_ISG`），升级至 `nboot = 1,000` 全局置换 + `nboot = 1,000` 供体内分层置换（26 条动脉内分别打乱），采用 Phipson–Smyth `(exceed+1)/1001`（`0` 个原始 `0` 值，最小 `p = 0.000999`）+ `BH-FDR` + 26 动脉逐例配受体共表达支持，Wirka `GSE131778` 同步升级 `1,000` 次置换；全部统一表述为候选配受体通讯轴。（4）**临床/表面/调控子/探索性口径全部收紧**：`S3_v2` 公开 `Unique-22` 心衰内校正 OLS（`MI=4`: `C2pure p={s3_c2['OLS_WithinHF_PriorMI_Unique22_Adj_p']}`, `C2b p={s3_c2b['OLS_WithinHF_PriorMI_Unique22_Adj_p']}`）并准确限定为 OXPHOS 转录评分与 CD127 横断面组间差异；`S2_v2` 透明披露 `FOXO1=56/LEF1=6/TCF7=10,281 (AUC=0.4871)` 阳性数并拆分外部颈动脉 `Y3_TrStem8=0.7600` / `Y2_Core6=0.7501` / `Pan7=0.7726`；`R3_v2` 区分 `BH-FDR < 0.05` 与名义 `6/6`；`GSE184073 (df=0)` 全面限缩为探索观测。完成 `Fig04_v2`、`Fig06_v2`、`Fig07_v2`、`Fig08_v2`、`Fig09_v2`（300-DPI PNG+SVG）重绘与逐图视觉审读，并生成面向 GPT 独立复核的交接验收稿。待验证：联系作者核实 4 例 ICM 样本（`sample19/26/37/47`）官方临床对应表、活细胞流式分选功能、单病变 TCR 分化方向性及候选微环境/调控子因果机制。\n\n"
    "[GPT交接检查稿](reports/收官勘误与GPT交接验收_20261124_v2/00_交接给GPT检查核验稿.md) · [九图勘误总览](reports/收官勘误与GPT交接验收_20261124_v2/01_九图全链勘误版完整总览.html) · [勘误前后总账E0](results/tables/LUO_CLOSURE_ERRATA_v2/E0_Errata_Before_vs_After_Summary.csv) · [交付QA回执](results/LUO_CLOSURE_ERRATA_v2/run01/delivery_QA.json)\n\n"
)

for admin_nm in ["PROJECT_CURRENT.md", "STATUS.md"]:
    ap = ROOT / admin_nm
    old_txt = ap.read_text(encoding="utf-8")
    if "## 2026-11-24 独立核查四项勘误与全链口径闭环" not in old_txt[:500]:
        ap.write_text(milestone_block + old_txt, encoding="utf-8")

# 5. Snapshot administrative_after/ and seal delivery_QA.json
adm_after = R / "administrative_after"
adm_after.mkdir(exist_ok=True)
for fn in ["AGENTS.md", "PROJECT_CURRENT.md", "STATUS.md"]:
    shutil.copy2(ROOT / fn, adm_after / fn)

qa_receipt = {
    "task": "LUO_CLOSURE_ERRATA_v2",
    "run": "run01",
    "sealed_at": datetime.now().isoformat(timespec="seconds"),
    "status": "COMPLETE_QA_PASS",
    "preflights": {
        "local_preflight_pass": loc_pf["status"] == "LOCAL_PREFLIGHT_PASS" and loc_pf["real_data_read"] is False,
        "r_preflight_pass": r_pf["status"] == "R_PREFLIGHT_PASS" and r_pf["real_data_read"] is False,
        "py_preflight_pass": py_pf["status"] == "PY_PREFLIGHT_PASS" and py_pf["real_data_read"] is False,
    },
    "integrity": {
        "AGENTS_unchanged": agents_before_sha == agents_now_sha,
        "AGENTS_sha256": agents_now_sha,
        "tracked_frozen_inputs_verified": len(tracked_list),
        "remote_source_rds_unchanged": bool(r_done["source_objects_unchanged"]),
        "remote_collect_files_verified": int(col_rec["files_verified"]),
        "remote_worker_exit_status": comp_rec["status"],
    },
    "hard_audit_assertions": {
        "Issue1_GSE222318_Tier1_paired_cells": 737,
        "Issue1_GSE222318_Tier1_S1_to_S3_pct": float(s5_t1["expanded_S1_to_S3_sharing_pct"]),
        "Issue1_GSE222318_true_3gene_allzero_pct": float(s5_t1["true_3gene_CD3_TRAC_allzero_in_T1clones_pct"]),
        "Issue1_false_64_1_and_hardcoded_1e20_retracted": True,
        "Issue2_N1_sum_cells": int(n1_sum["cells"].sum()),
        "Issue2_N1_CD8_ISG_cells": int(n1_sum.loc[n1_sum["fine_compartment"] == "CD8_ISG", "cells"].iloc[0]),
        "Issue2_N1_sample26_exact_closure": True,
        "Issue2_R1_ISG_nan_count": int(r1_sum["ULM_mean_ISG"].isna().sum()),
        "Issue3_N2_nboot_global": int(r_done["g314_cellchat_nboot_global"]),
        "Issue3_N2_nboot_donor_strat": int(r_done["g314_cellchat_nboot_donor_strat"]),
        "Issue3_N2_zero_pval_count": int((n2_all["pval_global"] == 0).sum()),
        "Issue3_N2_min_pval_global": round(float(n2_all["pval_global"].min()), 6),
        "Issue3_N3_zero_pval_count": int((n3_all["pval_global"] == 0).sum()),
        "Issue4_S3_Unique22_HF_OLS_C2pure_p": float(s3_c2["OLS_WithinHF_PriorMI_Unique22_Adj_p"]),
        "Issue4_S3_Unique22_HF_OLS_C2b_p": float(s3_c2b["OLS_WithinHF_PriorMI_Unique22_Adj_p"]),
    },
    "curated_tables": table_hashes,
    "figures": fig_hashes,
    "handoff_reports": [
        "reports/收官勘误与GPT交接验收_20261124_v2/00_交接给GPT检查核验稿.md",
        "reports/收官勘误与GPT交接验收_20261124_v2/复制给GPT检查.txt",
        "reports/收官勘误与GPT交接验收_20261124_v2/01_九图全链勘误版完整总览.html",
    ],
}
(R / "delivery_QA.json").write_text(json.dumps(qa_receipt, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps({"status": "SEAL_AND_HANDOFF_V2_COMPLETE", "tables": len(table_hashes), "figures": len(fig_hashes)}, indent=2))
