"""Local Module C1: Apply unified LUO_PURE_ENTRY gate across all 5 coronary cohorts (parent55719)
and synthesize verified cross-vascular evidence across 10 cohorts (coronary, carotid, mouse)."""
from pathlib import Path
import sys
import json
import hashlib
import platform

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd
import scipy
import matplotlib

R = ROOT / "results/LUO_DOWNSTREAM_COMPLETION_v1/run01"
T = ROOT / "results/tables/LUO_DOWNSTREAM_COMPLETION_v1"

def dump(p: Path, v) -> None:
    p.write_text(json.dumps(v, ensure_ascii=False, indent=2), encoding="utf-8")

# 1. Local synthetic preflight (no study data read)
assert not (R / "local_preflight.json").exists(), "Duplicate local_preflight"
syn_df = pd.DataFrame({
    "dataset": ["D1", "D1", "D2", "D2"],
    "major_type_reviewed": ["T", "T", "T", "NK"],
    "hc": ["3", "0", "3", "6"],
    "t_sum": [3, 4, 2, 0],
    "cd4": [0, 1, 0, 0],
    "cd8ab": [2, 2, 1, 1],
})
syn_gate = (syn_df["major_type_reviewed"] == "T") & (~syn_df["hc"].isin(["6", "10", "15"])) & (syn_df["t_sum"] > 0) & (syn_df["cd4"] == 0) & (syn_df["cd8ab"] > 0)
assert syn_gate.tolist() == [True, False, True, False]
dump(R / "local_preflight.json", {
    "status": "LOCAL_PREFLIGHT_PASS",
    "real_data_read": False,
    "versions": {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": scipy.__version__,
        "matplotlib": matplotlib.__version__,
    }
})

# 2. Load parent55719_entry_flow.csv.gz and apply exact LUO_PURE_ENTRY gates across all 5 coronary datasets
p55_path = ROOT / "results/tables/LUO_ENTRY_FIXED_v1/parent55719_entry_flow.csv.gz"
df = pd.read_csv(p55_path, low_memory=False)
assert len(df) == 55719 and df["barcode"].is_unique

df["hc"] = df["human_cluster"].astype(str).str.replace(".0", "", regex=False)
t_sum = df["RNAcounts_CD3D"] + df["RNAcounts_CD3E"] + df["RNAcounts_CD3G"] + df["RNAcounts_TRAC"]
is_t_lineage = (df["major_type_reviewed"] == "T") & (~df["hc"].isin(["6", "10", "15"])) & (t_sum > 0)
no_cd4 = df["RNAcounts_CD4"] == 0
has_cd8ab = (df["RNAcounts_CD8A"] > 0) | (df["RNAcounts_CD8B"] > 0)
has_cd8a = df["RNAcounts_CD8A"] > 0

df["LUO_CD8AB"] = is_t_lineage & no_cd4 & has_cd8ab
df["LUO_CD8A"] = is_t_lineage & no_cd4 & has_cd8a
df["old_KEEP"] = df["old_entry"] == "KEEP"
df["is_parent_H3_H4_memory"] = df["hc"].isin(["3", "4"])
df["rescued_by_LUO_CD8AB"] = df["LUO_CD8AB"] & (~df["old_KEEP"])
df["dropped_legacy_CD8zero_or_CD4pos"] = df["old_KEEP"] & (~df["LUO_CD8AB"])

# Objective cross-cohort single-cell marker signatures within LUO_CD8AB:
# Luo human TCF7hi memory-like co-detection: TCF7 > 0 AND >=1 of {CCR7, SELL, IL7R, LEF1} > 0 AND GZMB == 0
df["luo_TCF7_mem_codetect"] = (
    (df["RNAcounts_TCF7"] > 0)
    & ((df["RNAcounts_CCR7"] > 0) | (df["RNAcounts_SELL"] > 0) | (df["RNAcounts_IL7R"] > 0) | (df["RNAcounts_LEF1"] > 0))
    & (df["RNAcounts_GZMB"] == 0)
)

# Verify exact GSE314596 match with Stage 1
g314 = df[df["dataset"] == "GSE314596"]
assert int(g314["LUO_CD8AB"].sum()) == 16657 and int(g314["LUO_CD8A"].sum()) == 15583

# Dataset-level 5-source coronary summary
ds_meta = {
    "GSE314596": ("人心脏/冠脉组织 (ICM/NICM/Donor)", "26例独立心脏样本 (ICM 12 / NICM 9 / Donor 5)", "10x CITE-seq (RNA+279 ADT)"),
    "GSE198750": ("人非病变冠状动脉参考 (移植受者)", "5文库 / 3例已解析患者", "10x 3' scRNA-seq"),
    "GSE184073": ("人冠状动脉粥样硬化斑块 (SAP vs ACS)", "2混池 (SAP 4人混池 / ACS 3人混池)", "10x scRNA-seq"),
    "GSE131778": ("人病变右冠状动脉粥样硬化斑块 (Wirka)", "8文库 / 4患者组 (rca1-rca4)", "10x 3' scRNA-seq"),
    "GSE317680": ("人冠状动脉 (Ctl / Athero / CAV)", "13文库 / 9例患者键", "10x scRNA-seq"),
}

ds_rows = []
for ds, sub in df.groupby("dataset", sort=True):
    ab = sub[sub["LUO_CD8AB"]]
    h34_old = int((sub["is_parent_H3_H4_memory"] & sub["old_KEEP"]).sum())
    h34_luo = int((sub["is_parent_H3_H4_memory"] & sub["LUO_CD8AB"]).sum())
    h34_rescued = int((sub["is_parent_H3_H4_memory"] & sub["rescued_by_LUO_CD8AB"]).sum())
    tissue_desc, unit_desc, platform_desc = ds_meta[ds]
    row = {
        "dataset": ds,
        "tissue_and_disease": tissue_desc,
        "sample_patient_units": unit_desc,
        "platform": platform_desc,
        "parent_TNK_cells": len(sub),
        "legacy_KEEP_CD8": int(sub["old_KEEP"].sum()),
        "legacy_CD8AB_zero_in_KEEP": int((sub["old_KEEP"] & (sub["RNAcounts_CD8A"] == 0) & (sub["RNAcounts_CD8B"] == 0)).sum()),
        "LUO_CD8AB_cells": len(ab),
        "LUO_CD8A_cells": int(sub["LUO_CD8A"].sum()),
        "rescued_total_cells": int(sub["rescued_by_LUO_CD8AB"].sum()),
        "dropped_legacy_cells": int(sub["dropped_legacy_CD8zero_or_CD4pos"].sum()),
        "parent_H3H4_legacy_KEEP": h34_old,
        "parent_H3H4_LUO_CD8AB": h34_luo,
        "parent_H3H4_rescued": h34_rescued,
        "parent_H3H4_pct_of_LUO_CD8AB": round(h34_luo / len(ab) * 100, 2) if len(ab) else 0.0,
        "TCF7_pos_cells": int((ab["RNAcounts_TCF7"] > 0).sum()),
        "TCF7_pos_pct": round((ab["RNAcounts_TCF7"] > 0).mean() * 100, 2),
        "CCR7_pos_pct": round((ab["RNAcounts_CCR7"] > 0).mean() * 100, 2),
        "SELL_pos_pct": round((ab["RNAcounts_SELL"] > 0).mean() * 100, 2),
        "IL7R_pos_pct": round((ab["RNAcounts_IL7R"] > 0).mean() * 100, 2),
        "CD44_pos_pct": round((ab["RNAcounts_CD44"] > 0).mean() * 100, 2),
        "LEF1_pos_pct": round((ab["RNAcounts_LEF1"] > 0).mean() * 100, 2),
        "GZMK_pos_pct": round((ab["RNAcounts_GZMK"] > 0).mean() * 100, 2),
        "GZMB_pos_pct": round((ab["RNAcounts_GZMB"] > 0).mean() * 100, 2),
        "PRF1_pos_pct": round((ab["RNAcounts_PRF1"] > 0).mean() * 100, 2),
        "Luo_TCF7_mem_codetect_cells": int(ab["luo_TCF7_mem_codetect"].sum()),
        "Luo_TCF7_mem_codetect_pct": round(ab["luo_TCF7_mem_codetect"].mean() * 100, 2),
    }
    ds_rows.append(row)

ds_df = pd.DataFrame(ds_rows).sort_values("LUO_CD8AB_cells", ascending=False).reset_index(drop=True)
ds_df.to_csv(T / "C1_coronary_5cohort_LUO_PURE_ENTRY_summary.csv", index=False, encoding="utf-8-sig")

# Sample-batch level summary across all 54 sample units of the 5 coronary datasets
sb_rows = []
for (ds, sb), sub in df.groupby(["dataset", "sample_batch"], sort=True):
    ab = sub[sub["LUO_CD8AB"]]
    sb_rows.append({
        "dataset": ds,
        "sample_batch": sb,
        "parent_TNK": len(sub),
        "legacy_KEEP": int(sub["old_KEEP"].sum()),
        "LUO_CD8AB": len(ab),
        "LUO_CD8A": int(sub["LUO_CD8A"].sum()),
        "rescued_H3H4": int((sub["is_parent_H3_H4_memory"] & sub["rescued_by_LUO_CD8AB"]).sum()),
        "H3H4_in_LUO_CD8AB": int((ab["is_parent_H3_H4_memory"]).sum()),
        "TCF7_pos_cells": int((ab["RNAcounts_TCF7"] > 0).sum()),
        "TCF7_pos_pct": round((ab["RNAcounts_TCF7"] > 0).mean() * 100, 2) if len(ab) > 0 else np.nan,
        "Luo_TCF7_mem_codetect_cells": int(ab["luo_TCF7_mem_codetect"].sum()),
        "Luo_TCF7_mem_codetect_pct": round(ab["luo_TCF7_mem_codetect"].mean() * 100, 2) if len(ab) > 0 else np.nan,
        "GZMK_pos_pct": round((ab["RNAcounts_GZMK"] > 0).mean() * 100, 2) if len(ab) > 0 else np.nan,
        "GZMB_pos_pct": round((ab["RNAcounts_GZMB"] > 0).mean() * 100, 2) if len(ab) > 0 else np.nan,
    })
sb_df = pd.DataFrame(sb_rows)
sb_df.to_csv(T / "C1_coronary_54units_LUO_PURE_ENTRY_ledger.csv", index=False, encoding="utf-8-sig")

# Within each of the 5 coronary datasets, compare Parent H3+H4 Memory CD8 vs Effector CD8 inside LUO_CD8AB
comp_rows = []
for ds in ds_df["dataset"]:
    ab = df[(df["dataset"] == ds) & df["LUO_CD8AB"]]
    for comp_nm, mask in [("H3H4_Memory_CD8", ab["is_parent_H3_H4_memory"]), ("Other_Effector_CD8", ~ab["is_parent_H3_H4_memory"])]:
        s = ab[mask]
        if len(s) == 0:
            continue
        comp_rows.append({
            "dataset": ds,
            "compartment": comp_nm,
            "cells": len(s),
            "pct_of_dataset_CD8": round(len(s) / len(ab) * 100, 2),
            "TCF7_pct": round((s["RNAcounts_TCF7"] > 0).mean() * 100, 2),
            "LEF1_pct": round((s["RNAcounts_LEF1"] > 0).mean() * 100, 2),
            "CCR7_pct": round((s["RNAcounts_CCR7"] > 0).mean() * 100, 2),
            "SELL_pct": round((s["RNAcounts_SELL"] > 0).mean() * 100, 2),
            "IL7R_pct": round((s["RNAcounts_IL7R"] > 0).mean() * 100, 2),
            "CD44_pct": round((s["RNAcounts_CD44"] > 0).mean() * 100, 2),
            "GZMK_pct": round((s["RNAcounts_GZMK"] > 0).mean() * 100, 2),
            "GZMB_pct": round((s["RNAcounts_GZMB"] > 0).mean() * 100, 2),
            "PRF1_pct": round((s["RNAcounts_PRF1"] > 0).mean() * 100, 2),
            "NKG7_pct": round((s["RNAcounts_NKG7"] > 0).mean() * 100, 2),
        })
comp_df = pd.DataFrame(comp_rows)
comp_df.to_csv(T / "C1_coronary_5cohort_H3H4_vs_Effector_markers.csv", index=False, encoding="utf-8-sig")

# 3. Cross-Vascular 10-Cohort Master Synthesis Table (Human Coronary + Human Carotid + Mouse Aorta)
master_cohorts = [
    {
        "cohort_id": "GSE314596",
        "vascular_bed_species": "人心脏/冠脉主队列 (Human Heart/Coronary)",
        "luo_thesis_link": "补齐罗图3.12冠脉缺口的核心主队列",
        "design_and_units": "26例心脏样本 (ICM 12 / NICM 9 / Donor 5; 25例C2>=19)",
        "cd8_denominator": "16,657 (LUO_CD8AB 纯净入口; 救回1,350记忆CD8)",
        "tcf7hi_or_memory_population": "LUO_V1_C2: 2,440细胞 (14.65%, 26/26样本检出)",
        "core_marker_evidence": "TCF7 65.5%, CCR7 64.5%, SELL 66.0%, IL7R 98.7%, CD44 72.2%, CD69 RNA 86.2% + ADT蛋白双模态验证",
        "disease_or_paired_finding": "供者级占比三组无显著差异 (KW P=0.921)；C2内部完成供者级pseudobulk与多模态驻留/轨迹闭环",
        "evidence_grade": "已验证 (主分析完成)",
    },
    {
        "cohort_id": "GSE198750",
        "vascular_bed_species": "人非病变冠状动脉 (Human Non-lesion Coronary)",
        "luo_thesis_link": "冠脉非病变血管对照参考",
        "design_and_units": "5文库 / 3例心脏移植受者非病变冠脉",
        "cd8_denominator": f"{int(ds_df.loc[ds_df['dataset']=='GSE198750','LUO_CD8AB_cells'].iloc[0])} (LUO_CD8AB; 救回H3/H4={int(ds_df.loc[ds_df['dataset']=='GSE198750','parent_H3H4_rescued'].iloc[0])})",
        "tcf7hi_or_memory_population": f"TCF7+记忆共检出 {int(ds_df.loc[ds_df['dataset']=='GSE198750','Luo_TCF7_mem_codetect_cells'].iloc[0])}细胞 ({float(ds_df.loc[ds_df['dataset']=='GSE198750','Luo_TCF7_mem_codetect_pct'].iloc[0]):.2f}%)",
        "core_marker_evidence": f"TCF7 {float(ds_df.loc[ds_df['dataset']=='GSE198750','TCF7_pos_pct'].iloc[0]):.1f}%, IL7R {float(ds_df.loc[ds_df['dataset']=='GSE198750','IL7R_pos_pct'].iloc[0]):.1f}%, CD44 {float(ds_df.loc[ds_df['dataset']=='GSE198750','CD44_pos_pct'].iloc[0]):.1f}%, GZMK {float(ds_df.loc[ds_df['dataset']=='GSE198750','GZMK_pos_pct'].iloc[0]):.1f}%",
        "disease_or_paired_finding": "证实非病变人冠脉壁内存在TCF7+早期记忆样CD8；无队列内病变组，不跨队列硬拼疾病P值",
        "evidence_grade": "已验证 (五来源统一入口)",
    },
    {
        "cohort_id": "GSE184073",
        "vascular_bed_species": "人冠状动脉粥样斑块 (Human Coronary Plaque SAP/ACS)",
        "luo_thesis_link": "直接回应罗图3.12人冠脉斑块验证",
        "design_and_units": "2混池 (SAP稳定性心绞痛4人池 / ACS急性冠脉综合征3人池)",
        "cd8_denominator": f"{int(ds_df.loc[ds_df['dataset']=='GSE184073','LUO_CD8AB_cells'].iloc[0])} (LUO_CD8AB, 较旧382净增+41.4%; 救回H3/H4={int(ds_df.loc[ds_df['dataset']=='GSE184073','parent_H3H4_rescued'].iloc[0])})",
        "tcf7hi_or_memory_population": f"TCF7+记忆共检出 {int(ds_df.loc[ds_df['dataset']=='GSE184073','Luo_TCF7_mem_codetect_cells'].iloc[0])}细胞 ({float(ds_df.loc[ds_df['dataset']=='GSE184073','Luo_TCF7_mem_codetect_pct'].iloc[0]):.2f}%)",
        "core_marker_evidence": f"TCF7 {float(ds_df.loc[ds_df['dataset']=='GSE184073','TCF7_pos_pct'].iloc[0]):.1f}%, IL7R {float(ds_df.loc[ds_df['dataset']=='GSE184073','IL7R_pos_pct'].iloc[0]):.1f}%, CD44 {float(ds_df.loc[ds_df['dataset']=='GSE184073','CD44_pos_pct'].iloc[0]):.1f}%, GZMK {float(ds_df.loc[ds_df['dataset']=='GSE184073','GZMK_pos_pct'].iloc[0]):.1f}%",
        "disease_or_paired_finding": "直接证实人冠脉斑块中存在TCF7+/IL7R+/CCR7+记忆样CD8细胞；混池设计仅作状态描述，不拆个人P值",
        "evidence_grade": "已验证 (五来源统一入口)",
    },
    {
        "cohort_id": "GSE131778",
        "vascular_bed_species": "人病变右冠脉斑块 (Human Diseased RCA Plaque)",
        "luo_thesis_link": "直接回应罗图3.12人冠脉斑块验证",
        "design_and_units": "8文库 / 4患者组 (rca1-rca4, Wirka et al.)",
        "cd8_denominator": f"{int(ds_df.loc[ds_df['dataset']=='GSE131778','LUO_CD8AB_cells'].iloc[0])} (LUO_CD8AB; 救回H3/H4={int(ds_df.loc[ds_df['dataset']=='GSE131778','parent_H3H4_rescued'].iloc[0])})",
        "tcf7hi_or_memory_population": f"TCF7+记忆共检出 {int(ds_df.loc[ds_df['dataset']=='GSE131778','Luo_TCF7_mem_codetect_cells'].iloc[0])}细胞 ({float(ds_df.loc[ds_df['dataset']=='GSE131778','Luo_TCF7_mem_codetect_pct'].iloc[0]):.2f}%)",
        "core_marker_evidence": f"TCF7 {float(ds_df.loc[ds_df['dataset']=='GSE131778','TCF7_pos_pct'].iloc[0]):.1f}%, IL7R {float(ds_df.loc[ds_df['dataset']=='GSE131778','IL7R_pos_pct'].iloc[0]):.1f}%, CD44 {float(ds_df.loc[ds_df['dataset']=='GSE131778','CD44_pos_pct'].iloc[0]):.1f}%, GZMK {float(ds_df.loc[ds_df['dataset']=='GSE131778','GZMK_pos_pct'].iloc[0]):.1f}%",
        "disease_or_paired_finding": "旧入口漏掉过半H3/H4记忆CD8；纯净入口恢复后检出明确TCF7+记忆样组分",
        "evidence_grade": "已验证 (五来源统一入口)",
    },
    {
        "cohort_id": "GSE317680",
        "vascular_bed_species": "人冠脉对照/粥样硬化/CAV (Human Coronary Ctl/Athero/CAV)",
        "luo_thesis_link": "冠脉多背景小样本补充",
        "design_and_units": "13文库 / 9例独立患者键",
        "cd8_denominator": f"{int(ds_df.loc[ds_df['dataset']=='GSE317680','LUO_CD8AB_cells'].iloc[0])} (LUO_CD8AB, 较旧48翻倍+108.3%; 救回H3/H4={int(ds_df.loc[ds_df['dataset']=='GSE317680','parent_H3H4_rescued'].iloc[0])})",
        "tcf7hi_or_memory_population": f"TCF7+记忆共检出 {int(ds_df.loc[ds_df['dataset']=='GSE317680','Luo_TCF7_mem_codetect_cells'].iloc[0])}细胞 ({float(ds_df.loc[ds_df['dataset']=='GSE317680','Luo_TCF7_mem_codetect_pct'].iloc[0]):.2f}%)",
        "core_marker_evidence": f"TCF7 {float(ds_df.loc[ds_df['dataset']=='GSE317680','TCF7_pos_pct'].iloc[0]):.1f}%, IL7R {float(ds_df.loc[ds_df['dataset']=='GSE317680','IL7R_pos_pct'].iloc[0]):.1f}%, CD44 {float(ds_df.loc[ds_df['dataset']=='GSE317680','CD44_pos_pct'].iloc[0]):.1f}%",
        "disease_or_paired_finding": "CD8总数少 (100细胞)，仅作状态存在性描述，不作疾病模型推断",
        "evidence_grade": "已验证 (五来源统一入口)",
    },
    {
        "cohort_id": "GSE196943",
        "vascular_bed_species": "人冠状动脉粥样斑块 (Luo Fig 3.12 原队列)",
        "luo_thesis_link": "罗论文图3.12直接对象 (原论文未分出TCF7高群)",
        "design_and_units": "人冠脉斑块队列 (R4逐细胞审定8,571纳入CD8)",
        "cd8_denominator": "8,571 审定纳入CD8 (另有670待决/139不适用)",
        "tcf7hi_or_memory_population": "细胞级模式评分检出 A=228 / B=724 (共952个记忆样候选, 11.1%)",
        "core_marker_evidence": "以GZMK/GZMB效应背景为主 (C=3,482, U=4,137)，记忆样细胞散在混于连续效应背景中",
        "disease_or_paired_finding": "解释了罗图3.12为何未见独立TCF7岛：晚期效应占优+未纯净重提CD8使散在记忆细胞被效应群淹没，而非冠脉绝对无此细胞",
        "evidence_grade": "已验证 (R4封存结论)",
    },
    {
        "cohort_id": "GSE155512",
        "vascular_bed_species": "人颈动脉粥样斑块 (Human Carotid Plaque)",
        "luo_thesis_link": "罗论文图3.11三队列之一 (唯一有作者原代码)",
        "design_and_units": "3例人颈动脉斑块 (RPE004/005/006; 全组织8,867 -> TNK 727)",
        "cd8_denominator": "扩展B=187 / 保守A=115",
        "tcf7hi_or_memory_population": "B1簇=68细胞 (36.4%, CCR7/IL7R偏高记忆归巢宽状态) vs B0=119效应偏高",
        "core_marker_evidence": "B1中CCR7/IL7R在RPE005/006同向偏高，TCF7检出19.1% vs 16.8%受限于仅187细胞规模",
        "disease_or_paired_finding": "证实单队列小样本(187细胞)呈相连两宽状态而非离散多岛；罗图3.11的9簇需三队列合并规模支撑",
        "evidence_grade": "已验证 (作者代码复现+适配)",
    },
    {
        "cohort_id": "GSE159677",
        "vascular_bed_species": "人颈动脉钙化斑块核心与配对邻近组织 (AC vs PA)",
        "luo_thesis_link": "罗论文图3.11三队列之二",
        "design_and_units": "3例患者 × 配对AC斑块核心与PA近端组织 (共6份样本, 40,272细胞)",
        "cd8_denominator": "6,450 CD8 (CD8_TEM 5,505 + CD8_TEFF 945)",
        "tcf7hi_or_memory_population": "TCF7+ 626细胞 (9.71%), CCR7+ 936 (14.51%), IL7R+ 2,696 (41.80%)",
        "core_marker_evidence": "TCF7/LEF1/CCR7/SELL/IL7R/LTB/BCL2在全部6/6组织均有原始整数计数检出",
        "disease_or_paired_finding": "证实颈动脉斑块核心与邻近血管均稳定存在TCF7+/IL7R+/CCR7+ CD8群体；受限于n=3配对仅作补充支撑",
        "evidence_grade": "已验证 (可测性闭合)",
    },
    {
        "cohort_id": "GSE253903",
        "vascular_bed_species": "人颈动脉斑块 (有症状 vs 无症状 CEA)",
        "luo_thesis_link": "罗论文图3.11三队列之三",
        "design_and_units": "12 GSM颈动脉斑块 (症状比较合格子集: 3有症状 vs 4无症状患者)",
        "cd8_denominator": "2,698 core CD8 (4,088 extended CD8, 7工作簇)",
        "tcf7hi_or_memory_population": "C1簇=708细胞 (26.2%, IL7R/LTB记忆/Tcm特征); A+B模式候选312细胞",
        "core_marker_evidence": "C1记忆程序在10/11可评估来源相对其余core一致升高，效应程序11/11下降",
        "disease_or_paired_finding": "有症状组C1候选相对参照GZMA下调更明显 (D=-1.321, P=0.143, BH q=0.429, 7/7 LOO同向)，属探索性线索",
        "evidence_grade": "已验证 (Phase C-D与症状探索完成)",
    },
    {
        "cohort_id": "GSE210719 (Mouse C0)",
        "vascular_bed_species": "小鼠动脉粥样硬化主动脉 (Mouse Aorta Cross-Species C0)",
        "luo_thesis_link": "对照罗论文3.1/3.2小鼠主动脉部分",
        "design_and_units": "小鼠主动脉预注册跨物种同源验证 (8单元中7合格)",
        "cd8_denominator": "1,390 常规小鼠CD8 T细胞",
        "tcf7hi_or_memory_population": "预注册双零模型门禁下合格组件=0 (最高邻域统计量0.1088 vs 随机基因零分布阈值0.2395)",
        "core_marker_evidence": "跨物种1:1正交签名严格双零检验未通过 (P_random_min=0.884)",
        "disease_or_paired_finding": "按AGENTS规则如实保留方法边界阴性结论，不放宽门禁追阳性，亦不否定罗自建小鼠HFD流式观察",
        "evidence_grade": "已验证 (C0正式收口)",
    },
]
master_df = pd.DataFrame(master_cohorts)
master_df.to_csv(T / "C2_cross_vascular_10cohort_master_table.csv", index=False, encoding="utf-8-sig")

dump(R / "local_5cohort_done.json", {
    "status": "LOCAL_5COHORT_AND_CROSSVASCULAR_COMPLETE",
    "total_parent_55719": len(df),
    "total_coronary_5cohort_legacy_KEEP": int(df["old_KEEP"].sum()),
    "total_coronary_5cohort_LUO_CD8AB": int(df["LUO_CD8AB"].sum()),
    "total_coronary_5cohort_LUO_CD8A": int(df["LUO_CD8A"].sum()),
    "total_rescued_H3H4_across_5cohorts": int((df["is_parent_H3_H4_memory"] & df["rescued_by_LUO_CD8AB"]).sum()),
    "cohorts_in_master_synthesis": len(master_df),
})
print("Completed local 5-cohort coronary LUO_PURE_ENTRY rescue & 10-cohort cross-vascular synthesis:")
print(ds_df[["dataset", "legacy_KEEP_CD8", "LUO_CD8AB_cells", "parent_H3H4_rescued", "TCF7_pos_pct", "Luo_TCF7_mem_codetect_cells", "Luo_TCF7_mem_codetect_pct"]].to_string(index=False))
