"""Generate Markdown + HTML report, provenance breakdown, delivery manifest, and administrative updates."""
from pathlib import Path
import sys
import json
import hashlib
import shutil

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))
import pandas as pd

R = ROOT / "results/LUO_PURE_ENTRY_v1/run01"
REM = R / "remote"
T = ROOT / "results/tables/LUO_PURE_ENTRY_v1"
F = ROOT / "results/figures/LUO_PURE_ENTRY_v1"
P = ROOT / "reports/罗论文门槛纯净入口与状态成图_20261118_v1"

def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    qa = json.loads((R / "independent_QC_and_summary.json").read_text(encoding="utf-8"))
    ab_cells = pd.read_csv(T / "LUO_CD8AB_16657_cell_annotations.csv.gz")
    ab_cl = pd.read_csv(T / "LUO_CD8AB_cluster_summary.csv")
    a_cl = pd.read_csv(T / "LUO_CD8A_cluster_summary.csv")
    donor_df = pd.read_csv(T / "donor26_TCF7hi_proportions_and_clinical.csv")
    stat_df = pd.read_csv(T / "donor26_clinical_tests_BH.csv")
    de_ab = pd.read_csv(REM / "LUO_CD8AB_cluster_DE_markers.csv.gz")

    # Detailed provenance of the 2,440 TCF7hi CD8+ T cells (LUO_V1_C2)
    c2 = ab_cells[ab_cells["new_cluster"] == "LUO_V1_C2"].copy()
    old_cw = pd.read_csv(ROOT / "results/tables/PROJECT_CD8_STABILITY_v1/fixed12688_all_partition_crosswalk.csv.gz").set_index("barcode")
    c2["old_BASE_cluster"] = c2["barcode"].map(old_cw["BASE_cluster"]).fillna("OUTSIDE_OLD_12688")

    prov = {
        "total_C2": int(len(c2)),
        "in_old_12688": int(c2["in_old_12688"].sum()),
        "outside_old_12688_rescued": int((~c2["in_old_12688"]).sum()),
        "by_old_BASE_cluster": c2["old_BASE_cluster"].value_counts().to_dict(),
        "rescued_by_parent_H_cluster": c2.loc[~c2["in_old_12688"], "parent_H_cluster"].astype(str).value_counts().to_dict(),
        "rescued_by_old_entry": c2.loc[~c2["in_old_12688"], "old_entry"].value_counts().to_dict(),
        "top15_DE_genes_C2": de_ab[de_ab["cluster"] == "LUO_V1_C2"].sort_values("avg_log2FC", ascending=False)["gene"].head(15).tolist(),
    }
    (R / "C2_TCF7hi_provenance.json").write_text(json.dumps(prov, ensure_ascii=False, indent=2), encoding="utf-8")

    c2_row = ab_cl[ab_cl["cluster"] == "LUO_V1_C2"].iloc[0]
    a_c3_row = a_cl[a_cl["luo_broad_state"] == "TCF7hi CD8+ T"].iloc[0]
    ari_raw = qa["cross_arm_15583_shared"]["ARI_raw_clusters"]
    ari_broad = qa["cross_arm_15583_shared"]["ARI_broad_states"]
    jac_stem = qa["cross_arm_15583_shared"]["TCF7hi_Jaccard"]

    md_text = f"""# 罗仁飞论文客观标记入口重提与宽状态归纳成图报告

- **任务编号与时间**：`LUO_PURE_ENTRY_v1/run01`｜2026-11-18
- **证据等级声明**：以下数值、哈希、预检回执、双分支聚类及 5 套图件均为本次真实运行与独立复算的**已验证**结果；排除纯 naïve 后的功能性干性（自我更新/过继转移）仍属**待验证**范围，不随转录组标签自动成立。所有历史正式对象、`12,688` 名单与旧图件 100% 原样保留。

---

## 一、本次解决了什么核心问题？

1. **修正了上游 CD8 选人门槛与罗论文不一致的问题（零人工主观补丁）**：
   - 废除旧 `CD8-GATE-01`（既在效应簇放进 `1,301` 个无 `CD8A/B` RNA 细胞，又在父层 `H3+H4` 记忆区把一半真 `CD8+` 记忆细胞判为 `DROP/HOLD`）与事后 `642/6` 补丁。
   - 严格按罗仁飞论文**表 2.9 与图 3.11/3.18** 客观标记，从已验证父层 T+NK 空间（`GSE314596` 共 `45,820` 细胞 / `26` 样本批次，`14,275` 审定基因）提取两条嵌套纯净分支并行重跑：
     - **主分支 `LUO_CD8AB`（表 2.9 完整 CD8 标记）**：T 谱系（排除 NK/跨谱系簇 `H6/H10/H15`，且 `CD3D+CD3E+CD3G+TRAC > 0`，干净排除 `726` 个 `CD8αα+` NK 细胞）+ `(CD8A > 0 | CD8B > 0)` + `CD4 == 0`，共 **`16,657` 个细胞**（覆盖全部 26 个样本批次）。
     - **严格对照分支 `LUO_CD8A`（图 3.11 正文字面 `CD8A+`）**：同一 T 谱系背景 + `CD8A > 0` + `CD4 == 0`，共 **`15,583` 个细胞**（`LUO_CD8AB` 的严格子集）。
2. **用罗论文方式直接找到了更完整、更纯净的 `TCF7hi CD8+ T`（stem-like 转录群）**：
   - 在 `LUO_CD8AB` 得到的 11 个计算簇（`C0`–`C10`）中，**`C2`（`LUO_V1_C2`，共 `2,440` 个细胞，占总 CD8 的 `14.65%`，在 `26/26` 样本检出、`25/26` 样本 `≥10` 细胞）** 唯一且显著命中罗论文全部核心标准：
     - **图 3.11 四核心基因**：`TCF7` **`65.49%`**（11 簇断层第 1，其余常规效应簇为 `15.77%–31.54%`）、`CCR7` **`64.51%`**、`SELL` **`65.98%`**、`CD44` **`72.17%`**；
     - **表 2.9 / 图 3.18 支持基因**：`IL7R` **`98.73%`**、`LEF1` **`60.49%`**，而终末细胞毒基因 `GZMB` 仅 **`3.03%`**、`PRF1` **`20.94%`**、`PDCD1` **`6.39%`**、`TOX` **`3.77%`**；
     - **表 2.10 四大基因集评分**：`C2` 干性评分全场最高（`1.5026`），毒性评分全场最低（`0.2812`）；全基因 Wilcox 差异表达前排基因为 `{", ".join(prov["top15_DE_genes_C2"][:10])}`。
   - **救回细胞的精准汇合验证**：
     - 原 `B5` 的 `816` 个有 CD8 RNA 支持细胞中，**`794` 个（`97.30%`）** 直接落入新 `C2`（且旧 `B5` 里那 12 个无 CD8 RNA 的身份待定细胞已从源头自然清零！）；
     - 从父层 `H3+H4` 记忆区救回的 `737` 个旧 `HOLD/DROP` 细胞中，**`715` 个（`97.01%`）** 同样精准汇入新 `C2`；其余成员主要来自原 `12,688` 过渡边界 `B6`（`{prov["by_old_BASE_cluster"].get("LUO_V1_C6", 0)}` 个）及父层记忆边缘救回细胞。独立表面蛋白（未参与选人）验证新 `C2` 中位 `CD3D=2.29`、`CD8A=2.95`、**`CD4=0.00`**。
   - **双分支高度稳健**：严格 `CD8A > 0` 对照分支 `LUO_CD8A`（`15,583` 细胞）同样分出 11 簇，唯一命中簇为 `C3`（`1,990` 细胞，`12.77%`，`TCF7 65.78% / CCR7 64.97% / SELL 65.78% / CD44 72.96%`）；两分支在共同 `15,583` 细胞上的**宽状态 `ARI = {ari_broad}`**（底层 11 簇 `ARI = {ari_raw}`），**`TCF7hi` 群成员 `Jaccard = {jac_stem}`**。
3. **彻底解决了 UMAP 图面“五颜六色硬切西瓜、远端长尾压扁主图、缺宏观分离对照”三大视觉问题**：
   - 采用罗论文图 3.18A 的**“全组织离散大岛 → 父层 T+NK 分离 → CD8 内部宽状态归纳”**递进展示，将底层 11 个计算簇归纳为 **5 个清晰状态**：`TCF7hi CD8+ T`（`2,440, 14.6%`）、`GZMK+ TCF7lo CD8+ T`（`13,313, 79.9%`）、`PRF1+GZMB+ TCF7lo CD8+ T`（`444, 2.7%`）、`Proliferating CD8+ T`（`265, 1.6%`）、`ISG+ CD8+ T`（`195, 1.2%`），并用右上角全景插图框容纳增殖簇长尾（零删点），同时消除了旧图上 `B5` 飞向 `ISG` 半岛的异地散点。

---

## 二、供者级（`n = 26`）临床探索性对照结果

按 `AGENTS.md` 规范，以独立供者（`ICM 12 / NICM 9 / Donor 5`）为统计单位检验 `TCF7hi CD8+ T` 占总 CD8 比例：
- `LUO_CD8AB` 口径下三组中位比例分别为：**`Donor 11.80%`、`NICM 14.38%`、`ICM 10.67%`**（Kruskal-Wallis `P = 0.921`，两两 Wilcoxon `P = 0.749–1.000`；与左室射血分数 `EF%` 在心衰 21 人中 `Spearman rho = -0.192, P = 0.405`，全 26 人 `rho = -0.112, P = 0.586`）。
- `LUO_CD8A` 口径与旧 `B5_817 / 12,688` 对照口径结果一致，均无统计学显著组间比例差异（详见 `results/tables/LUO_PURE_ENTRY_v1/donor26_clinical_tests_BH.csv`）。
- **科学解释边界**：`GSE314596` 为终末期心衰心脏移植/装置队列且 `Donor` 对照仅 `5` 例，不能由当前小样本比例无显著差异推断斑块早期动态无变化，亦不能将转录组状态直接等同于已排除纯 naïve 的功能性干细胞。

---

## 三、环境预检、执行与修复留痕

1. **合成预检先行**：远端实际环境（`Seurat 5.6.0`、`harmony 2.0.5`、`umap-learn 0.5.12` 单线程固定种子 `20260827`）先在 300 细胞合成稀疏矩阵上验证全链路通过（`30.2s`，`exit 0`，`real_data_read = false`）。
2. **首次提取小故障与合规修复留痕**：首次 `extract` 在完成 `GSE314596_slim.rds` 读取与条码/整数计数校验后，因 `data.table::fread` 直接读 `.csv.gz` 需额外的 `R.utils` 包而退出 `1`；全部首次日志原样归档于 `results/LUO_PURE_ENTRY_v1/run01/remote/attempt1_fread_gz_failure/`，未安装或改动共享环境，改为标准 R `read.csv(gzfile(...))` 并在预检中新增该接口校验后一次通过（`extract` `114.8s`，`166,570` 项参考计数零误差，源 `.rds` 前后 SHA256 `60d7322f...` 完全一致；并行拟合 `LUO_CD8AB` `187.3s`、`LUO_CD8A` `175.2s`，均 `exit 0`）。

---

## 四、交付文件清单

- **五套出版级图件（PNG 300 DPI + SVG 矢量）**：
  1. `results/figures/LUO_PURE_ENTRY_v1/01_三层递进与罗论文宽状态主图.png`（及 `.svg`）
  2. `results/figures/LUO_PURE_ENTRY_v1/02_罗论文图3_11同款核心证据套图.png`（及 `.svg`）
  3. `results/figures/LUO_PURE_ENTRY_v1/03_核心Marker特征分布_FeaturePlot.png`（及 `.svg`）
  4. `results/figures/LUO_PURE_ENTRY_v1/04_新旧入口对照与救回细胞归属验证.png`（及 `.svg`）
  5. `results/figures/LUO_PURE_ENTRY_v1/05_供者级临床组成对照_26例GSE314596.png`（及 `.svg`）
- **核心数据表**：
  - `results/tables/LUO_PURE_ENTRY_v1/LUO_CD8AB_cluster_summary.csv`（主分支 11 簇全指标汇总）
  - `results/tables/LUO_PURE_ENTRY_v1/LUO_CD8A_cluster_summary.csv`（对照分支 11 簇全指标汇总）
  - `results/tables/LUO_PURE_ENTRY_v1/LUO_CD8AB_16657_cell_annotations.csv.gz`（16,657 逐细胞新簇、宽状态、坐标与四基因集打分）
  - `results/tables/LUO_PURE_ENTRY_v1/LUO_CD8A_15583_cell_annotations.csv.gz`（15,583 逐细胞注释与打分）
  - `results/tables/LUO_PURE_ENTRY_v1/donor26_TCF7hi_proportions_and_clinical.csv`（26 供者三口径分子/分母与临床表）
  - `results/tables/LUO_PURE_ENTRY_v1/donor26_clinical_tests_BH.csv`（21 项供者级非参数检验与 BH 校正）
"""
    (P / "01_方法与结果完整说明.md").write_text(md_text, encoding="utf-8")

    # Build clean standalone HTML viewer
    fig_rel = "../../results/figures/LUO_PURE_ENTRY_v1"
    html = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<title>罗论文门槛纯净入口与宽状态成图（LUO_PURE_ENTRY_v1）</title>
<style>
  body {{ font-family: "Microsoft YaHei", -apple-system, BlinkMacSystemFont, sans-serif; max-width: 1280px; margin: 28px auto; padding: 0 20px; color: #1e293b; line-height: 1.65; background: #f8fafc; }}
  h1, h2 {{ color: #0f172a; }}
  .card {{ background: #fff; border-radius: 10px; padding: 22px 26px; margin-bottom: 24px; box-shadow: 0 1px 4px rgba(15,23,42,0.08); }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 14px; margin: 16px 0; }}
  .kpi {{ background: #f1f5f9; border-left: 4px solid #0f766e; padding: 12px 16px; border-radius: 6px; }}
  .kpi b {{ font-size: 1.35em; color: #0f766e; display: block; }}
  img {{ width: 100%; height: auto; border-radius: 6px; border: 1px solid #e2e8f0; margin-top: 10px; }}
  code {{ background: #f1f5f9; padding: 2px 6px; border-radius: 4px; font-size: 0.92em; }}
</style>
</head>
<body>
  <div class="card">
    <h1>人体冠脉 CD8+ T 细胞：按罗仁飞论文客观标记重提入口与宽状态成图（2026-11-18）</h1>
    <p>任务 <code>LUO_PURE_ENTRY_v1/run01</code>｜主来源 <code>GSE314596</code>（26 样本批次 / 26 供者，14,275 审定基因）｜旧对象与名单全部保留，本页为独立新版本交付。</p>
    <div class="kpi-grid">
      <div class="kpi"><b>16,657 细胞</b>主分支 LUO_CD8AB（表2.9 CD8A/B+ CD4-）</div>
      <div class="kpi"><b>2,440 (14.65%)</b>唯一命中簇 C2：TCF7hi CD8+ T（25/26样本≥10）</div>
      <div class="kpi"><b>97.3% &amp; 97.0%</b>原B5(794/816)与救回H3/H4(715/737)汇入同簇C2</div>
      <div class="kpi"><b>ARI = {ari_broad}</b>与图3.11严格CD8A+分支(15,583)宽状态高度一致</div>
    </div>
    <p>详细文字报告：<a href="01_方法与结果完整说明.md">01_方法与结果完整说明.md</a></p>
  </div>
  <div class="card"><h2>图 1｜从全组织大类分离到罗仁飞论文标准状态归纳（含 100% 细胞全景插图）</h2><img src="{fig_rel}/01_三层递进与罗论文宽状态主图.png"></div>
  <div class="card"><h2>图 2｜对标罗论文图 3.11B–D 与表 2.10 四大功能基因集的核心定量证据</h2><img src="{fig_rel}/02_罗论文图3_11同款核心证据套图.png"></div>
  <div class="card"><h2>图 3｜12 个核心 T / 干性记忆 / 细胞毒基因的空间表达分布（FeaturePlot）</h2><img src="{fig_rel}/03_核心Marker特征分布_FeaturePlot.png"></div>
  <div class="card"><h2>图 4｜从父层 H3/H4 救回的 737 个记忆 CD8 归属验证、独立表面蛋白核验与双口径对比</h2><img src="{fig_rel}/04_新旧入口对照与救回细胞归属验证.png"></div>
  <div class="card"><h2>图 5｜26 位独立供者级（ICM 12 / NICM 9 / Donor 5）TCF7hi 比例与 EF% 探索性对照</h2><img src="{fig_rel}/05_供者级临床组成对照_26例GSE314596.png"></div>
</body>
</html>
"""
    (P / "00_结果总览与成图浏览.html").write_text(html, encoding="utf-8")

    # Update PROJECT_CURRENT.md and STATUS.md (preserving all existing content, recording administrative_after)
    pc_path = ROOT / "PROJECT_CURRENT.md"
    st_path = ROOT / "STATUS.md"
    pc_entry = f"""## 2026-11-18 罗论文客观标记入口重提与宽状态归纳成图：complete

LUO_PURE_ENTRY_v1/run01。用户授权执行路线2：在主来源GSE314596父层T+NK（45,820细胞/26样本批次、固定14,275审定基因）上按罗论文客观标记重提两条嵌套纯净CD8分支——主分支LUO_CD8AB（T谱系、排除NK/跨谱系簇H6/10/15且CD3/TRAC>0、CD8A或CD8B>0且CD4==0，16,657细胞）与对照分支LUO_CD8A（同背景CD8A>0且CD4==0，15,583细胞），保留全部既有对象、12,688名单与旧注释不变。

已验证：远端合成预检PASS（30.2s，exit0，未读真实数据）；首次extract因fread直接读gz缺R.utils退出1，原始失败日志完整保全于attempt1_fread_gz_failure，改用基础R gzfile+read.csv并在预检验证后单次读取源对象通过（114.8s，166,570项参考计数零误差，源RDS前后SHA一致）；双分支4CPU/32GiB隔离并行完成（187.3s/175.2s，均exit0，共同15,583细胞标准化表达SHA完全一致）。LUO_CD8AB得11簇，C2（2,440细胞，14.65%，25/26样本≥10）唯一命中罗人源TCF7hi CD8+ T定义（TCF7 65.5%居首，CCR7 64.5%、SELL 66.0%、CD44 72.2%、IL7R 98.7%、LEF1 60.5%，表2.10干性评分最高、毒性最低）；原B5的816个RNA支持细胞有794个（97.3%）进入C2，从父层H3/H4救回的737个旧HOLD/DROP记忆CD8有715个（97.0%）汇入同一C2，且消除了旧B5中12个无CD8 RNA待定项及异地飞点。与LUO_CD8A（TCF7hi C3共1,990细胞，12.77%）在共同细胞上宽状态ARI={ari_broad}、底层簇ARI={ari_raw}、TCF7hi Jaccard={jac_stem}。按罗图3.18A归纳5宽状态并交付5套PNG/SVG图件及26供者非参数临床对照（Donor 11.8%/NICM 14.4%/ICM 10.7%，KW P=0.921，无显著差异）。排除纯naïve后的功能性干性仍属待验证。

[成图与结果总览](reports/罗论文门槛纯净入口与状态成图_20261118_v1/00_结果总览与成图浏览.html) · [完整说明](reports/罗论文门槛纯净入口与状态成图_20261118_v1/01_方法与结果完整说明.md) · [11簇指标表](results/tables/LUO_PURE_ENTRY_v1/LUO_CD8AB_cluster_summary.csv) · [核验回执](results/LUO_PURE_ENTRY_v1/run01/independent_QC_and_summary.json)

"""
    old_pc = pc_path.read_text(encoding="utf-8")
    if "LUO_PURE_ENTRY_v1/run01" not in old_pc[:1200]:
        pc_path.write_text(pc_entry + old_pc, encoding="utf-8")

    st_entry = f"\n\n## 2026-11-18 LUO_PURE_ENTRY_v1/run01 complete\n- 合成预检 PASS (30.2s)，单次提取源对象 PASS (114.8s，含 attempt1 fread gz 修复留痕)，并行拟合 LUO_CD8AB (16,657 细胞, 11 簇) 与 LUO_CD8A (15,583 细胞, 11 簇) 均 exit 0。\n- 唯一命中 TCF7hi CD8+ T 群为 C2 (2,440 细胞, 14.65%)，纳回原 B5 97.3% (794/816) 与父层 H3/H4 救回细胞 97.0% (715/737)；宽状态 ARI={ari_broad}。\n- 交付 5 套 PNG/SVG、6 张结果表与 HTML/MD 报告；既有正式对象与名单未改动。\n"
    old_st = st_path.read_text(encoding="utf-8")
    if "LUO_PURE_ENTRY_v1/run01 complete" not in old_st[-2000:]:
        st_path.write_text(old_st + st_entry, encoding="utf-8")

    after_dir = R / "administrative_after"
    after_dir.mkdir(exist_ok=True)
    for n in ["PROJECT_CURRENT.md", "STATUS.md", "AGENTS.md"]:
        shutil.copy2(ROOT / n, after_dir / n)

    # Seal delivery manifest
    tracked_dirs = [
        ROOT / "scripts/luo_pure_entry_v1",
        T, F, P
    ]
    manifest_items = []
    for td in tracked_dirs:
        for fp in sorted(td.rglob("*")):
            if fp.is_file() and "__pycache__" not in fp.parts:
                manifest_items.append({
                    "path": fp.relative_to(ROOT).as_posix(),
                    "bytes": fp.stat().st_size,
                    "sha256": sha(fp),
                })
    (R / "DELIVERY_MANIFEST.json").write_text(json.dumps({
        "task": "LUO_PURE_ENTRY_v1/run01",
        "total_delivered_files": len(manifest_items),
        "files": manifest_items,
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    print("SEALED:", len(manifest_items), "files; ARI_broad=", ari_broad, "ARI_raw=", ari_raw)
    print("PROVENANCE:", json.dumps(prov, ensure_ascii=False))

if __name__ == "__main__":
    main()
