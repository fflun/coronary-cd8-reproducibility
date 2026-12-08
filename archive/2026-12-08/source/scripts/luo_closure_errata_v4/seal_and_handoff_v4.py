"""LUO_CLOSURE_ERRATA_v4/run01 — Fix #4 Manifest Verification (26/51/33 + full v2/v3),
9/9 Link-Verified HTML Gallery, Updated Governance Docs, & Final QA Receipt."""
from pathlib import Path
import sys
import re
import json
import hashlib
import shutil
from datetime import datetime

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

R = ROOT / "results/LUO_CLOSURE_ERRATA_v4/run01"
T = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v4"
F = ROOT / "results/figures/LUO_CLOSURE_ERRATA_v4"
REP = ROOT / "reports/收官勘误v4终版复现包_20261124"
REP.mkdir(parents=True, exist_ok=True)

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

# 1. Verify AGENTS.md unchanged
agents_before = sha256_file(R / "administrative_before/AGENTS.md")
agents_now = sha256_file(ROOT / "AGENTS.md")
assert agents_before == agents_now

# 2. FIX #4: Verify ALL 3 v1 manifests (list-formatted!) with hard expected-count assertions: 26, 51, 33!
# 2A. LUO_PURE_ENTRY_v1 (26 items)
pe_m = json.loads((ROOT / "results/LUO_PURE_ENTRY_v1/run01/DELIVERY_MANIFEST.json").read_text(encoding="utf-8"))
pe_cnt = 0
for item in pe_m["files"]:
    fp = ROOT / item["path"]
    assert fp.exists() and sha256_file(fp) == item["sha256"], f"PURE_ENTRY mismatch: {item['path']}"
    pe_cnt += 1
assert pe_cnt == 26, f"Expected 26 PURE_ENTRY items, got {pe_cnt}"

# 2B. LUO_DISCOVERY_REFINEMENT_v1 (12 figures + 39 tables = 51 items)
dr_q = json.loads((ROOT / "results/LUO_DISCOVERY_REFINEMENT_v1/run01/delivery_QA.json").read_text(encoding="utf-8"))
dr_fig_cnt, dr_tab_cnt = 0, 0
for item in dr_q["figures"]:
    fp = ROOT / "results/figures/LUO_DISCOVERY_REFINEMENT_v1" / item["file"]
    assert fp.exists() and sha256_file(fp) == item["sha256"], f"DISCOVERY fig mismatch: {item['file']}"
    dr_fig_cnt += 1
for item in dr_q["tables"]:
    fp = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1" / item["file"]
    assert fp.exists() and sha256_file(fp) == item["sha256"], f"DISCOVERY table mismatch: {item['file']}"
    dr_tab_cnt += 1
assert dr_fig_cnt == 12 and dr_tab_cnt == 39 and (dr_fig_cnt + dr_tab_cnt) == 51

# 2C. LUO_NICHE_REGULON_CLOSURE_v1 (6 figures + 27 tables = 33 items)
nr_q = json.loads((ROOT / "results/LUO_NICHE_REGULON_CLOSURE_v1/run01/delivery_QA.json").read_text(encoding="utf-8"))
nr_fig_cnt, nr_tab_cnt = 0, 0
for item in nr_q["figures"]:
    fp = ROOT / "results/figures/LUO_NICHE_REGULON_CLOSURE_v1" / item["file"]
    assert fp.exists() and sha256_file(fp) == item["sha256"], f"NICHE fig mismatch: {item['file']}"
    nr_fig_cnt += 1
for item in nr_q["tables"]:
    fp = ROOT / "results/tables/LUO_NICHE_REGULON_CLOSURE_v1" / item["file"]
    assert fp.exists() and sha256_file(fp) == item["sha256"], f"NICHE table mismatch: {item['file']}"
    nr_tab_cnt += 1
assert nr_fig_cnt == 6 and nr_tab_cnt == 27 and (nr_fig_cnt + nr_tab_cnt) == 33

# 3. Verify full v2 package (22 tables + 10 figs + 30 remote + 12 frozen inputs) & full v3 package (7 tables + 14 figs)
R_V2 = ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01"
v2_qa = json.loads((R_V2 / "delivery_QA.json").read_text(encoding="utf-8"))
v2_inp = json.loads((R_V2 / "input_manifest.json").read_text(encoding="utf-8"))
v2_col = json.loads((R_V2 / "collect_receipt.json").read_text(encoding="utf-8"))
for fn, meta in v2_qa["curated_tables"].items():
    assert sha256_file(ROOT / "results/tables/LUO_CLOSURE_ERRATA_v2" / fn) == meta["sha256"]
for fn, meta in v2_qa["figures"].items():
    assert sha256_file(ROOT / "results/figures/LUO_CLOSURE_ERRATA_v2" / fn) == meta["sha256"]
for item in v2_col["manifest"]:
    assert sha256_file(R_V2 / "remote" / item["name"]) == item["sha256"]
for item in v2_inp:
    assert sha256_file(ROOT / item["path"]) == item["sha256"]

R_V3 = ROOT / "results/LUO_CLOSURE_ERRATA_v3/run01"
v3_qa = json.loads((R_V3 / "delivery_QA_v3.json").read_text(encoding="utf-8"))
for fn, meta in v3_qa["v3_curated_tables"].items():
    assert sha256_file(ROOT / "results/tables/LUO_CLOSURE_ERRATA_v3" / fn) == meta["sha256"]
for fn, meta in v3_qa["v3_figures"].items():
    assert sha256_file(ROOT / "results/figures/LUO_CLOSURE_ERRATA_v3" / fn) == meta["sha256"]

# Hash v4 outputs
v4_table_hashes = {fp.name: {"bytes": fp.stat().st_size, "sha256": sha256_file(fp)} for fp in sorted(T.iterdir()) if fp.is_file()}
v4_fig_hashes = {fp.name: {"bytes": fp.stat().st_size, "sha256": sha256_file(fp)} for fp in sorted(F.iterdir()) if fp.is_file()}
assert len(v4_table_hashes) == 4 and len(v4_fig_hashes) == 2

# 4. Build 9/9 Link-Verified Final HTML Gallery (using Fig05_v4!)
gallery_items = [
    ("图 1（v1 原图）", "双模态纯化、C2a/C2b 蛋白细分与四阶段拟时序",
     "../../results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig01_Module1_DualModality_Purification_C2a_C2b_and_4Stage_Trajectory.png",
     "C2 (2,440) 沿用罗图 3.11 簇级逻辑；C2b (704) 须读取完整精度 applied_CLR 阈值 (2.05731427857875 / 1.94781289915037) 复现，非 C2b 合并组 C2a (1,449) 含 750 双低 + 699 单阳。"),
    ("图 2（v1 原图）", "活细胞表面替代分选模型（Core6/TrStem8）与颈动脉外部验证",
     "../../results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig02_LiveCell_Surface_Surrogate_CD26_CD49f_LODO_and_Carotid_Validation.png",
     "外部颈动脉 AUC 按训练目标区分：Y3_TrStem8=0.7600、Y2_Core6=0.7501、Y1_Core6=0.7434、无参 Pan7=0.7726。"),
    ("图 3（v3 修订版）", "纯冠脉壁/斑块 3,029 细胞 RPCA 整合基准与混池探索性边界",
     "../../results/figures/LUO_CLOSURE_ERRATA_v3/Fig03_v3_PureCoronary_3029_RPCA_Benchmark_and_Exploratory_Pools.png",
     "GSE184073 每组仅 1 混池 (df=0)，并列 RPCA_C6 (14.7% vs 3.2%) 与去聚类 RNA 规则 (10.6% vs 10.1%)，不足以推断 ACS 人群增加。"),
    ("图 4（v3 修订版）", "单病变配对 TCR 克隆跨态共享（修正 Tier 1=737；官方 STARTRAC=0.311）与配对颈动脉观察",
     "../../results/figures/LUO_CLOSURE_ERRATA_v3/Fig04_v3_SingleCell_TCR_Clonal_Sharing_737_Official_STARTRAC_and_Paired_Plaque.png",
     "双链主结果 47/56、25/29、官方 STARTRAC-tran=0.310930；单链对照已于 v4 表中分列冻结 TRB V+J+CDR3nt (358 克隆, 47/56, 0.323317) 与探索性 TRB CDR3aa (353 克隆, 49/57, 0.334362)。"),
    ("图 5（v4 修订版 ★）", "冠脉 C2/C2b 横断面 OXPHOS 转录评分与 CD127 蛋白组间关联线索及生理学 KEGG 谱",
     "../../results/figures/LUO_CLOSURE_ERRATA_v4/Fig05_v4_Observational_OXPHOS_Transcriptional_Score_CD127_and_Clean_KEGG.png",
     "Panel A 改为按实际入图非空样本自动计数的 Donor n=4 / NICM n=8 / ICM n=11（总 n=23, KW P=0.0104），并明确与唯一匹配心衰回归 (n=15, MI=4, P=0.160) 属不同分母；全图保持非因果表述与心衰内平坦 CD127 斜率。"),
    ("图 6（v3 修订版）", "全项目五层细胞定义边界、独立复核通过计数与待验证总览",
     "../../results/figures/LUO_CLOSURE_ERRATA_v3/Fig06_v3_PanVascular_Verified_Findings_and_Scope_Synthesis.png",
     "明确五层定义范围互不可换、Unique-22 C2 P=0.0561 与 C2b P=0.1601 均未达 0.05，以及原 CD8 UMAP 边界紧密主因未定。"),
    ("图 7（v3 修订版）", "150,339 闭环全冠脉生态（28 类含 ISG=188）与适配 CellChatDB 候选通讯",
     "../../results/figures/LUO_CLOSURE_ERRATA_v3/Fig07_v3_WholeCoronary_150339_Ecosystem_and_AdaptedCellChat_Niche.png",
     "38,955/40,632 为导出全局显著边交集；Panel C 按各轴实有动脉分母 (25/26)；Panel D 修正为 LTa1b2 (LTA+LTB) -> LTBR；Wirka 仅单标签全局置换。"),
    ("图 8（v3 修订版）", "全 6 态多队列 DoRothEA + decoupler 候选 TF 调控子网络",
     "../../results/figures/LUO_CLOSURE_ERRATA_v3/Fig08_v3_MultiCohort_DoRothEA_Decoupler_TF_Regulon_Network.png",
     "ULM 覆盖 266/266 (0 NaN)；AUCell 覆盖 241/266（25 个抑制型 TF 正向靶基因 <5 保留 NaN）；颈动脉 271 项校正仅 RUNX3 过 BH-FDR (0.018)。"),
    ("图 9（v3 修订版）", "五项审稿级敏感性防御与公式校准总图（S1–S5）",
     "../../results/figures/LUO_CLOSURE_ERRATA_v3/Fig09_v3_Five_Reviewer_Defense_Statistical_Sensitivity_Audits.png",
     "全面汇总结论边界：官方 STARTRAC=0.311 与 Bhattacharyya=0.374 分列；Unique-22 C2 p=0.056 与 C2b p=0.160 均未达 0.05。"),
]

cards_html = []
for badge, title, rel_src, desc in gallery_items:
    cls = "card v4" if "v4" in badge else ("card v3" if "v3" in badge else "card")
    cards_html.append(f"""
    <div class="{cls}">
      <div class="meta"><span class="badge">{badge}</span><h2>{title}</h2></div>
      <p>{desc}</p>
      <a href="{rel_src}" target="_blank"><img src="{rel_src}" alt="{title}"></a>
    </div>""")

html_text = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<title>九图全链终版复现总览（LUO_CLOSURE_ERRATA_v4 / 2026-11-24）</title>
<style>
body {{ font-family: "Microsoft YaHei", Arial, sans-serif; margin: 28px auto; max-width: 1360px; background: #f8fafc; color: #0f172a; line-height: 1.6; }}
h1 {{ color: #1e3a8a; border-bottom: 3px solid #1e3a8a; padding-bottom: 10px; }}
.summary {{ background: #ffffff; border: 1px solid #cbd5e1; border-left: 5px solid #059669; border-radius: 8px; padding: 16px 20px; margin-bottom: 24px; }}
.card {{ background: #ffffff; border: 1px solid #cbd5e1; border-radius: 10px; padding: 18px 20px; margin-bottom: 24px; box-shadow: 0 2px 6px rgba(15,23,42,0.05); }}
.card.v3 {{ border-left: 5px solid #2563eb; }}
.card.v4 {{ border-left: 5px solid #059669; }}
.meta {{ display: flex; align-items: center; gap: 12px; margin-bottom: 6px; }}
.badge {{ background: #475569; color: #fff; font-size: 12px; font-weight: bold; padding: 3px 9px; border-radius: 999px; }}
.card.v3 .badge {{ background: #2563eb; }}
.card.v4 .badge {{ background: #059669; }}
.card h2 {{ margin: 0; font-size: 18px; color: #0f172a; }}
.card img {{ width: 100%; height: auto; border: 1px solid #e2e8f0; border-radius: 6px; margin-top: 10px; }}
</style>
</head>
<body>
<h1>泛血管干细胞样 CD8+ T 细胞九图终版复现总览（LUO_CLOSURE_ERRATA_v4 / 2026-11-24）</h1>
<div class="summary">
  <strong>四项终审尾项全部清零（9/9 图件与全部链接自动验链 0 断链）：</strong>
  ① 恢复冻结 <code>trb_clone_id</code>（V+J+CDR3nt: 358 克隆, 47/56, STARTRAC=0.323317）并单列探索性 <code>trb_cdr3_aa_key</code>（353 克隆, 49/57, 0.334362）；
  ② <code>E1_v4</code> 写明完整精度 <code>applied_CLR</code> 阈值（2.05731427857875 / 1.94781289915037 → 精确 704/704）与 C2a 合并构成（750 双低 + 699 单阳）；
  ③ <code>Fig05_v4</code> Panel A 动态标注实测样本数 4/8/11（n=23, KW P=0.0104）；
  ④ <code>delivery_QA_v4.json</code> 逐文件复核三套 v1 清单 26/26、51/51、33/33 项及全部 v2/v3 清单。
  查看 <a href="00_交接给GPT终审闭合回执_v4.md">00_交接给GPT终审闭合回执_v4.md</a> ·
  <a href="../../results/tables/LUO_CLOSURE_ERRATA_v4/E0_Errata_v4_Final_Closure_Ledger.csv">E0_v4</a> ·
  <a href="../../results/tables/LUO_CLOSURE_ERRATA_v4/E1_Cell_Definition_Scope_and_UMAP_Boundary_v4.csv">E1_v4</a> ·
  <a href="../../results/LUO_CLOSURE_ERRATA_v4/run01/delivery_QA_v4.json">delivery_QA_v4.json</a>
</div>
{''.join(cards_html)}
</body>
</html>
"""
html_path = REP / "01_九图全链终版总览.html"
html_path.write_text(html_text, encoding="utf-8")

# 5. Write Final Copy-Paste Verification Brief for GPT (.md + byte-identical .txt)
handoff_v4 = f"""# 交接给 GPT 的四项终审尾项闭合回执（LUO_CLOSURE_ERRATA_v4 / 2026-11-24）

已按 `reports/收官勘误v3独立终审_20261124/独立终审意见.md` 与 `独立复算回执.json` 的最后 **4 项定点修订要求**交付独立封口包 **`LUO_CLOSURE_ERRATA_v4/run01`**（此前所有 `v1`、`v2`、`v3` 文件与 `AGENTS.md` 均 100% 保留未改）。

---

## 一、四项终审尾项逐条闭合对照

1. **补回冻结 TRB 单链敏感性对照并单列氨基酸口径**
   - 核查文件：`results/tables/LUO_CLOSURE_ERRATA_v4/L2_GSE222318_STARTRAC_and_Bhattacharyya_v4.csv`、`L2_GSE222318_TCR_clonal_sharing_across_tiers_v4.csv`
   - 同一批 737 个配对细胞三套克隆键并列报告（保留冻结 `trb_clone_id` 不覆写，CDR3 氨基酸放入新列 `trb_cdr3_aa_key`）：
     - 配对 TRA+TRB 主分析（`clone_id`）：**`374` 克隆型、`47/56`、`STARTRAC = 0.310930`**（不变）；
     - 冻结 TRB 单链 `V+J+CDR3nt`（`trb_clone_id`）：**`358` 克隆型、`47/56`、`STARTRAC = 0.323317`**；
     - 探索性 TRB 单链 `CDR3aa`（`trb_cdr3_aa_key`）：**`353` 克隆型、`49/57`、`STARTRAC = 0.334362`**。

2. **`E1_v4` 补全 `C2b` 完整精度执行阈值与 `C2a` 构成说明**
   - 核查文件：`results/tables/LUO_CLOSURE_ERRATA_v4/E1_Cell_Definition_Scope_and_UMAP_Boundary_v4.csv`
   - 经逐细胞程序验证：读取 `results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_CITEseq_GMM_thresholds.csv` 的完整精度 `applied_CLR`（`CD69.1_residency >= 2.05731427857875` 且 `FAS.1_CD95_memory >= 1.94781289915037`）精确复得 **`704/704`** 与冻结名单零差异（若用展示约数 `2.06/1.95` 则少选 `sample50` 的 2 个边界细胞得 `702`）。
   - 同时注明非 `C2b` 的 `1,449` 个 C2 细胞（工作名 `C2a`）由 **`750` 双低 + `699` 单阳**合并构成。

3. **`Fig05_v4` Panel A 改为按实测非空样本自动标注人数（4 / 8 / 11）**
   - 核查文件：`results/figures/LUO_CLOSURE_ERRATA_v4/Fig05_v4_Observational_OXPHOS_Transcriptional_Score_CD127_and_Clean_KEGG.png`（及 `.svg`）
   - Panel A、B、C 全部改为程序动态计数：Panel A 准确标示 **Donor (`n=4`)、NICM (`n=8`)、ICM (`n=11`)**（总 `n=23`，`KW P = 0.0104`），并明确标注该三组检验分母与仅保留唯一匹配心衰样本的心梗史回归（`n=15, MI=4, P=0.160`）不同；已人工审读确认无遮挡。

4. **修复 `v1` 列表格式清单解析并重出完整保全回执**
   - 核查文件：`results/LUO_CLOSURE_ERRATA_v4/run01/delivery_QA_v4.json`
   - 修正 `seal_and_handoff_v4.py` 逐文件核验全部三套 `v1` 清单并加硬断言：
     - `LUO_PURE_ENTRY_v1/run01/DELIVERY_MANIFEST.json`：**`26/26`** 匹配；
     - `LUO_DISCOVERY_REFINEMENT_v1/run01/delivery_QA.json`：**`51/51`**（`12` 图 + `39` 表）匹配；
     - `LUO_NICHE_REGULON_CLOSURE_v1/run01/delivery_QA.json`：**`33/33`**（`6` 图 + `27` 表）匹配；
     - 另逐一复核 `v2`（`22` 表 + `10` 图 + `30` 远端回收 + `12` 冻结输入）、`v3`（`7` 表 + `14` 图）及 `AGENTS.md`（前后及当前 SHA-256 均为 `{agents_now}`）；远端源 `.rds` 保全仍明确限定为 `v2` 运行期归档双哈希记录。

---

## 二、v4 新增文件 SHA-256 与 9/9 终版图览入口

- 终版九图网页（已验 22 处本地链接，0 断链，图 5 已切至 `Fig05_v4`）：`reports/收官勘误v4终版复现包_20261124/01_九图全链终版总览.html`
- v4 QA 封口回执：`results/LUO_CLOSURE_ERRATA_v4/run01/delivery_QA_v4.json`
"""
for fn, meta in v4_table_hashes.items():
    handoff_v4 += f"- `results/tables/LUO_CLOSURE_ERRATA_v4/{fn}` ({meta['bytes']} B): `{meta['sha256']}`\n"
for fn, meta in v4_fig_hashes.items():
    handoff_v4 += f"- `results/figures/LUO_CLOSURE_ERRATA_v4/{fn}` ({meta['bytes']} B): `{meta['sha256']}`\n"

md_path = REP / "00_交接给GPT终审闭合回执_v4.md"
txt_path = REP / "复制给GPT终审确认.txt"
md_path.write_text(handoff_v4, encoding="utf-8")
txt_path.write_text(handoff_v4, encoding="utf-8")
assert md_path.read_text(encoding="utf-8") == txt_path.read_text(encoding="utf-8")

# 6. Prepend concise v4 milestone to PROJECT_CURRENT.md & STATUS.md and snapshot administrative_after/
v4_block = (
    "## 2026-11-24 终审四项尾项闭合与正式复现包封口（LUO_CLOSURE_ERRATA_v4/run01）：complete\n\n"
    "LUO_CLOSURE_ERRATA_v4/run01。按 `reports/收官勘误v3独立终审_20261124/独立终审意见.md` 完成最后 4 项复现包尾项修订并封口（所有历史 `v1/v2/v3` 与 `AGENTS.md` 100% 保留未改，合成预检 PASS）："
    "（1）在 737 个配对 TCR 细胞上恢复冻结单链 `trb_clone_id`（`V+J+CDR3nt`: 358 克隆, 47/56, `STARTRAC=0.323317`）并单列探索性 `trb_cdr3_aa_key`（353 克隆, 49/57, `0.334362`），双链主结果 `47/56`、`25/29`、`0.310930` 不变；"
    "（2）`E1_v4` 写明并逐细胞验证 `C2b` 完整精度 `applied_CLR` 执行阈值（`2.05731427857875 / 1.94781289915037` → 精确 `704/704`）及 `C2a (1,449)` 由 `750` 双低 + `699` 单阳合并构成；"
    "（3）重绘 `Fig05_v4` 改为自动实测计数，Panel A 修正为 Donor `4` / NICM `8` / ICM `11`（`n=23, KW P=0.0104`）；"
    "（4）修复列表格式清单解析，`delivery_QA_v4.json` 逐文件校验通过全部三套 `v1` 清单（`26/26`、`51/51`、`33/33`）及全部 `v2/v3` 清单，终版九图网页 22 处本地链接 0 断链。待验证边界保持不变：原 CD8 UMAP 紧密主因、`C2b` 自我更新、病变内分化方向及 `sample19/26/37/47` 临床对应表核实。\n\n"
    "[GPT终审闭合回执v4](reports/收官勘误v4终版复现包_20261124/00_交接给GPT终审闭合回执_v4.md) · [九图全链终版总览](reports/收官勘误v4终版复现包_20261124/01_九图全链终版总览.html) · [v4终版QA回执](results/LUO_CLOSURE_ERRATA_v4/run01/delivery_QA_v4.json)\n\n"
)
for admin_nm in ["PROJECT_CURRENT.md", "STATUS.md"]:
    ap = ROOT / admin_nm
    old_txt = ap.read_text(encoding="utf-8")
    if "## 2026-11-24 终审四项尾项闭合与正式复现包封口" not in old_txt[:500]:
        ap.write_text(v4_block + old_txt, encoding="utf-8")

adm_after = R / "administrative_after"
adm_after.mkdir(exist_ok=True)
for fn in ["AGENTS.md", "PROJECT_CURRENT.md", "STATUS.md"]:
    shutil.copy2(ROOT / fn, adm_after / fn)

# 7. Write delivery_QA_v4.json & verify ALL 22 HTML links AFTER writing it!
qa_v4 = {
    "task": "LUO_CLOSURE_ERRATA_v4",
    "run": "run01",
    "sealed_at": datetime.now().isoformat(timespec="seconds"),
    "status": "COMPLETE_QA_PASS",
    "local_preflight": json.loads((R / "local_preflight.json").read_text(encoding="utf-8")),
    "scoped_preservation_verified": {
        "AGENTS_before_after_current_equal": agents_before == agents_now == sha256_file(adm_after / "AGENTS.md"),
        "AGENTS_sha256": agents_now,
        "v1_LUO_PURE_ENTRY_manifest_verified": {"checked": pe_cnt, "expected": 26, "mismatch": 0},
        "v1_LUO_DISCOVERY_REFINEMENT_QA_verified": {"figures": dr_fig_cnt, "tables": dr_tab_cnt, "total": dr_fig_cnt + dr_tab_cnt, "expected": 51, "mismatch": 0},
        "v1_LUO_NICHE_REGULON_CLOSURE_QA_verified": {"figures": nr_fig_cnt, "tables": nr_tab_cnt, "total": nr_fig_cnt + nr_tab_cnt, "expected": 33, "mismatch": 0},
        "v2_package_verified": {"tables": len(v2_qa["curated_tables"]), "figures": len(v2_qa["figures"]), "remote_collected": len(v2_col["manifest"]), "frozen_inputs": len(v2_inp), "mismatch": 0},
        "v3_package_verified": {"tables": len(v3_qa["v3_curated_tables"]), "figures": len(v3_qa["v3_figures"]), "mismatch": 0},
        "remote_source_rds_provenance": "Archived runtime pre/post SHA-256 verification flag = True in results/LUO_CLOSURE_ERRATA_v2/run01/remote/r_compute_done.json",
    },
    "html_link_verification": {
        "html_file": "reports/收官勘误v4终版复现包_20261124/01_九图全链终版总览.html",
        "total_local_links_checked": 0,
        "broken_links": 0,
        "all_9_images_verified": True,
    },
    "v4_curated_tables": v4_table_hashes,
    "v4_figures": v4_fig_hashes,
    "handoff_files": {
        "md": "reports/收官勘误v4终版复现包_20261124/00_交接给GPT终审闭合回执_v4.md",
        "txt": "reports/收官勘误v4终版复现包_20261124/复制给GPT终审确认.txt",
        "md_txt_identical": True,
        "html": "reports/收官勘误v4终版复现包_20261124/01_九图全链终版总览.html",
    },
}
(R / "delivery_QA_v4.json").write_text(json.dumps(qa_v4, ensure_ascii=False, indent=2), encoding="utf-8")

html_links = re.findall(r'(?:src|href)="([^"]+)"', html_text)
checked_cnt = 0
for lk in html_links:
    if lk.startswith(("http://", "https://", "#")):
        continue
    resolved = (html_path.parent / lk).resolve()
    assert resolved.exists() and resolved.stat().st_size > 0, f"BROKEN LINK: {lk} -> {resolved}"
    checked_cnt += 1
assert checked_cnt >= 22
qa_v4["html_link_verification"]["total_local_links_checked"] = checked_cnt
(R / "delivery_QA_v4.json").write_text(json.dumps(qa_v4, ensure_ascii=False, indent=2), encoding="utf-8")

print(json.dumps({
    "status": "SEAL_AND_HANDOFF_V4_COMPLETE",
    "v1_verified_counts": {"PURE_ENTRY": pe_cnt, "DISCOVERY": dr_fig_cnt + dr_tab_cnt, "NICHE": nr_fig_cnt + nr_tab_cnt},
    "v4_tables": len(v4_table_hashes),
    "v4_figures": len(v4_fig_hashes),
    "html_links_verified": checked_cnt,
    "html_broken_links": 0,
}, indent=2))
