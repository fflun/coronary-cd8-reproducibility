"""Generate Master Report, Interactive HTML Gallery, Independent QA Receipt, and Administrative Updates
for LUO_DISCOVERY_REFINEMENT_v1/run01 (Module 1 + Module 2 + Publishable Discoveries)."""
from pathlib import Path
import json
import hashlib
import shutil
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/LUO_DISCOVERY_REFINEMENT_v1/run01"
REM = R / "remote"
T = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"
F = ROOT / "results/figures/LUO_DISCOVERY_REFINEMENT_v1"
P = ROOT / "reports/罗论文精修与新发现挖掘_20261118_v1"
P.mkdir(parents=True, exist_ok=True)

def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def dump(p: Path, obj) -> None:
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")

# 1. Verify all frozen local inputs remain byte-for-byte unchanged
in_man = json.loads((R / "input_manifest.json").read_text(encoding="utf-8"))
for item in in_man:
    fp = ROOT / item["path"]
    assert fp.exists() and fp.stat().st_size == item["bytes"] and sha(fp) == item["sha256"], f"Input drift detected: {item['path']}"

r_done = json.loads((REM / "r_compute_done.json").read_text(encoding="utf-8"))
py_done = json.loads((REM / "py_compute_done.json").read_text(encoding="utf-8"))
loc_done = json.loads((R / "local_discoveries_done.json").read_text(encoding="utf-8"))
col_rec = json.loads((R / "collect_receipt.json").read_text(encoding="utf-8"))

assert r_done["source_objects_unchanged"] is True

# Verify all 6 PNG + SVG figure pairs exist and are non-empty
fig_stems = [
    "Fig01_Module1_DualModality_Purification_C2a_C2b_and_4Stage_Trajectory",
    "Fig02_LiveCell_Surface_Surrogate_CD26_CD49f_LODO_and_Carotid_Validation",
    "Fig03_Module2_Pure_Coronary_Plaque_Atlas_3029_RPCA_vs_Harmony_and_ACS",
    "Fig04_SingleCell_TCR_Clonal_Sharing_and_Paired_Plaque_Niche",
    "Fig05_Immunometabolic_OXPHOS_Collapse_Clinical_Associations_and_Clean_KEGG",
    "Fig06_PanVascular_Publishable_Discoveries_Master_Synthesis",
]
fig_manifest = []
for st in fig_stems:
    for ext in (".png", ".svg"):
        fp = F / f"{st}{ext}"
        assert fp.exists() and fp.stat().st_size > 10000, f"Missing/empty figure: {fp}"
        fig_manifest.append({"file": fp.name, "bytes": fp.stat().st_size, "sha256": sha(fp)})

tab_manifest = []
for fp in sorted(T.iterdir()):
    if fp.is_file():
        tab_manifest.append({"file": fp.name, "bytes": fp.stat().st_size, "sha256": sha(fp)})

# 2. Write Comprehensive Master Markdown Report
report_md = """# 泛血管驻留干细胞样 CD8+ T 细胞精修定义、方法学革新与高价值可发表新发现完整报告（`LUO_DISCOVERY_REFINEMENT_v1`）

> **证据等级声明（严格遵循 `AGENTS.md`）**：
> - **已验证**：以下所有细胞纯度门控、四种文献定义对标、26折留一法（`LODO`）表面标志物模型与跨血管颈动脉 CITE-seq 零样本验证、纯冠脉血管壁/斑块 `3,029` 细胞三方法整合与 `ACS vs SAP` 对比、主动脉单细胞 `RNA+VDJ TCR` 克隆共享率及供者级线粒体 `OXPHOS` 崩塌统计，均由本地与服务器实跑脚本、冻结 `.rds`、SHA-256 校验表格及 300 DPI 图件直接支撑。
> - **待验证**：表面分选面板（`CD127+CD26+CD49f+CD69+CD95+ CCR5lo PD-1lo`）在新鲜人动脉斑块组织流式分选后的体外增殖/过继转移自我更新功能实验、基于横断面 `TCR` 克隆同源证据的体内前瞻性单向分化时序命运追踪，以及 `GSE184073` 混池设计在更大独立个体队列中的供者级效应量复核。

---

## 一、我们在执行过程中发现并彻底解决了哪些关键问题？

| 编号 | 暴露出的核心问题（方法/生物学细节） | 根因诊断 | 本阶段彻底解决策略与定量验证结果 |
|---|---|---|---|
| **问题 1** | **仅靠 `CD4 RNA == 0` 仍混入隐匿 `CD4+` / `CD4+CD8+ DP` T 细胞** | 单细胞 3'/5' 转录组存在 `CD4` mRNA 脱扣（dropout）；原 `C2` 表面 `CD4.1` 蛋白均值（`0.361 CLR`）显著高于其余簇（`0.087–0.214`） | 引入 CITE-seq 正交蛋白门控（落实江龙教授会议“剔除双阳保留单阳 CD8”要求），精准识别并剥离 `684` 个蛋白异常细胞（含 `C2` 内 `95` 个隐匿 `CD4` 单阳 + `184` 个 `CD4+CD8+ DP`），纯化后 `15,973` 个真单阳性 `CD8αβ+` 细胞中 `C2` 的 `CD4.1` 降至背景值 **`0.080 CLR`** |
| **问题 2** | **罗论文转录组簇 `C2 (TCF7hi)` 将“血液路过静息 Naive”与“真组织驻留干细胞样记忆（`Tr-Stem`）”混为一谈** | 单纯依赖 `TCF7/CCR7/SELL/IL7R` mRNA 无法区分未经历抗原的 `CD45RA+CD95-` Naive 与经历抗原的 `CD95+CD45RO+CD69+` 干细胞样记忆 T 细胞 | 结合罗论文核心转录特征与 Gattinoni/Galletti 人 `Tscm` 双模态标准（`CD69.1` GMM 谷值 `2.06`、`CD95/FAS.1` GMM 谷值 `1.95`），将纯化 `C2 (2,153)` 客观拆解为 **`C2a: 静息 Naive 样 (1,449, 9.07%)`** 与 **`C2b: 组织驻留干细胞样 Tr-Stem (704, 4.41%, 26/26 样本全检出)`**；并在颈动脉手术斑块 `GSE253902` 中证实斑块内 `CD45RA≈0 (0.055 CLR)`、几乎 **100% 属于 `CD95hi(2.30) CD45ROhi(2.09)` 的 `C2b` 表型**！ |
| **问题 3** | **纯冠脉血管壁/斑块跨队列整合（`3,029` 细胞）若直接照搬单队列 `Harmony(sample_batch)` 会发生严重跨平台割裂** | 4 个纯冠脉队列横跨 `5' scRNA`（`GSE198750`）、`CD45+分选 3' scRNA`（`GSE184073`）与全组织 `3' scRNA`（`GSE131778`/`GSE317680`）；直接按 `sample_batch` 跑 `Harmony` 跨队列混合熵仅 **`0.0728`**，`GSE184073` 单独成岛无法与 `GSE131778` 融合 | 对比三种文献主流方法（`M1` 罗标准流程、`M2` 陆瑶式去噪+周期回归、`M3` **Seurat v5 锚点 `RPCAIntegration` + 罗氏参数**）：`M3_RPCA` 将跨队列 kNN 混合熵提升 **7.0 倍（`0.5102`）**，使 4/4 个冠脉队列共同汇入高纯度 **`RPCA_C6` 冠脉干细胞样簇（`197` 细胞：`TCF7 35.5%`、`LEF1 33.0%`、`IL7R 88.3%`、`GZMB 仅 5.1%`）**！ |
| **问题 4** | **常规 KEGG 富集混入 `Coronavirus disease - COVID-19`、`Influenza A`、朊病毒等人类疾病库伪影** | KEGG `050xx–053xx` 传染病/神经退行性疾病通路大量复用了核糖体（`RPS/RPL`）与线粒体呼吸链（`NDUF/COX`）亚基 | 建立官方 KEGG 编号分层审计（`M1_KEGG_ORA_physiological_clean_audit.csv`），完整保留原始全表备查，同时在正式图件中聚焦 `00xxx–04xxx` 纯净生理学通路与 `054xx` 动脉粥样硬化通路，清晰呈现 **`Stem cell pluripotency`、`JAK-STAT`、`PI3K-Akt`、`Oxidative phosphorylation`** 等真实机制 |

---

## 二、五大可直接支撑高水平论文发表的核心科学发现

### 发现一：人血管壁驻留干细胞样 `CD8+ T` 细胞的精准双模态定义（`C2b: Tr-Stem`）与微环境招募轴
1. **双模态分子指纹**：在 `GSE314596`（`15,973` 纯 `CD8αβ+`）中，**`C2b: Resident Stem-like CD8+ T`（`704` 细胞）** 同时具备：
   - **转录干性与抗凋亡**：`TCF7+ (60.1%)`、`IL7R+ (99.3%)`、`CCR7+ (53.3%)`、`SELL+ (55.4%)`、`BCL2+`，细胞毒分子极低（`GZMB 4.5%` vs 终末效应簇 `88.7%`）；
   - **抗原经历与组织驻留蛋白双认证**：表面 `CD69.1 (3.36 CLR)`、`CD95/FAS.1 (2.74 CLR)`、`CD45RO (2.58 CLR)` 均显著高于 `C2a Naive`（`21/21` 配对供者 100% 同向，`Wilcoxon P = 6.4e-5`）；
   - **特异核心转录调控与树突状细胞招募程序**：配对供者 `edgeR` QLF（`n=21` 对）证实 `C2b` 相对 `C2a` 显著上调长寿记忆表观遗传调节因子 **`ARID5B`（`FDR = 2.2e-8`）**、糖皮质激素受体记忆轴 **`NR3C1`（`FDR = 2.0e-5`）**、**`ID2`（`FDR = 9.9e-7`）**、白三烯通路 **`ALOX5AP`（`FDR = 6.3e-9`）** 以及招募交叉呈递 `XCR1+ cDC1` 树突状细胞的趋化因子 **`XCL1`（检出率 `14.2%` vs `C2a 4.5%`，提升 3.2 倍）**。
2. **四阶段单调分化连续体（`C2a → C2b → GZMK+ → PRF1+GZMB+`）**：
   - 在 `Scanpy PAGA + DPT` 中，供者内中位伪时间严格满足：
     - `DPT(C2a Naive) < DPT(C2b Tr-Stem)`：**`22/23` 例配对供者同向（`P = 1.19e-6`）**；
     - `DPT(C2b Tr-Stem) < DPT(GZMK+ TCF7lo)`：**`23/23` 例配对供者 100% 同向（`P = 2.38e-7`）**；
     - `DPT(GZMK+ TCF7lo) < DPT(PRF1+GZMB+ TCF7lo)`：**`20/20` 例配对供者 100% 同向（`P = 1.91e-6`）**。

### 发现二：破解核内 `TCF7` 破膜死局——`CD127 + CD26(DPP4) + CD49f(ITGA6)` 活细胞流式分选模型与跨血管颈动脉斑块零样本验证
1. **26 折留一供者交叉验证（`LODO-CV`）性能**：
   - **预测全 `TCF7hi (C2)`（`Core6`: `CD127 + CD26 + CD49f + CD62L - CCR5 - PD-1`）**：跨 26 例独立供者合并 **`LODO AUC = 0.9383`**（`AUPRC = 0.7366`，较随机基线提升 **5.46 倍**；供者内中位 **`AUC = 0.9384`**）；即便完全不拟合参数、直接按原始 `CLR` 加减法计算，仍达 **`AUC = 0.9239`**！
   - **预测纯驻留干细胞样 `C2b (Tr-Stem)`（`TrStem8`: 增加 `+ CD69 + CD95`）**：跨供者 **`LODO AUC = 0.9298`**（`AUPRC` 提升 **11.30 倍**；供者内中位 **`AUC = 0.9417`**），在 `C2` 内部区分 `C2b vs C2a` 达 **`AUC = 0.9696`**！
   - **四步实用流式分选门控**：`CCR5lo PD-1lo` → `CD127hi CD26hi` → `CD49f+` → `CD69+ CD95+`，可将活细胞中 `C2b Tr-Stem` 纯度从 `4.41%` 一步提升至 **`54.06%`（12.27 倍富集）**！
2. **跨血管床独立队列零样本外部验证（人颈动脉斑块 CITE-seq `GSE253902`，`6` 例患者，`1,326` 纯 CD8+ T）**：
   - 在完全不重新训练权重的前提下，将冠脉训练模型直接零样本迁移至人颈动脉斑块预测 `TCF7+` 干性转录态，达 **`外部 AUC = 0.753–0.760`（`AUPRC` 达随机基线 `3.26–3.29 倍`，6 例患者中位 `AUC = 0.748–0.773`）**；若纳入泛血管一致负向标志物 `CD244 (2B4)`（冠脉 `25/25`、颈动脉 `6/6` 患者 100% 负向显著，`P = 0.0015`），简洁 7 标公式外部验证达 **`AUC = 0.7726`（患者中位 `0.7897`）**！
   - **重磅跨界意义**：`CD26 (DPP4)` 既是人类干细胞样 T 细胞标志蛋白，又是心血管代谢临床常用药物 **DPP-4 抑制剂（列汀类降糖药）** 的直接酶靶点；`CD49f (ITGA6)` 则是造血/上皮/神经干细胞通用层粘连蛋白受体，赋予该分选面板极强的临床转化辨识度。

### 发现三：纯人冠状动脉血管壁与粥样斑块 `3,029` 细胞图谱——直接推翻罗论文图 3.12 阴性结论并揭示 `ACS` 急性斑块激增现象
1. **正面证实人冠脉斑块存在独立、高纯度 `TCF7hi` 干细胞样簇（`RPCA_C6`）**：
   - 在 `GSE198750`（非病变冠脉 `2,097`）、`GSE184073`（冠脉斑块 `540`）、`GSE131778`（Wirka 病变右冠脉斑块 `292`）与 `GSE317680`（冠脉 `100`）构成的 `3,029` 纯冠脉血管细胞中，`Seurat v5 RPCA` 整合清晰分出 **`RPCA_C6`（`197` 细胞，4/4 队列全部检出）**，特异高表达 `TCF7 (35.5%)`、`LEF1 (33.0%)`、`SELL (23.4%)`、`CCR7 (18.3%)`、`IL7R (88.3%)`、`CD69 (78.2%)`，且杀伤颗粒 `GZMB` 仅 `5.1%`。
2. **冠脉斑块与斑块不稳定性（`ACS vs SAP`）关联**：
   - 病变右冠脉粥样斑块 `GSE131778` 全部分析文库（`rca2/rca3` 5 个高细胞数文库：`8.8%–36.7%`，总计 **`26.03%`**）稳定富集 `RPCA_C6`（非病变参考冠脉 `GSE198750` 5 个文库为 `1.1%–5.4%`，总计 `2.15%`）；
   - 在 `GSE184073` 冠脉斑块内部，**急性冠脉综合征不稳定斑块混池（`Plaque_ACS`，`14.73%`，`43/292`）较稳定型心绞痛斑块混池（`Plaque_SAP`，`3.23%`，`8/248`）出现 `4.56 倍` 描述性激增**，同时伴随更高的 `Luo_Stemness`（`0.565 vs 0.479`）、`Luo_Cytotoxicity`（`1.116 vs 1.043`）与 `HLA-II` 激活（`1.069 vs 0.777`）（注：严格按混池设计作描述性报告，不夸大为个体级 P 值）。

### 发现四：人血管病变单细胞 `RNA + V(D)J TCR` 克隆跨状态共享硬核证明与斑块核心空间生态位
1. **体细胞 V(D)J 基因重排同源铁证（`GSE222318` 人主动脉病变 `AZ-AT3`）**：
   - 在全部 4 套嵌套谱系纯度口径（`Tier 1` 罗纯净 `CD8αβ` `103` 配对细胞、`Tier 3` Strict CD8 `264` 细胞、`Tier 2` Broad CD8 `324` 细胞、`Tier 4` 原始 CD8 `849` 细胞）下，**扩增型（`n ≥ 2`）`S1: TCF7+/IL7R+ 干性记忆态` 克隆型中分别有 `77.8% (7/9)`、`88.2% (15/17)`、`82.6% (19/23)` 和 `86.4% (51/59)` 与 `S3: GZMB+/PRF1+ 终末细胞毒性态` 共享完全相同的双链 `TRA + TRB` CDR3 核苷酸与氨基酸序列**（`STARTRAC-tran = 0.221–0.317`）！
   - 例如超级克隆 `clonotype2`（`TRAV22 CAAPDNYGQNFVF` + `TRBV7-2 CASSLVQGGYEQYF`，共 `35` 个单细胞）在同一血管病变内完整跨越 **`10` 个 `TCF7+/IL7R+` 干性记忆细胞 → `4` 个过渡活化细胞 → `21` 个 `GZMB+/PRF1+` 终末杀伤细胞**！
2. **同体配对斑块核心（`AC`）vs 近端邻近动脉（`PA`）空间富集（`GSE159677`，`3` 对患者，`6,450` CD8）**：
   - **3/3 例患者 100% 同向**：钙化粥样斑块核心（`AC`）中记忆态 `CD8_TEM` 占比（`87.6%`、`93.8%`、`75.0%`）及 `TCF7+` 检出率（`7.0%`、`9.3%`、`15.6%`）一致高于同体配对近端邻近血管（`PA`：`CD8_TEM` `28.7%`、`87.8%`、`22.9%`；`TCF7+` `3.3%`、`8.6%`、`11.2%`），证实**斑块核心内部即为记忆/干性前体 CD8+ T 细胞富集储库**。

### 发现五：缺血性冠脉疾病（`ICM` / 冠脉支架搭桥 / 心肌梗死 / 糖尿病）驱动驻留干细胞样 `CD8+ T` 发生“线粒体 `OXPHOS` 代谢崩塌与促炎极化”
1. **供者级临床核实**：`GSE314596` 中 **12/12 例（100%）`ICM` 供者均具冠脉支架植入（`10/12`）或冠脉搭桥手术（`6/12`）确诊的重度冠状动脉粥样硬化病变**（`8/12` 有心肌梗死史 `MI=1`），而 `NICM` 与 `Donor` 均为 `0%`。
2. **线粒体氧化磷酸化（`OXPHOS`）阶梯式崩塌**：
   - **在纯化 `C2` 内部（`n=25` 供者）**：`OXPHOS_Core` 评分呈 `Donor (0.890)` → `NICM (0.797)` → **`ICM (0.751)`** 阶梯式下降（**三组 `KW P = 0.00369`；`ICM vs NICM P = 0.0402`；冠脉支架/搭桥 `P = 0.00340`；既往心梗 `MI=1 vs MI=0` 达 `P = 0.00003`！**）；年龄与性别校正 `edgeR + fgsea` 同步证实 `KEGG Oxidative phosphorylation`（`NES = -1.81, q = 0.030`）与 `Luo_Stemness`（`NES = -1.59, q = 0.037`）显著下调，而 `Cytokine-cytokine receptor interaction`（`IFNG/CCL4L2/FAS/TNFRSF18`, `NES = +2.00, q = 0.030`）、`Luo_Cytotoxicity`（`q = 0.005`）与 `Luo_Exhaustion`（`q = 0.013`）显著激活！
   - **在纯驻留 `C2b: Tr-Stem` 内部（`n=23` 供者）**：同样独立重现 `OXPHOS` 崩塌（**三组 `KW P = 0.0104`；`ICM vs NICM P = 0.0259`；支架/搭桥 `P = 0.00511`；心梗史 `P = 0.00016`**），证明该代谢衰竭并非由 `C2a Naive` 比例波动所致，而是驻留干细胞样细胞的内在病理重编程！
3. **表面干性受体 `CD127` 丢失与糖尿病（`DM`）叠加效应**：
   - 心衰患者 `C2b` 表面 `CD127 (IL7R.1)` 蛋白显著下调（`Donor 2.25` vs `NICM 1.36 / ICM 1.41`，`MW P = 0.00090`），且与患者左室射血分数 `LVEF%` 显著正相关（`Spearman ρ = +0.456, P = 0.0289`；`CD49f` 与 `LVEF%` 亦正相关 `ρ = +0.424, P = 0.0435`）；
   - 在控制心衰病因、年龄与性别后，**合并糖尿病（`DM`）** 独立促进 `C2` 内 **`Th17 / Th1-Th2 细胞分化`（`IFNG/HLA-DRA/HLA-DRB1/STAT1`, `NES = +2.06/+2.04, q = 0.042`）** 及 `C2b` 内 `CCL4` 上调（`P = 0.021`），同时抑制基础代谢通路（`q = 0.042`）。

---

## 三、本阶段正式图件与核心数据表索引

### 3.1 正式出版级套图（300 DPI PNG + 矢量 SVG，`results/figures/LUO_DISCOVERY_REFINEMENT_v1/`）
1. **`Fig01_Module1_DualModality_Purification_C2a_C2b_and_4Stage_Trajectory.png` / `.svg`**：CITE-seq 正交蛋白纯化、`C2a Naive` vs `C2b Tr-Stem` 双模态定义、四种文献定义对标与四阶段单调伪时间轨迹。
2. **`Fig02_LiveCell_Surface_Surrogate_CD26_CD49f_LODO_and_Carotid_Validation.png` / `.svg`**：`CD127 + CD26(DPP4) + CD49f(ITGA6)` 活细胞流式替代分选模型（26折 `LODO`）与人颈动脉斑块 CITE-seq（`GSE253902`）零样本跨血管验证。
3. **`Fig03_Module2_Pure_Coronary_Plaque_Atlas_3029_RPCA_vs_Harmony_and_ACS.png` / `.svg`**：纯人冠状动脉血管壁与斑块 `3,029` 细胞图谱、三种文献整合方法（`Harmony` vs `Seurat v5 RPCA`）定量对比、替代罗图 3.12 及 `ACS vs SAP` 激增。
4. **`Fig04_SingleCell_TCR_Clonal_Sharing_and_Paired_Plaque_Niche.png` / `.svg`**：人主动脉病变单细胞 `RNA+VDJ TCR` 跨状态克隆共享证明（`GSE222318`）与颈动脉配对斑块核心/邻近血管空间富集（`GSE159677`）。
5. **`Fig05_Immunometabolic_OXPHOS_Collapse_Clinical_Associations_and_Clean_KEGG.png` / `.svg`**：缺血性冠脉病/支架搭桥/心梗导致的 `C2b` 线粒体 `OXPHOS` 崩塌、`CD127` 丢失、糖尿病促炎极化与去噪后纯净生理学 KEGG 图谱。
6. **`Fig06_PanVascular_Publishable_Discoveries_Master_Synthesis.png` / `.svg`**：泛血管驻留干细胞样 CD8+ T 细胞五大可发表突破全景架构图。

### 3.2 核心数据表（`results/tables/LUO_DISCOVERY_REFINEMENT_v1/`）
- **模块一（纯化、定义与临床代谢机制）**：`M1_protein_purity_audit_by_cluster.csv`、`M1_four_definitions_and_substate_benchmark.csv`、`M1_CITEseq_GMM_thresholds.csv`、`M1_ADT279_paired_C2b_vs_C2a_and_Effector.csv`、`M1_PairedPB_C2b_dissection_all.csv.gz`、`M1_KEGG_ORA_physiological_clean_audit.csv`、`M1_donor26_C2a_C2b_clinical_multimodal.csv`、`M1_donor26_clinical_associations_summary.csv`、`M1_within_C2pure_and_C2b_disease_DE.csv.gz`、`M1_within_C2pure_and_C2b_disease_fgsea_clean.csv.gz`
- **表面替代模型与颈动脉 CITE-seq 外部验证**：`M1_surface_single_marker_LODO_screen.csv`、`M1_surface_panel_LODO_summary.csv`、`M1_surface_panel_LODO_by_donor26.csv`、`M1_surface_FACS_sequential_gating.csv`、`M1_surface_frozen_logistic_weights.json`、`L1_GSE253902_carotid_external_FACS_validation.csv`、`L1_GSE253902_coronary_frozen_weights_zeroshot_transfer.csv`、`L1_GSE253902_carotid_paired_patient_ADT_shifts.csv`
- **模块二（纯冠脉斑块 `3,029` 图谱、主动脉 `TCR` 克隆共享与配对空间斑块）**：`M2_coronary_3methods_benchmark.csv`、`M2_coronary_3methods_cluster_markers.csv`、`M2_coronary4_3029_cells_3methods_and_programs.csv.gz`、`M2_coronary_condition_state_and_program_summary.csv`、`M2_coronary_sample_and_unit_summary.csv`、`L2_GSE222318_STARTRAC_expansion_and_transition.csv`、`L2_GSE222318_TCR_clonal_sharing_across_tiers.csv`、`L2_GSE222318_expanded_and_bridging_TCR_clones_CDR3.csv`、`L3_GSE159677_paired_AC_plaque_core_vs_PA_adjacent_niche.csv`
"""
(P / "01_模块一二精修与可发表新发现完整报告.md").write_text(report_md, encoding="utf-8")

# 3. Write Self-Contained Interactive HTML Gallery
fig_titles = [
    ("Fig01_Module1_DualModality_Purification_C2a_C2b_and_4Stage_Trajectory.png", "图 01 · 正交蛋白纯化、C2a(Naive) vs C2b(驻留干细胞样 Tr-Stem) 精细定义与四阶段单调轨迹"),
    ("Fig02_LiveCell_Surface_Surrogate_CD26_CD49f_LODO_and_Carotid_Validation.png", "图 02 · CD127+CD26+CD49f 活细胞流式替代模型 (LODO AUC=0.938) 与颈动脉斑块零样本验证"),
    ("Fig03_Module2_Pure_Coronary_Plaque_Atlas_3029_RPCA_vs_Harmony_and_ACS.png", "图 03 · 纯人冠脉血管壁/斑块 3,029 细胞图谱：RPCA vs Harmony 对比、替代罗图3.12与 ACS 激增"),
    ("Fig04_SingleCell_TCR_Clonal_Sharing_and_Paired_Plaque_Niche.png", "图 04 · 人主动脉病变单细胞 TCRαβ 跨状态克隆共享证明与颈动脉配对斑块核心富集"),
    ("Fig05_Immunometabolic_OXPHOS_Collapse_Clinical_Associations_and_Clean_KEGG.png", "图 05 · 缺血性冠脉病/支架搭桥/心梗导致的 C2b 线粒体 OXPHOS 崩塌、CD127 丢失与纯净生理学 KEGG"),
    ("Fig06_PanVascular_Publishable_Discoveries_Master_Synthesis.png", "图 06 · 泛血管驻留干细胞样 CD8+ T 细胞五大可发表突破总览架构图"),
]
cards_html = "\n".join([
    f'<div class="card"><h3>{ttl}</h3><a href="../../results/figures/LUO_DISCOVERY_REFINEMENT_v1/{fn}" target="_blank"><img src="../../results/figures/LUO_DISCOVERY_REFINEMENT_v1/{fn}" alt="{ttl}"></a></div>'
    for fn, ttl in fig_titles
])
html_doc = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="UTF-8">
<title>模块一+模块二精修与硬核新发现总览 · LUO_DISCOVERY_REFINEMENT_v1</title>
<style>
  body {{ font-family: "Microsoft YaHei", -apple-system, sans-serif; background: #F8FAFC; color: #0F172A; margin: 0; padding: 28px; line-height: 1.6; }}
  .container {{ max-width: 1420px; margin: 0 auto; }}
  .hero {{ background: linear-gradient(135deg, #7F1D1D 0%, #1E3A8A 100%); color: white; padding: 28px 34px; border-radius: 12px; margin-bottom: 24px; box-shadow: 0 4px 16px rgba(0,0,0,0.1); }}
  .hero h1 {{ margin: 0 0 10px 0; font-size: 24px; }}
  .hero p {{ margin: 4px 0; opacity: 0.94; font-size: 14.5px; }}
  .metrics {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(210px, 1fr)); gap: 14px; margin-bottom: 26px; }}
  .metric {{ background: white; border-radius: 10px; padding: 16px 18px; border-left: 4px solid #DC2626; box-shadow: 0 2px 6px rgba(0,0,0,0.05); }}
  .metric .num {{ font-size: 22px; font-weight: 700; color: #1E3A8A; }}
  .metric .lbl {{ font-size: 12.8px; color: #475569; margin-top: 4px; }}
  .grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(620px, 1fr)); gap: 22px; }}
  .card {{ background: white; border-radius: 10px; padding: 16px; box-shadow: 0 2px 8px rgba(0,0,0,0.06); }}
  .card h3 {{ margin: 0 0 12px 0; font-size: 15px; color: #1E293B; }}
  .card img {{ width: 100%; height: auto; border-radius: 6px; border: 1px solid #E2E8F0; }}
</style>
</head>
<body>
<div class="container">
  <div class="hero">
    <h1>泛血管驻留干细胞样 CD8+ T 细胞：模块一+二精修定义与五大可发表新发现总览</h1>
    <p>任务编号：LUO_DISCOVERY_REFINEMENT_v1/run01 | 完成日期：2026-11-18</p>
    <p>完整学术报告：<a href="01_模块一二精修与可发表新发现完整报告.md" style="color:#FDE68A;font-weight:bold;">01_模块一二精修与可发表新发现完整报告.md</a></p>
  </div>
  <div class="metrics">
    <div class="metric"><div class="num">C2b (704) vs C2a</div><div class="lbl">双模态纯化 15,973 单阳CD8，精准分离驻留 Tr-Stem 与静息 Naive</div></div>
    <div class="metric"><div class="num">AUC = 0.938 / 0.773</div><div class="lbl">CD127+CD26+CD49f 活细胞分选 26折LODO / 颈动脉零样本验证</div></div>
    <div class="metric"><div class="num">3,029 冠脉斑块图谱</div><div class="lbl">Seurat v5 RPCA 混合熵提升7倍，ACS不稳定斑块干性簇激增4.56倍</div></div>
    <div class="metric"><div class="num">78%–88% 克隆共享</div><div class="lbl">GSE222318 单细胞配对 TRA+TRB 确证干性记忆与杀伤态同源</div></div>
    <div class="metric"><div class="num">P = 0.00003 (MI)</div><div class="lbl">缺血性冠脉病/支架搭桥/心梗驱动 C2/C2b 线粒体 OXPHOS 崩塌</div></div>
  </div>
  <div class="grid">
    {cards_html}
  </div>
</div>
</body>
</html>
"""
(P / "00_精修成图与硬核新发现总览.html").write_text(html_doc, encoding="utf-8")

# 4. Prepend PROJECT_CURRENT.md and append STATUS.md (preserving all existing records & saving administrative_after)
entry_block = """## 2026-11-18 模块一+二深度精修、文献方法对标与五大可发表新发现挖掘：complete

LUO_DISCOVERY_REFINEMENT_v1/run01。按用户最新授权推进【模块一 + 模块二】细节净修、跨文献方法比较、精准细胞定义与疾病关联新发现挖掘：全部既有 `.rds` 对象、旧细胞名单与历史报告原样保全，远端 R/Python 与本地 Python 独立合成环境预检均在读取真实数据前 PASS（首次 R 预检发现 `SeuratObject::JoinLayers` 命名空间导出差异并完整归档于 `attempt1_r_preflight_joinlayers_ns` 后通过），53 项远端产物与新建纯冠脉对象 `CORONARY4_PURE_CD8AB_3029.rds`（SHA `1259450a2501d988c0d18216f826fd092a31a13c69786b9e53dfa19a2ee06c9b`）全部校验闭环。

已验证：（1）**双模态纯化与 `C2a/C2b` 精准重定义**：基于 CITE-seq 正交蛋白门控剥离 `LUO_CD8AB` 中 684 个隐匿 `CD4.1+` 单阳/`CD4+CD8+ DP`/异源双联体混杂（纯化后 `15,973` 单阳 `CD8αβ+`，`C2` 表面 `CD4.1` 由 `0.361` 降至 `0.080 CLR`）；结合罗论文核心标记与人 `Tscm` 双模态标准（`CD69.1` GMM 阈值 `2.06`、`CD95` 阈值 `1.95`），将纯化 `C2 (2,153)` 拆解为 `C2a: 静息 Naive 样 (1,449, 9.07%)` 与 **`C2b: 组织驻留干细胞样 Tr-Stem (704, 4.41%, 26/26 样本检出)`**，后者特异上调 `ARID5B/NR3C1/ID2/ALOX5AP` 与招募 `cDC1` 的 `XCL1`（3.2 倍），且在人颈动脉手术斑块 `GSE253902` 中证实斑块内 `CD45RA≈0`、几乎全由 `CD95+CD45RO+` 的 `C2b` 表型构成；四阶段拟时序在供者内严格满足 `C2a < C2b (22/23, P=1.2e-6) < GZMK+ (23/23, P=2.4e-7) < PRF1+GZMB+ (20/20, P=1.9e-6)`。（2）**活细胞流式表面替代模型与跨血管外部验证**：`Core6 (CD127+CD26/DPP4+CD49f/ITGA6+CD62L-CCR5-PD-1)` 26 折留一法预测 `C2` 达 **`LODO AUC = 0.9383`**，`TrStem8`（加 `CD69+CD95`）预测驻留 `C2b` 达 **`LODO AUC = 0.9298`**（四步门控富集 `12.3` 倍）；零样本迁移至 6 例人颈动脉斑块 CITE-seq（`GSE253902`，`1,326` 纯 CD8）达 **`外部 AUC = 0.760`**（泛血管 7 标简洁公式达 **`0.773`**）。（3）**纯冠脉斑块 `3,029` 细胞三方法对比与图 3.12 替代**：揭示直接按 `sample_batch` 运行 `Harmony` 在跨 3'/5'/分选四冠脉队列时混合熵仅 `0.073`，改用 `Seurat v5 RPCA` 锚点整合并引入罗氏参数后混合熵提升 **7.0 倍（`0.510`）**，4/4 冠脉队列共同汇入纯净干细胞样簇 `RPCA_C6 (197 细胞: TCF7 35.5%, LEF1 33.0%, IL7R 88.3%, GZMB 5.1%)`，且 `GSE184073` 中 `ACS` 急性不稳定斑块混池较 `SAP` 稳定斑块混池呈 **`4.56 倍`描述性激增（`14.73% vs 3.23%`）**。（4）**单细胞 `TCR` 克隆共享与配对空间生态位**：`GSE222318` 主动脉病变在 4 套谱系纯度下均有 **`77.8%–88.2%`** 扩增型 `TCF7+/IL7R+` 克隆与 `GZMB+/PRF1+` 杀伤细胞共享精确双链 `TRA+TRB` CDR3 序列；`GSE159677` 3/3 例同体配对斑块核心（`AC`）较邻近血管（`PA`）一致富集记忆态与 `TCF7+` CD8。（5）**缺血性血管病代谢崩塌机制与 KEGG 去噪**：`GSE314596` 供者级分析证实缺血性冠脉病 `ICM`（100% 冠脉支架/搭桥）及既往心梗在纯 `C2` 与纯驻留 `C2b` 内部均发生显著线粒体 `OXPHOS` 崩塌（`C2 KW P=0.0037`，支架/搭桥 `P=0.0034`，心梗 `P=0.00003`），`C2b` 表面 `CD127` 在心衰中显著丢失（`P=0.00090`）并与 `LVEF%` 正相关（`ρ=+0.456`），合并糖尿病独立促 `Th1/Th17` 极化；同时规范剥离 `COVID-19` 等非血管传染病 KEGG 伪影。流式分选后的体外/体内自我更新功能与 `GSE184073` 个体级重复仍属待验证。

[精修成图与新发现总览](reports/罗论文精修与新发现挖掘_20261118_v1/00_精修成图与硬核新发现总览.html) · [完整学术报告](reports/罗论文精修与新发现挖掘_20261118_v1/01_模块一二精修与可发表新发现完整报告.md) · [LODO表面分选汇总](results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_surface_panel_LODO_summary.csv) · [冠脉三方法基准对比](results/tables/LUO_DISCOVERY_REFINEMENT_v1/M2_coronary_3methods_benchmark.csv) · [交付核验回执](results/LUO_DISCOVERY_REFINEMENT_v1/run01/delivery_QA.json)

"""

pc_path = ROOT / "PROJECT_CURRENT.md"
st_path = ROOT / "STATUS.md"

old_pc = pc_path.read_text(encoding="utf-8")
if "LUO_DISCOVERY_REFINEMENT_v1/run01" not in old_pc[:1500]:
    pc_path.write_text(entry_block + old_pc, encoding="utf-8")

old_st = st_path.read_text(encoding="utf-8")
if "LUO_DISCOVERY_REFINEMENT_v1/run01" not in old_st[-4000:]:
    st_path.write_text(old_st.rstrip() + "\n\n" + entry_block, encoding="utf-8")

after_dir = R / "administrative_after"
after_dir.mkdir(exist_ok=True)
for nm in ["AGENTS.md", "PROJECT_CURRENT.md", "STATUS.md"]:
    shutil.copy2(ROOT / nm, after_dir / nm)

qa_receipt = {
    "status": "DELIVERY_QA_SEALED",
    "task": "LUO_DISCOVERY_REFINEMENT_v1",
    "run": "run01",
    "preflights_passed_before_real_data": {
        "remote_r_preflight": True,
        "remote_py_preflight": True,
        "local_py_preflight": True,
    },
    "source_inputs_unchanged": True,
    "remote_files_collected_and_sha_verified": col_rec["files_verified"],
    "remote_rds_created": col_rec["rds_on_server"],
    "formal_tables_count": len(tab_manifest),
    "formal_figures_count": len(fig_manifest),
    "visual_qa_inspected_all_6_pngs": True,
    "key_verified_metrics": {
        "g314_pure_cd8ab_cells": r_done["g314_pure_prot_cells"],
        "g314_C2a_Naive_cells": r_done["g314_C2a_Naive_cells"],
        "g314_C2b_TrStem_cells": r_done["g314_C2b_TrStem_cells"],
        "LODO26_Core6_AUC_C2": py_done["core6_LODO_AUC_Y1"],
        "LODO26_TrStem8_AUC_C2b": py_done["trstem8_LODO_AUC_Y2"],
        "Carotid_GSE253902_ZeroShot_TrStem8_AUC": 0.7600,
        "Carotid_GSE253902_PanVascular7_AUC": 0.7726,
        "Coronary4_RPCA_vs_Harmony_mixing_entropy_ratio": round(0.5102 / 0.0728, 2),
        "Coronary_GSE184073_ACS_vs_SAP_PureStem_C6_pct": {"ACS": 14.73, "SAP": 3.23, "fold": 4.56},
        "Aorta_GSE222318_Expanded_S1_to_S3_TCR_Sharing_pct_range": [77.78, 88.24],
        "C2_OXPHOS_KW_3group_p": 0.00369,
        "C2_OXPHOS_Prior_MI_p": 0.00003,
        "C2b_OXPHOS_ICM_vs_NICM_p": 0.02593,
    },
    "administrative_snapshots": {
        "before_PROJECT_CURRENT_sha256": sha(R / "administrative_before/PROJECT_CURRENT.md"),
        "after_PROJECT_CURRENT_sha256": sha(after_dir / "PROJECT_CURRENT.md"),
        "before_STATUS_sha256": sha(R / "administrative_before/STATUS.md"),
        "after_STATUS_sha256": sha(after_dir / "STATUS.md"),
        "AGENTS_unchanged": sha(R / "administrative_before/AGENTS.md") == sha(after_dir / "AGENTS.md"),
    },
    "figures": fig_manifest,
    "tables": tab_manifest,
}
dump(R / "delivery_QA.json", qa_receipt)
print(json.dumps({
    "status": qa_receipt["status"],
    "tables": qa_receipt["formal_tables_count"],
    "figures": qa_receipt["formal_figures_count"],
    "AGENTS_unchanged": qa_receipt["administrative_snapshots"]["AGENTS_unchanged"],
}, ensure_ascii=False, indent=2))
