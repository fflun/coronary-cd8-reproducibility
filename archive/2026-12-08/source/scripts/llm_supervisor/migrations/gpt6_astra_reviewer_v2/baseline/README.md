# 血管疾病单细胞测序项目

本目录是本项目的唯一主工作区，用于研究不同血管疾病中干细胞样 CD8+ T 细胞的来源、状态转换及作用机制。

## 工作方式

- 两个对话：指导/验收 vs 干活。说明见 `reports/工作方式.md`。
- 所有入口以 `STATUS.md` 最上节与服务器 `coronary_Tcell/atlas/` 为准，不要用聊天转述当真相。
- 给老师看的正式注释是 atlas reviewed-v1；`revision_v6` 是分队列审计底稿。

## 目录

- `STATUS.md`：当前做到哪一步（最上几节是现行口径）。
- `reports/`：现行说明；历史审计在 `reports/archive/`。
- `results/tables/`：现行正式表；过程稿在 `results/tables/archive/`。
- `results/figures/`：正式图件。
- `scripts/revision_v6/`：现行注释流水线；`revision_v4/`、`revision_v5/` 为历史脚本。
- `scripts/GSE314596/`、`GSE218166/`、`four_dataset/`：早期单队列/四数据集脚本。
- `config/paths.R`：本地/服务器路径。
- `data/`：大型对象不进 Git；实际 RDS 在服务器 `coronary_Tcell/`。
- `references/`：核心论文。
- `logs/`：运行日志。
- `tmp/`、`work/`：临时与探索性材料，不作为正式结果。

现行图谱：服务器 `coronary_Tcell/atlas/`（reviewed-v1）。分队列审计：`reports/revision_v6_annotation.md`。stem-like 严口径仍只认 GSE314596 的 **664**（尚未在联合 T 上重做）。

## 重要原则

1. “Gemini 对话中声称完成”不等于“已由文件验证完成”。
2. 统计推断以样本/供体为生物学重复，不能把单个细胞当作独立重复。
3. 疾病与对照比较应尽可能使用同组织、同物种并具有明确样本级 metadata 的数据。
4. 不在聊天、脚本或版本库中保存密码、密钥或服务器凭据。
