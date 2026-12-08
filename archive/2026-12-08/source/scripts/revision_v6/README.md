# scripts/revision_v6

现行注释流水线（只写 `coronary_Tcell/revision_v6/` 和新表，不覆盖作者/v4 RDS）。

| 脚本 | 作用 | 是否再跑 |
|---|---|---|
| `00_lib.R` | 共享 QC、DoubletFinder v5、注释规则 | 被 01–03 调用 |
| `01_standalone_GSE131778.R` | GSE131778 单队列抽 T | 对象已在服务器 |
| `02_standalone_from_tissue.R` | 184073 / 198750 / 317680 | 对象已在服务器 |
| `03_GSE218166_cell_level.R` | 218166 细胞级抢救 | 对象已在服务器 |
| `04_combine_six_official.py` | 已废止，勿覆盖正式表 | 否 |
| `05_freeze_stemlike_664.py` | 冻结 664 | 已完成 |
| `06_qc_stemlike664.R` | 664 质量复核（服务器） | 已完成 |
| `07_fix_annotation_tables.py` | 审计修补（已应用到正式表） | **不要再跑** |
| `08_promote_v7_and_organize.py` | 曾把 v7 并回 v6 | 一次性，已完成 |

服务器对象：`/home/data/t130627/coronary_Tcell/revision_v6/objects/`
