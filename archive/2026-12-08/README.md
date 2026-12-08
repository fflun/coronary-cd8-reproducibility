# 血管疾病 Stem-like CD8 项目代码归档

日期：2026-12-08。原项目为 Windows 本地“单细胞测序”工作目录。本备份保留源目录相对路径，文件统一位于 `source/` 下。

## 从哪里开始找

| 分析内容 | 主要代码入口 |
|---|---|
| C2 的 CD127 蛋白及内部参照分析 | [c2_cd127_20261206_v1](source/scripts/c2_cd127_20261206_v1/) |
| CD127 与 RNA 状态联合比较 | [c2_cd127_rna_coupling_20261208_v1](source/scripts/c2_cd127_rna_coupling_20261208_v1/) |
| 外部细胞因子刺激参考、pseudobulk 与 GSEA | [c2_stimulus_20261208_v1](source/scripts/c2_stimulus_20261208_v1/) |
| 外部颈动脉 C2 与蛋白表型映射 | [gse253902_c2_20261208_v1](source/scripts/gse253902_c2_20261208_v1/) |
| CosMx 空间参考映射 | [cosmx_reference_20261207_v1](source/scripts/cosmx_reference_20261207_v1/) |
| GSE309462 阶段 B 身份与患者覆盖 | [gse309462_c2_stage_b_20261208_v1](source/scripts/gse309462_c2_stage_b_20261208_v1/) |
| GSE253903 阶段 B 身份与患者覆盖 | [gse253903_c2_stage_b_20261208_v1](source/scripts/gse253903_c2_stage_b_20261208_v1/) |
| 罗论文方法对照、上游、聚类和历史探索 | [全部 scripts](source/scripts/) 中的 `luo_*` 与 `atlas/` |
| 冻结运行中的历史代码副本 | [results](source/results/) |
| 审计、报告生成及工具 | [audit](source/audit/)、[reports](source/reports/)、[tools](source/tools/) |

最新两个队列的阶段 B 已结束；本归档不改变既定停点，不授权或执行阶段 C。代码的存在不代表相应科学假说已验证，也不代表全部历史脚本都是当前推荐入口。

## 包含与排除

共 4,174 份源代码及配套文件，按原路径保留：scripts 2,068，results 内代码/配置 1,870，reports 内代码/配置 214，audit 12，references 内代码 5，exploratory 2，tools 2，config 1。

保留 Python、R、Shell、PowerShell、前端代码、Notebook，以及识别到的运行配置、依赖声明和第三方许可文件。实际环境版本应以相应任务的环境记录、依赖文件和代码为准；本次没有升级环境或重新执行科学计算。

不归档原始 counts 文件、Seurat/RDS 对象、H5/H5AD 对象、压缩数据包、临床源表、图件、安装包与依赖缓存。本快照是源代码备份；单独下载它不等于获得可立即全链复算的数据包，运行时仍需原有数据、冻结参考、相应依赖及路径配置。

## 导出处理与完整性

- [source_manifest.csv](provenance/source_manifest.csv) 记录每个文件的原路径、原始 SHA-256、导出 SHA-256、大小、导出状态和处理说明。
- 4,132 份文件与本地原始字节完全一致。34 份 Notebook 统一在导出副本中清除输出、执行计数、附件和非必要元数据，其中 1 份原本已经符合要求、字节未变。
- 9 份历史启动脚本带有内嵌 Base64 载荷。可以与已审查独立源文件按 SHA-256 对上的代码载荷保留；其余不透明载荷改为 `LOCAL_PAYLOAD_OMITTED_RESTORE_FROM_ORIGINAL`，避免随代码带入表格或其他数据。这些启动脚本需要从本地原件恢复载荷后才可使用，不能直接当作完整可执行程序。
- 上述处理全部发生在备份副本；没有修改原科学脚本、细胞名单、正式注释或结果。清单中带 `embedded_base64_payload_omitted` 的条目列出了被移除载荷的 SHA-256。
- 凭据模式扫描未检出需进一步处理的内容。该检查用于降低误传风险，不替代后续公开发布前的审阅。

第三方代码保留原作者声明；本备份不重新授权第三方作品。仓库保持私有，不添加未经确认的统一开源许可证。
