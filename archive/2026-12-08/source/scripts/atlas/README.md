# 冠状动脉图谱（atlas）

给老师看的正式注释是 **reviewed-v1**，不是 `major_type_auto` / `subtype_auto`。

Primary whole-tissue atlas = 四队列 10x/CITE 整合。

## 进组织比例分母

GSE314596、GSE131778、GSE198750、GSE317680。Harmony 批次 = 数据集_样本。

## 不进组织比例分母

- GSE184073：CD45+。T 进联合 T 层（clean singlet）。
- GSE218166：plate-seq。只映射到 reviewed-v1，不普通 Harmony 混入。

## 已完成

1. `01` 四队列整合  
2. `03` / `03b` 诊断 + 大类 reviewed-v1  
3. `04` 样本级组成（reviewed 标签，保留 0%）  
4. `02` / `02b` / `02c` 联合 T + 亚型 reviewed-v1  
5. `05` GSE218166 映射到 reviewed 大类和 T 亚型  

## 未开始

从联合 T reviewed-v1 锁定 CD8，再做 GSE314596 严口径 stem-like。新结果写新文件，不覆盖 `atlas_*reviewed_v1*`。
