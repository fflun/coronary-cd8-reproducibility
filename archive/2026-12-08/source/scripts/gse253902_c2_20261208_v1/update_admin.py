from common import *
import shutil,sys
stage=sys.argv[1]
snap=RUN/'source_snapshot'/stage;snap.mkdir(exist_ok=False)
if stage=='start':
 text='''## 2026-12-08 GSE253902六人C2对齐与CD127：已授权启动，预检完成

用户明确启动既有6人颈动脉队列的C2身份对齐与患者内实测CD127比较，并要求优先沿用已发表方法/代码及常规探索研究标准。已冻结独立方案：Seurat PCA-anchor label transfer，LogNormalize/HVG2000/PC30，完整T/NK竞争参考；继承现有1326个L_clear CD8入口，低置信度单列，不要求逐细胞全marker阳性。

已验证：本地Python/R合成预检通过，复用Seurat5.5.1和已有Python私有环境；远端原父对象SHA一致、独立导出45820细胞/13777基因。6份原始RNA+ADT与既有来源SHA、barcode配对一致；1326细胞，13762共有基因，CD127 CLR与旧证据最大误差<1e-5。当前正在进行RNA参考映射，尚无新C2/CD127比较结论。

计划与边界：先冻结RNA身份，再读取蛋白比较；以患者为单位，5细胞/状态沿用既有资格规则，>=8作补充。仅复用已有队列，不进行5有症状/1无症状临床检验，不改冠脉C2/旧结果，不重开GSE190570。新输出独立保存。

[冻结方案](results/GSE253902_C2_CD127_20261208_v1/run01/plan.json) · [运行目录](results/GSE253902_C2_CD127_20261208_v1/run01)

'''
else:raise ValueError(stage)
rec=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=ROOT/name;old=p.read_bytes();shutil.copy2(p,snap/name)
 if name=='PROJECT_CURRENT.md':p.write_bytes(text.encode('utf-8')+old)
 else:
  with p.open('ab') as f:f.write(('\n\n'+text).encode('utf-8'))
 rec.append(dict(path=name,before=sha(snap/name),after=sha(p),scope='administrative task state only'))
dump(RUN/(stage+'_administrative_receipt.json'),rec)
