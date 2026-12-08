from pathlib import Path
import sys,json,hashlib,shutil
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_SAMPLE_UPSTREAM_v1/run01'
stage=sys.argv[1]
texts={
'preflight':'已固定8个代表sample_batch/5595个既有CD8细胞，3条路线为LOCAL、GLOBAL_PCA、GLOBAL_HARMONY。环境包加载与服务器资源检查通过，合成数据完整链预检已启动；尚未读取真实父对象进行本轮计算。预算4CPU/24GiB，两个worker各单线程，保留入口和正式注释。',
'compute':'合成数据预检完成并通过：两个240细胞样本的HVG2000/PCA30/3路线邻居聚类及双worker UMAP链路均可执行。正式计算已启动，固定8样本5595细胞，每样本独立上游及全局PCA/Harmony对照；不修改正式注释、细胞名单或旧对象。',
'complete':'8个代表sample_batch/5595个既有细胞的独立上游对照及24套固定参数UMAP已完成。实际从各样本counts重新计算HVG2000、Scale、PCA30，另以全局PCA/Harmony同样本坐标重建图和UMAP。独立路线主体仍相连；LOCAL到全局PCA的样本内k20邻居重叠中位数30.63%，全局PCA到Harmony为81.34%，不支持把整体拥挤主要归因于Harmony。4/5可评估主来源样本C7/C9边界在Harmony后有所减弱；4个主来源sample_batch独立路线支持TCF7/LEF1/CCR7同时描述性富集，非功能身份或跨队列认证。深度关联仍在，生物/技术连续性贡献待验证。5PNG/5PDF、marker及完整参数独立交付，父对象/counts及输入保全，正式注释与入口未改。第三步状态整理尚未启动。'}
assert stage in texts
if stage=='compute':assert (RUN/'launch_compute.json').exists()
if stage=='complete':assert json.loads((RUN/'delivery_QA.json').read_text(encoding='utf-8'))['status']=='PASS'
out=RUN/('administrative_'+stage);out.mkdir(exist_ok=False)
manifest=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=ROOT/name;b=p.read_bytes();(out/(name+'.before')).write_bytes(b)
 text='\n## 2026-10-26 代表样本独立上游对照：'+stage+'\n\nLUO_SAMPLE_UPSTREAM_v1/run01：'+texts[stage]+'\n\n[设计与参数](reports/代表样本独立上游对照_20261026_v1/设计与参数.md)'
 if stage=='complete':text+=' · [结果入口](reports/代表样本独立上游对照_20261026_v1/00_对照结果.html)'
 text+='\n\n'
 old=b.decode('utf-8-sig');p.write_text(text+old if name=='PROJECT_CURRENT.md' else old+text,encoding='utf-8')
 manifest.append(dict(path=name,before_sha256=hashlib.sha256(b).hexdigest(),after_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),administrative_only=True))
(out/'manifest.json').write_text(json.dumps(manifest,indent=2));print('ADMIN_RECORDED',stage)
