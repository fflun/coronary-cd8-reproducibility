from pathlib import Path
import json,shutil,subprocess,sys
from transport import ROOT,RUN
d=json.loads((RUN/'preflight_status01.json').read_text());p=json.loads(d['preflight.json']);assert p['status']=='PREFLIGHT_PASS' and json.loads(d['preflight_exit.json'])['exit_code']==0
(RUN/'preflight_verified.json').write_text(json.dumps(p,indent=2),encoding='utf-8')
snap=RUN/'administrative_preflight_pass';snap.mkdir()
for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,snap/n)
q=ROOT/'PROJECT_CURRENT.md';s=q.read_text(encoding='utf-8').replace('当前为环境准备；配置与范围记录于','模拟预检已通过（6组UMAP、两进程、样本聚合与独立数值检查），正式诊断启动；配置与范围记录于',1);q.write_text(s,encoding='utf-8')
with (ROOT/'STATUS.md').open('a',encoding='utf-8') as f:f.write('\n\n## 2026-10-23 LUO_SEPARATION_DIAG_v1 环境预检通过\n\n复用Seurat5.6.0/Harmony2.0.5/Python UMAP0.5.12环境，6组模拟UMAP两进程运行及R样本聚合独立核验通过，未读真实RDS。正式阶段依次计算Harmony前后/分来源样本结构、8对相邻簇的样本内marker描述对比、6组全局UMAP及足量来源/样本独立嵌入。总4CPU/24GiB，UMAP2worker各1线程。\n')
r='/home/data/t130627/coronary_Tcell/atlas/results/LUO_SEPARATION_DIAG_v1/run01'
spec=dict(label='launch_analysis01',phase='analysis',requires=['preflight.json'],files={},command=['/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python','analysis.py',r])
path=RUN/'stage_analysis.json';path.write_text(json.dumps(spec,indent=2),encoding='utf-8')
subprocess.run([sys.executable,str(Path(__file__).with_name('stage_job.py')),str(path)],check=True)
