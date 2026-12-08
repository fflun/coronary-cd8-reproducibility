from pathlib import Path
import json,shutil,subprocess,sys
from transport import ROOT,RUN
r='/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01'
status=json.loads((RUN/'preflight_status01.json').read_text())
pre=json.loads(status['preflight.json'])
assert pre['status']=='PREFLIGHT_PASS' and json.loads(status['preflight_exit.json'])['exit_code']==0
(RUN/'preflight_verified_local.json').write_text(json.dumps(pre,indent=2),encoding='utf-8')
snap=RUN/'administrative_preflight_pass';snap.mkdir(exist_ok=False)
for name in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/name,snap/name)
p=ROOT/'PROJECT_CURRENT.md';s=p.read_text(encoding='utf-8')
s=s.replace('当前为环境准备，尚未读取科学RDS或运行正式计算。','环境已完成实际合成全链预检（PREFLIGHT_PASS，240个模拟细胞；配置与脚本SHA绑定），现在进入正式计算。')
p.write_text(s,encoding='utf-8')
with (ROOT/'STATUS.md').open('a',encoding='utf-8') as f:f.write('\n\n## 2026-10-23 LUO_UPSTREAM_RECOMPUTE_v1 环境预检通过\n\nSeurat5.6.0任务私有库、Harmony2.0.5和Python UMAP0.5.12已通过240细胞模拟完整链路，含NN/SNN语义、归一化独立检查、保存读回；未读取真实研究对象。环境安装缺RcppThread问题已通过官方2.4.0任务私有安装解决，失败与修复证据保留。正式阶段使用完全相同脚本及配置，固定16323 KEEP细胞。回执：results/LUO_UPSTREAM_RECOMPUTE_v1/run01/preflight_verified_local.json。\n')
files={'inputs/'+p.name:str(p.relative_to(ROOT)) for p in (RUN/'inputs').iterdir()}
spec=dict(label='launch_compute01',phase='compute',requires=['preflight.json'],files=files,command=['/usr/local/bin/Rscript','pipeline.R','compute',r])
sp=RUN/'stage_compute.json';sp.write_text(json.dumps(spec,indent=2,ensure_ascii=False),encoding='utf-8')
subprocess.run([sys.executable,str(Path(__file__).with_name('stage_job.py')),str(sp)],check=True)
