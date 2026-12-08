from pathlib import Path
import json,subprocess,sys
from transport import ROOT,RUN
r='/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01'
spec=dict(label='launch_comparison01',phase='comparison',requires=['numeric_complete.json','compute_exit.json'],files={'compare_metrics.py':'scripts/luo_upstream_v1/compare_metrics.py'},command=['/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python','compare_metrics.py',r])
p=RUN/'stage_comparison.json';p.write_text(json.dumps(spec,indent=2),encoding='utf-8')
subprocess.run([sys.executable,str(Path(__file__).with_name('stage_job.py')),str(p)],check=True)
