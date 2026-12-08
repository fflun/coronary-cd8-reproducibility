from common import *
import sys
phase=sys.argv[1]
if phase=='start':
 msg='## 2026-12-08 GSE309462阶段B：已授权执行，环境与3999入口核验通过\n\n已验证：用户已验收阶段A并选定本队列，仅授权身份映射与逐患者覆盖验收。Python/R合成预检通过；12原始包SHA一致，3999 core逐键一致；全T/NK13777基因参考、实际共有13769。一个worker、内部2线程、最多4CPU、本地10GiB预算，分支顺序执行。\n\n计划：固定参数全T/NK竞争与条件15973 CD8（C2=2153）映射，固定留出回测；匿名锁定8/10门槛之后仅连接组别核人数。待验证：C2/GZMK身份、覆盖、两组各4患者资格。阶段C未授权且未启动；不做症状表达差异、程序差异或富集。\n\n[任务书](reports/tasks/GSE309462_C2_STAGE_B_20261208_v1.md) · [运行目录](results/GSE309462_C2_STAGE_B_20261208_v1/run01)\n\n'
else:
 msg=(REP/'project_current_entry.md').read_text(encoding='utf-8')
receipt=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=ROOT/name;before=sha(p);raw=p.read_bytes()
 if name=='PROJECT_CURRENT.md':p.write_bytes(msg.encode('utf-8')+raw)
 else:
  with p.open('ab') as f:f.write(('\n\n'+msg).encode('utf-8'))
 receipt.append(dict(path=name,before_sha256=before,after_sha256=sha(p),administrative_only=True))
dump(RUN/(phase+'_administrative_receipt.json'),dict(time=now(),files=receipt,scientific_inputs_changed=False))
