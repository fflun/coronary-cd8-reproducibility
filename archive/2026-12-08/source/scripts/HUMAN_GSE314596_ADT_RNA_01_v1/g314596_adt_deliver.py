import json,shutil,datetime
from pathlib import Path
from g314596_adt_control import W,ROOT,sha,put
dest=ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1';scripts=ROOT/'scripts/HUMAN_GSE314596_ADT_RNA_01_v1'
assert not dest.exists() and not scripts.exists(),'Do not overwrite an existing task'
man=json.loads((W/'DELIVERY_MANIFEST.json').read_text(encoding='utf8'));assert json.loads((W/'FINAL_COMPLETION.json').read_text())['status']=='THREE_AUTHORIZED_STEPS_COMPLETE'
for x in man['files']:assert sha(W/x['path'])==x['sha256'],x['path']
shutil.copytree(W,dest);shutil.copytree(W/'code',scripts)
for x in man['files']:assert sha(dest/x['path'])==x['sha256'],x['path']
assert sha(dest/'DELIVERY_MANIFEST.json')==sha(W/'DELIVERY_MANIFEST.json')
flat=[]
for n in ['01_ADT_PANEL_AND_MATCHING.md','02_PROTEIN_PHENOTYPES.md','03_RNA_PROTEIN_PROGRAMS.md']:
 q=ROOT/'reports'/('HUMAN-GSE314596-ADT-RNA-01_'+n);assert not q.exists();shutil.copy2(dest/'reports'/n,q);flat.append(str(q))
status=ROOT/'STATUS.md';before=status.read_bytes();status_hash=sha(status)
entry='\n\n## 2026-10-17 HUMAN-GSE314596-ADT-RNA-01 三项完成\n\n'+str(dest)+'\n\nADT279抗体/150339源细胞已实际读取；四关键抗体及9同型对照齐全；冻结13330 CD8/26样本逐键配对通过，ABCU=1295/1624/5114/5297。cluster6=1435独立分母。完成连续蛋白、九门控方案及未解析保留、固定RNA程序对应和全部患者趋势。61项独立Python检查、闭式区间核验、脚本语法及图表检查通过；中间失败/修复保留于IMPLEMENTATION_AND_VALIDATION。完整交付见README与FINAL_COMPLETION。未改冻结输入或PROJECT_CURRENT，未重跑已有RNA验证，未开始临床关联/轨迹/TCR/ATAC。到第三项停止。\n'
with status.open('ab') as h:h.write(entry.encode('utf8'))
assert status.read_bytes().startswith(before)
receipt=dict(status='DELIVERED_VERIFIED',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),workspace=str(W),project_results=str(dest),project_scripts=str(scripts),reports=flat,manifest_sha256=sha(dest/'DELIVERY_MANIFEST.json'),copied_files=len(man['files'])+1,status_before_sha256=status_hash,status_after_sha256=sha(status),project_current_modified=False)
put(Path(__file__).parent/'HUMAN_GSE314596_ADT_RNA_01_delivery_receipt.json',receipt)
print(json.dumps(receipt,ensure_ascii=False,indent=2))
