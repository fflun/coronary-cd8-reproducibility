from common import *
import shutil
assert json.loads((RUN/'delivery_QA.json').read_text(encoding='utf-8'))['status']=='PASS'
entry='''## 2026-12-06 完整 C2 的 CD127 患者级临床对照与稳健性：计算完成

已验证：`C2_CD127_STATE_SPECIFICITY_20261206_v1/run01` 在任务私有依赖完成合成数据预检后，复用冻结15,973个CD8/2,153个C2，完成5供体、20心衰的患者级蛋白对照、同患者GZMK参照、临床/技术协变量、留一人、组成和归一化敏感性。完整C2旧精确秩和P=0.04235复现，但均值Welch P=0.09467；主检验C2−GZMK差值的HF−Donor效应−0.43487，95%CI[−0.78982,−0.07993]，Welch P=0.02313、53,130次穷举置换P=0.03230。独立base R复算一致。61项既有输入/来源文件SHA-256保全；28份表、4组PNG/SVG/PDF图和网页/中文报告独立保存。未改细胞入口、正式注释、旧结果或旧PPT；未启动新队列或服务器任务。

待验证：统一C2内A/B组成后的相对差异P=0.16696；全来源同型背景调整P=0.09754，历史CD8 q95调整P=0.02121。主要方向有支持，但供体仅5名、组成及背景影响尚未充分区分；不能写成已确定的C2特异性IL-7功能缺陷。完整C2为主，C2b只作补充；本次是同队列探索，非独立生物学复现。

计划：优先独立、统一取材和处理的冠脉供者验证CD127；再按身份确认和活细胞可得性设计IL-7响应实验。本轮未实施湿实验或新队列研究。

[四张图与结果入口](reports/C2_CD127患者级对照_20261206_v1/00_CD127结果入口.html) · [完整结果](reports/C2_CD127患者级对照_20261206_v1/结果与解释.md) · [方法来源与适配](reports/C2_CD127患者级对照_20261206_v1/方法对齐与复现记录.md) · [交付核验](results/C2_CD127_STATE_SPECIFICITY_20261206_v1/run01/delivery_QA.json)

'''
records=[]
for name,mode in [('PROJECT_CURRENT.md','prepend'),('STATUS.md','append')]:
 path=ROOT/name;old=path.read_bytes()
 if entry.splitlines()[0].encode('utf-8') in old:continue
 backup=RUN/'source_snapshot'/('before_completed_stage_'+name)
 assert not backup.exists();shutil.copy2(path,backup)
 bom=b'\xef\xbb\xbf' if old.startswith(b'\xef\xbb\xbf') else b''
 body=old[len(bom):]
 new=bom+entry.encode('utf-8')+body if mode=='prepend' else old+b'\n\n'+entry.encode('utf-8')
 path.write_bytes(new)
 records.append({'file':str(path),'operation':mode,'before_sha256':sha(backup),'after_sha256':sha(path),'backup':str(backup),'administrative_only':True})
if records:dump(RUN/'administrative_update_receipt.json',records)
qa=json.loads((RUN/'delivery_QA.json').read_text(encoding='utf-8'))
qa['administrative_updates']='PROJECT_CURRENT prepended and STATUS appended; snapshots and before/after hashes saved separately from frozen scientific inputs'
dump(RUN/'delivery_QA.json',qa)
files=[*TAB.glob('*.csv'),*FIG.glob('*'),*REP.glob('*'),*Path(__file__).parent.glob('*.py'),*Path(__file__).parent.glob('*.R')]
dump(RUN/'delivery_manifest.json',[{'path':str(f),'bytes':f.stat().st_size,'sha256':sha(f)} for f in files if f.is_file()])
print('Administrative completion recorded; scientific inputs unchanged.')
