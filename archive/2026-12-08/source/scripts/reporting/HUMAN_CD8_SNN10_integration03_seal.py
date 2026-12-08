"""Seal reviewed v3 writing artifacts, preserving scientific sources."""
from pathlib import Path
import csv,json,hashlib,shutil
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];TAG='HUMAN-CD8-SNN10-MAINFIG-RESULTS-INTEGRATION-01'
OUT=ROOT/'reports'/f'{TAG}_v3';FIG=ROOT/'results/figures'/f'{TAG}_v3'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
assert not (OUT/'output_manifest.csv').exists()
r=json.loads((OUT/'layout_receipt.json').read_text(encoding='utf-8'))
assert len(r['sources'])==110 and all(sha(ROOT/s['path'])==s['sha256'] for s in r['sources'])
qa=dict(status='WRITING_AND_LAYOUT_COMPLETE',time=datetime.now(timezone.utc).isoformat(),scientific_analysis=False,source_files_unchanged=110,executed_package_verified=75,frozen_inputs_verified=18,figure_pages_rendered=12,text_pages_rendered=10,visual_review='All rendered pages inspected via contact sheets and full Figure 2 view; original panels complete, labels/legends/numbers readable with supplied enlargement pages, no visible clipping or missing glyphs.',old_v2_current_status='Excluded current PROJECT_CURRENT value from old v2 manifest: declared point-in-time administrative row, not scientific drift.',new_memory_evidence='Weak positive aggregate trend against group3, unstable against group0; residual depth retained.',skills_influence='Evidence-first bilingual Results retained same terminology; validation distinguished historical and current layers and nominal/Holm/Bonferroni/BH P values; full original charts embedded rather than redrawing scientific data.')
dump(OUT/'delivery_qa.json',qa)
(OUT/'交付与核验说明.md').write_text('''# v3交付与核验

本轮已正式接收深度记忆比较为ACCEPT WITH LIMITATIONS / CLOSED，并整合主图及Results。未重算统计/分数，未读RDS或连接服务器。旧v2及执行包不覆盖。

- 执行包75/75文件bytes/hash、18/18冻结输入通过；复用既有独立数值QA，未重新进行科学检验。
- v2 manifest中43项非行政文件一致；另1项PROJECT_CURRENT为当时行政快照，不要求与现行值相同。
- v3引用110个源文件全部保持原hash；图1/3、A/B/C放大页、S1–S4为字节一致复制。新图2D/S5由原PNG等比例完整嵌入，不修改数据。
- 12页图集、10页Results已全部渲染并检查；图2有A–D放大页供阅读，主图总览不替代完整原图。中英文数字、图注和14个相对链接核对通过。
- 没有新的显著性、疾病或身份结论。保留对群3弱正向但未显著、对群0不稳定、残余深度及来源限制。

学术写作与验证工作流只影响文字/图层组织：区分原14位、同供者原值、共同范围，区分几类P值和同源/跨研究证据。没有增加科学门槛。

当前PROJECT_CURRENT已更新并保存旧快照；STATUS不改。下一步建议仅完善Discussion和文献差异定位，本轮不执行。
''',encoding='utf-8')
shutil.copy2(ROOT/'PROJECT_CURRENT.md',OUT/'PROJECT_CURRENT_at_delivery.md')
log=ROOT/'logs'/f'{TAG}_v3_writing.log'
log.write_text('\n'.join([qa['time'],qa['status'],'Controller: ACCEPT WITH LIMITATIONS / CLOSED','75 execution artifacts,18 frozen inputs verified;110 integration sources unchanged','Old v2 PROJECT_CURRENT is administrative snapshot, not current scientific input','12 figure pages and10 text pages rendered/visually reviewed','No new scientific tests, expression reads, scores or server operations','Nature-writing: targeted evidence-first edits; validate-data: claim and source alignment; PDF: render verification','Stopped: no downstream task started'])+'\n',encoding='utf-8')
files=[p for p in OUT.rglob('*') if p.is_file() and p.name not in ['output_manifest.csv','manifest_verification.json']]+list(FIG.glob('*.pdf'))+[ROOT/'reports/HUMAN-GSE314596-SNN10-DEPTH-MEMORY-COMPARISON-01_controller_acceptance.md',*sorted((ROOT/'scripts/reporting').glob('HUMAN_CD8_SNN10_integration03*.py')),log]
rows=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in files]
assert len({r['path'] for r in rows})==len(rows)
with (OUT/'output_manifest.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(rows)
assert all((ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256'] for r in rows)
dump(OUT/'manifest_verification.json',dict(status='PASS',files=len(rows),manifest_sha256=sha(OUT/'output_manifest.csv'),self_exclusion='Manifest and verification receipt excluded; current status captured as snapshot, not mutable root file.'))
print(json.dumps(dict(status=qa['status'],files=len(rows)),ensure_ascii=False))
