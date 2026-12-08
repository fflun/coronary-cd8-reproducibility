"""Summarize existing label joins and completed input audit; no inference."""
from pathlib import Path
import csv,json,hashlib,shutil,collections,datetime
B=Path(__file__).resolve().parents[1];R=B/'results/HUMAN_CD8_GSE196943_INPUT_AUDIT_01_v1'
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def table(name,rows):
 with (R/'tables'/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
c=json.loads((R/'receipts/COMPLETE.json').read_text());assert c['status']=='INPUT_AUDIT_COMPLETE'
cells=read(R/'tables/cell_keys.csv');keys={x['barcode'] for x in cells};samples=read(R/'tables/sample_counts.csv')
labelstats=[];protected=[]
for name in ['revision_v5_CD8_annotation_final.csv','revision_v5_Tcell_annotation_final.csv']:
 p=B/'results/tables/archive/revision_v5'/name;rows=[x for x in read(p) if x['dataset']=='GSE196943']
 labelstats.append(dict(source=str(p.relative_to(B)),rows=len(rows),unique_barcode=len({x['barcode'] for x in rows}),exact_original_barcode_matches=sum(x['barcode'] in keys for x in rows),nonempty_patient_fields=sum(bool(x['sampleID']) for x in rows),old_keep=sum(x['keep_for_type_analysis']=='TRUE' for x in rows),old_stemlike_v5=sum(x.get('stemlike_v5')=='TRUE' for x in rows),valid_current_AB_labels=0,status='NOT_TRACEABLE_OLD_ANNOTATION_NOT_CURRENT_ENTRY'))
 protected.append(dict(path=str(p.relative_to(B)),sha256=sha(p)))
table('old_label_join_audit.csv',labelstats)
meta=(R/'sources/GSE196943_metadata.txt').read_text(encoding='utf-8');official={}
for block in meta.split('^SAMPLE = ')[1:]:
 lines=block.splitlines();gsm=lines[0].strip();title=next(x.split(' = ',1)[1] for x in lines if x.startswith('!Sample_title = '));official[title]=gsm
assert set(official)=={x['sample'] for x in samples}
for x in samples:
 x.update(GEO_sample=official[x['sample']],atlas_donor_id=f"{ord(x['patient'])-64}_Chowdhury",overlap_flag='ATLAS_CONFIRMED_OVERLAP_WITH_WIRKA' if x['patient'] in ['H','I'] else 'NOT_FLAGGED_BY_ATLAS_NOTICE_NOT_INDEPENDENTLY_CLEARED')
table('sample_input_readiness.csv',samples)
genes={x['gene'] for x in read(R/'tables/gene_inventory.csv')}
aliases=[dict(frozen_symbol=a,legacy_symbol=b,frozen_exact_present=a in genes,legacy_present=b in genes,action='NO_ALIAS_REPLACEMENT_APPLIED; requires explicit version mapping before inference') for a,b in [('MARCHF1','MARCH1'),('WARS1','WARS'),('TENT5A','FAM46A')]]
table('legacy_symbol_candidates.csv',aliases)
sources=[dict(id='GEO',url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196943',local='sources/GSE196943_metadata.txt',status='Existing official SOFT cache read; live landing page recaptcha, not bypassed'),dict(id='ATLAS_README',url='https://github.com/heiniglab/reproducibility-plaque-atlas',local='',status='Read 2026-10-19; changelog 2025-10-27: donors 8/9 overlap Wirka and removed from updated atlas'),dict(id='ATLAS_PREPROCESS',url='https://github.com/heiniglab/reproducibility-plaque-atlas/blob/main/notebooks/1_preprocessing.ipynb',local='',status='Read 2026-10-19; explicit A-L to 1-12 mapping; duplicate-key warning; uncorrected_counts and rounded decontX stored separately. Read only, not executed/copied as analysis code')]
table('sources.csv',sources)
inventory=[]
probe=json.loads((R/'receipts/REMOTE_ASSET_PROBE.json').read_text())
for x in probe['files']+probe['objects']:inventory.append(dict(location='remote',path=x['path'],bytes=x['bytes'],read_level='FULL_STREAM_INPUT_QA' if x['path']==c['path'] else 'STAT_ONLY_NOT_LOADED',role='original_count_source' if x['path']==c['path'] else 'existing_asset_not_current_annotation'))
for p in [R/'sources/GSE196943_metadata.txt',B/'results/tables/archive/revision_v5/revision_v5_CD8_annotation_final.csv',B/'results/tables/archive/revision_v5/revision_v5_Tcell_annotation_final.csv']:
 inventory.append(dict(location='local',path=str(p),bytes=p.stat().st_size,read_level='READ',role='metadata_or_historical_labels'))
table('INPUT_INVENTORY.csv',inventory)
checks=[]
def check(name,ok):checks.append(dict(check=name,pass_=bool(ok)));assert ok,name
check('cell table rows',len(cells)==c['n_cells']);check('sample sum',sum(int(x['n_cells']) for x in samples)==len(cells));check('official 15 samples exact',len(samples)==15);check('12 donor letters',len({x['patient'] for x in cells})==12);check('all old joins zero',all(x['exact_original_barcode_matches']==0 for x in labelstats));check('no patient fields in old labels',all(x['nonempty_patient_fields']==0 for x in labelstats));check('all four frozen set sizes',sum(x['size'] for x in c['coverage'].values())==338)
for p in [B/'PROJECT_CURRENT.md',B/'STATUS.md',B/'AGENTS.md']:
 snap=R/'administrative_before'/p.name;check(p.name+' unchanged',sha(p)==sha(snap))
(R/'receipts/FINAL_QA.json').write_text(json.dumps(dict(status='PASS',checks=checks,protected_labels=protected),indent=2),encoding='utf-8')
plaque=sum(int(x['n_cells']) for x in samples if x['tissue']=='plaque');blood=len(cells)-plaque
covlines='\n'.join(f"| {k} | {v['size']} | {v['present']} | {v['unique']} | {v['detected']} | {', '.join(v['missing']) or '无'} |" for k,v in c['coverage'].items())
samplelines='\n'.join(f"| {x['patient']} | {x['tissue']} | {x['n_cells']} | {x['overlap_flag']} |" for x in samples)
report=f'''# GSE196943 输入审查（2026-10-19）

结论：**现成计数可读取，但不能直接开展当前患者级 IFN 验证；按现有可追溯标签分类为“需重新注释或引入经过精确映射的可靠现成注释”，不是补一列患者名即可修复。** 无需等待作者邮件才能取得计数；CD8入口及独立患者资格仍未闭合。本轮仅输入审查，未生成新AB标签、聚类、注释模型、DE或GSEA。

## 已验证：矩阵与样本

已有服务器文件 `{c['path']}`，{c['bytes']:,} bytes；完整流式扫描一次：{c['n_feature_rows']:,} 行特征、{c['n_unique_gene_symbols']:,} 个不同基因名、{c['n_cells']:,} 个细胞列。全部值为有限非负整数，支持计数格式；整数性本身不证明原始未校正，因此同时依据 GEO 文件名、官方处理说明和原路径保留来源。未与发布方压缩文件校验和做字节比对，未声称下载身份已通过发布方hash验证。

SHA256：`{c['sha256']}`。扫描前后大小和mtime一致；读取原文件不写回。

12位患者A–L，12份冠脉斑块共{plaque:,}列，F/J/K三份配对血液共{blood:,}列；15份样本不是15名独立患者。表头患者/组织与本地官方SOFT的15个GSM一一对应。原始FASTQ因隐私未公开，不等于没有公开计数。[GEO记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196943)

{c['n_duplicate_cell_keys']}个完整barcode+患者+组织键重复，只有{c['n_unique_cell_keys']:,}个唯一键；本次保留原列序号，未合并、丢弃或擅自重命名。差异计数行见 `duplicate_barcodes.csv`。另有{c['n_duplicate_gene_symbols']}个重复基因名，均保留原行号；须在后续入口方案明确映射规则。

| 患者 | 组织 | 计数矩阵细胞列（非CD8数量） | 跨队列重复标记 |
|---|---|---:|---|
{samplelines}

## 已验证：为什么不能复用旧标签

旧CD8表5830行（old keep5529、old stemlike_v5=670），旧T表23270行。两表患者字段均为空；barcode为0、0.1等数字编号，与原计数表真实barcode**精确匹配0行**。旧670个stemlike_v5不等于当前冻结AB候选。历史审计还记录GSE196943按单细胞设置Harmony批次，旧对象组织被全部标成plaque。因此不能凭行号猜测对应关系，也不能把旧cluster标签机械搬入当前分析。

证据：`tables/old_label_join_audit.csv`；项目 `reports/archive/revision_v4_Tcell_CD8_annotation_audit.md`、`revision_v4_annotation_audit_recommendations.md`。本地统筹回执同样未发现更新的已闭合注释。本轮未加载旧大型RDS；不能排除未检查对象中有可恢复映射，故不把“未找到”说成全局不存在。

各患者可追溯CD8、当前AB及参考细胞数全部记NA，不能用全部T细胞数代替，也不能声称达到6患者/5候选/10参考门槛。

## 已验证：固定基因覆盖（仅输入存在性）

| 固定集合 | 原成员数 | 精确名称存在 | 精确唯一 | 至少一列检测 | 缺失精确名称 |
|---|---:|---:|---:|---:|---|
{covlines}

集合复用既有冻结文件；来源及SHA见 `receipts/SET_PROVENANCE.json`。这里的检测是全部已提交T细胞中的count>0，**不是CD8表达过滤、不是后续可检验基因背景或GSEA覆盖**。逐样本检测仅作输入核验，见 `target_gene_by_sample.csv`。旧名称候选另表记录，本轮未改名、未重定义集合。

## 已验证：atlas 重复与层级区别

atlas维护者2025-10-27公告指出9_Chowdhury的230细胞与2_Wirka重叠；8_Chowdhury的295细胞与3/4_Wirka重叠，更新atlas已移除8/9。[维护者公告](https://github.com/heiniglab/reproducibility-plaque-atlas)

公开预处理代码明确A–L映射1–12，因此本批H、I应标记重叠风险；这不等于证明原计数中H/I所有细胞重复，亦不能据此宣布其余10位已全部独立。尚未逐细胞对照GSE131778。该代码同时保存uncorrected_counts与decontX修正层，并将修正值取整写入X；不能把atlas的整数或raw.X名称当作未校正GEO计数证明。[预处理来源](https://github.com/heiniglab/reproducibility-plaque-atlas/blob/main/notebooks/1_preprocessing.ipynb)

## 待验证与未执行计划

待验证：可靠QC后CD8/non-MAIT标签、barcode精确桥、重复键策略、H/I与GSE131778独立性及患者候选/参考覆盖。不能将低Hallmark解释为低IFNg产生或因果抑制；本轮没有获得任何新的IFN生物学结果。

若继续，最小独立任务应先恢复可信细胞身份和标签（可先尝试适用的公开已更新atlas注释精确桥；失败再设计从原计数重新注释），给出逐患者入口人数后再决定是否启动冻结验证。上述是计划，未下载大型atlas，未启动重注释，也未自动排除患者。应由统筹按独立GSE任务授权后实施。

## 执行与停止

环境Python3.12.3、numpy1.26.4；实际服务器合成parser预检通过后，1worker/1线程顺序流式审查，避免共享服务器大对象并发；耗时{c['elapsed_seconds']:.1f}秒，审查进程峰值RSS {c['peak_RSS_KiB']/1024:.1f}MiB。无安装。代码见 `code/` 与项目 `scripts/gse196943_*`。该代码为输入审查新适配；SSH复用现有 `HUMAN_GSE253903_feasibility_transport.py`，不声称运行原论文分析代码。

首次SSH在DNS阶段未执行远端；等待超过60秒后的唯一重试成功，失败日志和恢复回执均保留。其后仅启动一次审查、读取进度/收取产物；无重复计算。现无网络阻塞。科学入口阻塞如上，状态为 **INPUT_AUDIT_COMPLETE / NOT_READY_FOR_IFN_VALIDATION / STOPPED**。

本轮未修改PROJECT_CURRENT、STATUS、AGENTS或既有冻结结果；GSE234077维持WAITING_AUTHOR_METADATA。本次只读审查不改写项目状态。
'''
(R/'reports/INPUT_AUDIT.md').write_text(report,encoding='utf-8')
(R/'README.md').write_text('# HUMAN-CD8-GSE196943-INPUT-AUDIT-01\n\n输入审查已完成，未运行新生物学推断。\n\n- [审查结论](reports/INPUT_AUDIT.md)\n- [逐患者/组织输入就绪表](tables/sample_input_readiness.csv)\n- [基因覆盖](tables/gene_set_coverage.csv)\n- [原始扫描回执](receipts/COMPLETE.json)\n- [汇总QA](receipts/FINAL_QA.json)\n\n独立目录保存全部证据；不得以旧stemlike_v5替代冻结AB。\n',encoding='utf-8')
for p in [Path(__file__),B/'scripts/gse196943_input_remote_control.py']:shutil.copy2(p,R/'code'/p.name)
manifest=[dict(path=str(p.relative_to(R)),bytes=p.stat().st_size,sha256=sha(p)) for p in R.rglob('*') if p.is_file() and p.name!='MANIFEST.json']
(R/'MANIFEST.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8');print(json.dumps(dict(status='COMPLETE',files=len(manifest),plaque=plaque,blood=blood,coverage=c['coverage']),ensure_ascii=False))
