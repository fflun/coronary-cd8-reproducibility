"""Verify final files and create an immutable local delivery manifest."""
from pathlib import Path
import csv,json,itertools,shutil,sys,importlib.metadata
import pandas as pd
import pymupdf as fitz
from g314596_paga_control import W,ROOT,REMOTE,sha,put,progress
A=W/'remote/analysis';assert json.loads((A/'exit.json').read_text())['exit']==0
assert json.loads((W/'receipts/independent_numeric_checks.json').read_text())['combinations_checked']==6
assert (W/'reports/GSE314596_PAGA_DPT_EVIDENCE_REPORT.md').exists()
records=[]
manifest=pd.read_csv(A/'output_manifest.csv')
remote_hashes=pd.read_csv(W/'remote/diagnostics/frozen_graph_source_hashes.csv').set_index('path')
for row in manifest.itertuples():
    p=A/row.path
    if row.path.endswith('.h5ad'):
        key=REMOTE+'/analysis/'+row.path;got=remote_hashes.loc[key,'after'];ok=got==row.sha256;where='REMOTE_ONLY_REHASHED'
    else:
        assert p.is_file(),row.path;got=sha(p);ok=got==row.sha256 and p.stat().st_size==row.bytes;where='LOCAL_MATCH'
    records.append(dict(file=row.path,location=where,expected=row.sha256,observed=got,passed=ok))
assert all(x['passed'] for x in records);pd.DataFrame(records).to_csv(W/'tables/output_manifest_verification.csv',index=False)
protected=[]
for x in json.loads((W/'protected_inputs.json').read_text()):
    admin=Path(x['source']).name in ['AGENTS.md','STATUS.md','PROJECT_CURRENT.md'];got=sha(x['source']);same=got==x['sha256'];assert admin or same
    protected.append({**x,'current_sha256':got,'same':same,'administrative':admin})
pd.DataFrame(protected).to_csv(W/'tables/protected_source_verification.csv',index=False)
pdfrows=[];pageindex=[]
for k,r in itertools.product([15,30],[1,2,3]):
    d=A/f'k{k}/root{r}';layout=W/f'layout_v3/k{k}_root{r}';rec=json.loads((layout/'layout_receipt.json').read_text())
    assert rec['old_preserved'] and not rec['scientific_values_changed'] and rec['old_sha256']==sha(d/'all_paths_trends_and_native_heatmaps.pdf')
    native=list(d.glob('native_C*.csv'));assert len(native)==120
    ns=pd.read_csv(d/'native_paga_path_status.csv');assert len(ns)==2130 and ns.status.eq('EVALUATED').all()
    assert json.loads((W/'receipts'/f'native_arithmetic_k{k}_root{r}.json').read_text())['status']=='PASS'
    for version,p in [('original',d/'all_paths_trends_and_native_heatmaps.pdf'),('layout_v3',layout/'all_paths_trends_and_native_heatmaps_layout_v3.pdf')]:
        doc=fitz.open(p);assert len(doc)==340;labelok=True
        for i,page in enumerate(doc):
            text=page.get_text();labelok &= 'GSE314596' in text
            if version=='layout_v3':pageindex.append(dict(k=k,root=r,page=i+1,text_excerpt=' '.join(text.split())[:300]))
        assert labelok;pdfrows.append(dict(k=k,root=r,version=version,file=str(p.relative_to(W)),pages=len(doc),dataset_label_all_pages=labelok,bytes=p.stat().st_size,sha256=sha(p)))
doc=fitz.open(W/'figures/GSE314596_PRIMARY_READOUT_v2.pdf');assert len(doc)==24 and all('GSE314596' in p.get_text() for p in doc)
pd.DataFrame(pdfrows).to_csv(W/'tables/pdf_inventory_and_QA.csv',index=False);pd.DataFrame(pageindex).to_csv(W/'tables/full_figure_page_index.csv',index=False)
put(W/'receipts/local_render_environment.json',dict(python=sys.version,versions={n:importlib.metadata.version(n) for n in ['numpy','pandas','matplotlib','pypdf','pymupdf']},purpose='Independent read-back arithmetic and layout only; scientific Scanpy/LOESS ran in frozen server environment'))
# Final numeric views and early per-cell views must agree; the latter only made plotting available sooner.
for x,y in [('independent_candidate_DPT_summary.csv','percell_six_combination_summary.csv'),('independent_six_combination_concordance.csv','percell_six_combination_concordance.csv')]:
    a=pd.read_csv(W/'tables'/x);b=pd.read_csv(W/'tables'/y);pd.testing.assert_frame_equal(a,b,check_exact=False,atol=1e-12,rtol=1e-12)
controllers=W/'code/controllers';controllers.mkdir(exist_ok=True)
for p in Path(__file__).parent.glob('g314596_paga_*.py'):
    dest=controllers/p.name
    if dest.exists():assert sha(p)==sha(dest)
    else:shutil.copy2(p,dest)
readme='''# GSE314596 PAGA/DPT：完整交付

**13,330 CD8 · 26 样本/患者单位 · 11 冻结状态 · A1,295 / B1,624。六组合已执行并核验，原冻结数据不变。**

先读 [实证报告](reports/GSE314596_PAGA_DPT_EVIDENCE_REPORT.md)，再看 [24页主组合读图册](figures/GSE314596_PRIMARY_READOUT_v2.pdf)。主组合固定为 k15/root2。六组合均保留，没有选图择优。

核心结果：两图全连通，十条路径一致；六组合 DPT 排序 rho 0.910–0.990。A 中位 DPT 略高于 B，但 C8 长尾、C4 未解析枢纽、非单调路径及低分母窗口限制解释。九条主路径最大 DPT 仍在 C6，不能把曲线右端当目标状态或宣称分化方向。

## 图件

- [全局PAGA图](figures/global_paga_layout_v2.pdf)、[根选择全景与放大](figures/root_selection_layout_v2.pdf)、[A/B位置叠加](remote/analysis/candidate_overlay.png)。
- 六套完整图册（各340页，raw/Z/min–max、六程序/61基因/四蛋白）：
'''
for k,r in itertools.product([15,30],[1,2,3]):readme+=f'  - [k{k} / root{r}](layout_v3/k{k}_root{r}/all_paths_trends_and_native_heatmaps_layout_v3.pdf)\n'
readme+='''
原图册与全部原生热图数值在 `remote/analysis/k15|k30/root1|root2|root3/`；排版版本不改变科学值。[完整图册页码索引](tables/full_figure_page_index.csv)。早期23页读图册保留；推荐带排序限制页的 v2。

## 可核查数据

- 每组合 `all13330_dpt.csv`：逐细胞 DPT、患者、状态、A/B、NA原因。
- 每组合 `kde.csv`、`windows.csv`：组内密度、全部窗口计数/比例/患者数；空窗口保留 NA。
- 每组合 `loess_values.csv.gz`、`loess_status.csv`、`path_membership.csv`、`native_C*.csv`：所有路径/尺度/变量及状态。
- 两 k 的 `paga_matrix.csv`、`paga_edges.csv`、`paths.csv`、`component_summary.csv`。
- [六组合A/B汇总](tables/independent_candidate_DPT_summary.csv)、[排序一致性](tables/independent_six_combination_concordance.csv)、[窗口覆盖](tables/window_information_summary.csv)、[拓扑与DPT顺序检查](tables/path_DPT_order_diagnostics.csv)。
- [状态患者覆盖](tables/frozen_state_patient_coverage.csv)、[状态×患者DPT](tables/state_patient_DPT_summary.csv)、[路径边患者支持](tables/selected_path_edge_patient_support.csv)，全部状态对的同患者边在 `remote/diagnostics/`。

## 方法与核验

- [方法与解释边界](reports/METHODS_AND_INTERPRETATION_BOUNDARIES.md)、[最小修改来源](tables/minimal_adaptation_sources.csv)、[配置差异](tables/config_differences.csv)、[实际代码差异](reports/actual_analysis_minimal.diff)、[配置说明文字补正](reports/CONFIG_TEXT_ERRATUM.md)。
- 真正运行入口：`code/export_v3.R`、`code/analysis_v2.py`；冻结参数 `inputs/config.json`；Python/R环境回执在 `remote/` 和 `receipts/`。代码中的根与状态按本队列适配；不要把旧 C6 排除规则移植过来。
- [输入核验](tables/independent_input_checks.csv)、[图与根核验](tables/independent_graph_root_checks.csv)、[展示值核验](tables/independent_display_values_checks.csv)、[六组合数值核验](tables/independent_numeric_checks.csv)、[科学输出校验](tables/output_manifest_verification.csv)、[PDF核验](tables/pdf_inventory_and_QA.csv)。
- 本交付 `DELIVERY_MANIFEST.csv` 保存逐文件 bytes/SHA256。大对象仍保存在原科研服务器新任务目录，manifest 中四个 h5ad 的 SHA 已重新核验；未下载/复写整个 atlas。服务器路径见实证报告。

独立核验仅在本任务范围内复核算术/接口和保存图；不是独立生物身份认证或整个 Scanpy DPT 的另写实现。未做新 DE、临床、velocity、TCR/ATAC。此交付完成后停止，不自动开始下一阶段。
'''
(W/'README.md').write_text(readme,encoding='utf8')
progress('GSE314596 全部完成；六组数值/图册、独立核验与报告封存，等待统筹审阅。')
put(W/'receipts/final_seal.json',dict(status='GSE314596_EXECUTION_COMPLETE_QC_PASS',n_cells=13330,n_patients=26,n_states=11,A=1295,B=1624,combinations=6,scientific_manifest_files=len(records),local_scientific_files=sum(r['location']=='LOCAL_MATCH' for r in records),remote_h5ad_files=sum(r['location']=='REMOTE_ONLY_REHASHED' for r in records),full_pdf_canonical_pages=2040,primary_pdf_pages=24,protected_scientific_sources=sum(not x['administrative'] for x in protected),no_remaining_blockers=True))
directories=['inputs','code','reports','tables','figures','receipts','layout_v3']
files=[p for n in directories for p in (W/n).rglob('*') if p.is_file() and '__pycache__' not in p.parts]
for n in ['export','analysis','diagnostics','preflight','preflight_v2']:
    if (W/'remote'/n).exists():files += [p for p in (W/'remote'/n).rglob('*') if p.is_file()]
files += [W/n for n in ['README.md','PROGRESS.md','STATUS_SNAPSHOT.json','protected_inputs.json']]
rows=[dict(file=str(p.relative_to(W)).replace('\\','/'),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(set(files))]
pd.DataFrame(rows).to_csv(W/'DELIVERY_MANIFEST.csv',index=False)
print(json.dumps(dict(files=len(rows),bytes=sum(x['bytes'] for x in rows),manifest_sha256=sha(W/'DELIVERY_MANIFEST.csv'))))
