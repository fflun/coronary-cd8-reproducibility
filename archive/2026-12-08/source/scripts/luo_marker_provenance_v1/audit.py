from pathlib import Path
import re,json,hashlib,platform,html,os
import pandas as pd
import pymupdf
R=Path(__file__).resolve().parents[2];TASK='LUO_MARKER_PROVENANCE_v1';OUT=R/'results'/TASK/'run01';T=R/'results/tables'/TASK;D=R/'reports/罗论文marker来源核查_20261109_v1'
for p in [OUT,T,D,D/'evidence']:p.mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
inputs={}
def text(p):
 p=R/p if isinstance(p,str) else p;inputs[str(p.relative_to(R))]=sha(p);return p.read_text(encoding='utf-8-sig')
# Read-only package/regex/table interface check, no fitted scientific objects.
assert re.search(r'(?<![A-Za-z0-9])TCF7(?![A-Za-z0-9])','TCF7 CCR7') and not re.search(r'(?<![A-Za-z0-9])CD4(?![A-Za-z0-9])','CD44')
(OUT/'preflight.json').write_text(json.dumps(dict(status='PASS',scope='local provenance audit only',python=platform.python_version(),pandas=pd.__version__,pymupdf=pymupdf.__version__,new_fit=False),indent=2))
pdf=R/'references/403007220014_罗仁飞_学位论文.pdf';inputs[str(pdf.relative_to(R))]=sha(pdf);doc=pymupdf.open(pdf);pages=[p.get_text() for p in doc]
for n in [31,40,41,48,49,50,51,58,59]:(D/'evidence'/f'PDF_{n}.txt').write_text(pages[n-1],encoding='utf-8')
for n in [31,40,50,59]:doc[n-1].get_pixmap(matrix=pymupdf.Matrix(1.4,1.4)).save(str(D/'evidence'/f'PDF_{n}.png'))
manifest=json.loads(text('results/LUO_CODE_ARCHIVE_REVIEW_v1/run01/code_manifest.json'));author={}
for v in manifest:
 p=R/v['reading_path'];check=sha(p)==v['reading_sha256'];assert check,v['reading_path'];author[v['member']]=text(p).splitlines()
cfg=json.loads(text('results/LUO_TNK_PARENT_v1/run01/collected_final/config.json'));current=set(cfg['panel'])
old=text('scripts/atlas/07_cd8_only_atlas.R');gate=text('scripts/atlas/06_cd8_gate.R');frozen=text('scripts/audit/freeze_cd8_entry_reviewed_v1.R');preview=text('scripts/luo_tnk_parent_v1/entry_preview.py');up=text('scripts/luo_upstream_v1/pipeline.R');runner=text('scripts/luo_cd8_entry_refit_v1/runner.R')
groups={}
for kind,src in [('old_CD8_annotation',old),('old_CD8_entry',gate)]:
 st=src.index('marker_groups <- list(');en=src.index('\n)',st)
 for match in re.finditer(r'(\w+)\s*=\s*c\(([^)]+)\)',src[st:en]):
  for g in re.findall(r'"([A-Za-z0-9-]+)"',match[2]):groups.setdefault(g,[]).append(kind+':'+match[1])
h30=set(re.findall(r"'([^']+)'",re.search(r"genes<-c\(([^\n]+)\)",up)[1]))
major=text('scripts/atlas/01_integrate_annotate_major.R');lib=text('scripts/revision_v6/00_lib.R')
for kind,src in [('major_initial_annotation',major),('T_initial_annotation',lib[lib.index('cluster_marker_table <- function'):])]:
 region=re.search(r'genes\s*<-\s*c\((.*?)\n\)',src,re.S)
 if region is None:region=re.search(r'genes\s*<-\s*c\((.*?)\n\s*\)',src,re.S)
 assert region,kind
 for g in re.findall(r'"([A-Za-z0-9-]+)"',region[1]):groups.setdefault(g,[]).append(kind)
universe=current|set(groups)|h30
genefile=R/'results/LUO_TNK_PARENT_v1/run01/collected_final/gene_universe.csv';inputs[str(genefile.relative_to(R))]=sha(genefile);available=set(pd.read_csv(genefile).gene)
hvfile=R/'results/LUO_CD8_ENTRY_REFIT_v1/run01/exports/HVG.csv';inputs[str(hvfile.relative_to(R))]=sha(hvfile);hvg=set(pd.read_csv(hvfile).gene)
explicit={
 'table2_9_T_lineage_PDF31':['CD3E','PTPRC','CD8A','CD8B','CD4'],
 'table2_9_TCF7hi_PDF31':['CD8A','CD8B','TCF7','IL7R','CD44'],
 'table2_9_major_PDF31':['CD79A','S100A8','S100A9','PECAM1','ACTA2','MYH11','NKG7','NCR1','FOXP3','IL2RA','CXCR5','PDCD1','TOX'],
 'mouse_naive_PDF40':['TCF7','SELL','CCR7','CD44'],
 'mouse_Tcf7hi_PDF40':['TCF7','CD44','NKG7','SELL','CCR7','IL7R'],
 'mouse_Tcf7lo_PDF40_41':['TCF7','NKG7','GZMB','CTSW','CCL5','CCL4','CXCR6'],
 'human_carotid_PDF48_50':['TCF7','CCR7','SELL','CD44','NKG7','GZMK','CCL5'],
 'human_coronary_PDF49_51':['GZMK','GZMB','TCF7'],
 'human_PVAT_PDF58':['TCF7','CD44','SELL','GZMK','PRF1','LEF1','TPT1','AIF1','CD3E','NKG7']}
rows=[]
for gene in sorted(universe):
 pat=re.compile(r'(?<![A-Za-z0-9])'+re.escape(gene)+r'(?:(?![A-Za-z0-9])|(?=hi\b|lo\b))',re.I)
 pg=[i+1 for i,p in enumerate(pages) if pat.search(p)]
 hits=[]
 for file,lines in author.items():
  for n,line in enumerate(lines,1):
   if pat.search(line):hits.append(f'{file}:{n}'+(' [comment]' if line.lstrip().startswith('#') else ''))
 defs=[k for k,v in explicit.items() if gene in v]
 own=[]
 for name,src in [('scripts/atlas/01_integrate_annotate_major.R',major),('scripts/revision_v6/00_lib.R',lib),('scripts/atlas/06_cd8_gate.R',gate),('scripts/atlas/07_cd8_only_atlas.R',old),('scripts/luo_upstream_v1/pipeline.R',up)]:
  for n,l in enumerate(src.splitlines(),1):
   if re.search(r'[\"\x27]'+re.escape(gene)+r'[\"\x27]',l):own.append(f'{name}:{n}')
 status='必要适配' if defs else '尚未核实'
 evidence='原论文对应段落有明确状态/谱系描述；用途/阈值仍需分开比较' if defs else ('仅检索到词项/代码出现，不足以证明作者最终注释使用' if pg or hits else '未在PDF可提取文本或五份代码中命中；图中文字/其他来源不能据此排除')
 rows.append(dict(gene=gene,current_requested=gene in current,current_exported=gene in current and gene in available,old_H30_panel=gene in h30,old_modules=';'.join(groups.get(gene,[])),own_code_locations=';'.join(own),paper_explicit_context=';'.join(defs),PDF_text_hit_pages=';'.join(map(str,pg)),author_code_locations=';'.join(hits),current_gene_available=gene in available,current_HVG_selected=gene in hvg,evidence=evidence,comparison_status=status,origin_claim='可核实有来源相容性；不证明历史选基因时确实由该页引入' if defs or hits or pg else '本项目补充面板；具体原始文献来源尚未逐基因追溯'))
df=pd.DataFrame(rows);df.to_csv(T/'逐基因来源与用途.csv',index=False,encoding='utf-8-sig')
# Paper-defining markers absent from the current panel or upstream universe, without inventing orthology.
gaps=[]
for context,genes in explicit.items():
 for gene in genes:gaps.append(dict(context=context,gene=gene,in_current_panel=gene in current,in_inherited_gene_universe=gene in available,in_current_HVG=gene in hvg))
pd.DataFrame(gaps).to_csv(T/'论文关键定义覆盖.csv',index=False,encoding='utf-8-sig')
allfile=R/'results/LUO_CD8_ENTRY_REFIT_v1/run01/exports/refit_all_gene_markers.csv.gz';inputs[str(allfile.relative_to(R))]=sha(allfile);allmarkers=pd.read_csv(allfile)
reviewgenes=['TCF7','LEF1','CCR7','SELL','IL7R','CD44','NKG7','GZMK','GZMB','PRF1','TPT1','AIF1','XCL1','CD7','PDCD1','TOX']
ng=allmarkers[(allmarkers.cluster=='LUO_V1_C7')&allmarkers.gene.isin(reviewgenes)].copy();ng['display_cluster']='N7';ng['in_current_84_panel']=ng.gene.isin(current);ng.to_csv(T/'原论文关键marker在当前N7.csv',index=False,encoding='utf-8-sig')
for name,src in [('entry_gate',gate),('reviewed_entry',frozen),('old_annotation',old),('H30_pipeline',up),('new_adapter',runner),('entry_preview',preview)]:
 matches=[]
 for n,l in enumerate(src.splitlines(),1):
  if any(k in l for k in ['marker_groups','T_lineage','CD4_hits','FindVariableFeatures','RunPCA','fit_upstream','markers(','panel<-','genes<-','descriptive_positive','median_delta','CD8_hits','MAIT_like','myeloid_contamination']):matches.append(f'{n}: {l}')
 (D/'evidence'/f'{name}_locations.txt').write_text('\n'.join(matches),encoding='utf-8')
summary=dict(task=TASK,PDF_pages=len(doc),current_requested=len(current),current_exported=len(current&available),missing_current=sorted(current-available),union_audited=len(universe),current_HVG_overlap=len(current&hvg),current_without_text_or_code_hit=int(((df.current_requested)&(df.PDF_text_hit_pages=='')&(df.author_code_locations=='')).sum()),new_scientific_fits=0,formal_changes=0,author_files_verified=len(author))
(OUT/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'input_manifest.json').write_text(json.dumps([dict(path=p,sha256=h) for p,h in inputs.items()],ensure_ascii=False,indent=2),encoding='utf-8')
assert all(sha(R/p)==h for p,h in inputs.items())
print(json.dumps(summary,ensure_ascii=False,indent=2));print(df[df.gene.isin(['TCF7','LEF1','CCR7','SELL','IL7R','CD44','LTB','MAL','SLAMF6','TSHZ2','SATB1','ID3','CD8B'])][['gene','paper_explicit_context','PDF_text_hit_pages','current_HVG_selected']].to_string(index=False))
