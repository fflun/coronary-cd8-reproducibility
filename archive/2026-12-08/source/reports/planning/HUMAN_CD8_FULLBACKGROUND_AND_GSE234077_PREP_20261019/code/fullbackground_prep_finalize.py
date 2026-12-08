from pathlib import Path
import csv,json,hashlib,shutil,datetime
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'reports/planning/HUMAN_CD8_FULLBACKGROUND_AND_GSE234077_PREP_20261019'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def write(name,rows):
 with (OUT/'tables'/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def main():
 rows=[]
 def row(component,source,version,functions,change,reason,status):rows.append(dict(component=component,source=source,version_or_identity=version,functions=functions,minimal_change=change,reason=reason,test_status=status))
 paired=ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_v1b.R'
 row('paired_edgeR',str(paired.relative_to(ROOT)),sha(paired),'fit_base;qlfit','NONE: function expression trees unchanged','Preserve original normalization/QL model','AST equality PASS; no real fit; scientific runtime preflight pending')
 row('full_output','scripts/governance/g314596_ab_rna01.R; original paired v1b',sha(ROOT/'scripts/governance/g314596_ab_rna01.R'),'full_table_adapter;rebuild_primary_review_only','Save full fit/test/y/design; full nondefinition BH/rank and patient delta; compare original853 before exporting','Recover previously unexported genes without changing model','Pure synthetic adapter PASS; review-only guard PASS; real853 equality NOT_RUN')
 row('GSEA','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/cai_runGSEA_adapted.R','Cai2022 Zenodo7309628; CC-BY-4.0; '+sha(OUT/'code/cai_runGSEA_adapted.R'),'runGSEA','No further change to existing adapted interface; caller will supply full nondefinition rank and separately frozen BH families','Reuse original interface and already-used fgsea settings','Copied only; no fgsea call this turn')
 row('GSE234077_IO','scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py',sha(ROOT/'scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py'),'extract_unit mmread/CRC/value/duplicate QA block','Tar source routing; all barcodes retained; GSM::barcode keys; omit annotation selection/scoring; blank author fields','Input adapter only; no author final metadata yet','Synthetic IO PASS; all10 libraries PASS')
 row('IO_environment','results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages','SciPy1.16.2; actual existing NumPy2.5.2','mmread;threadpool_limits','Use current existing NumPy after initial historical2.3.5 assertion failure; no install or upgrade','IO-only task; actual versions and synthetic checks recorded','IO_PREFLIGHT PASS; distinct from future edgeR environment')
 row('muscat_reference','https://github.com/HelenaLC/muscat/blob/main/R/utils-pbDS.R','current main inspected2026-10-19; no commit pinned or code executed','.edgeR','Conceptual full-table/data/fit retention only; no model/default substitution','Independent sample-aware workflow reference','Public source read only')
 write('METHOD_REUSE_AND_MINIMAL_CHANGES.csv',rows)
 fam=[]
 def family(i,scope,n,rule,state,note):fam.append(dict(family_id=i,scope=scope,planned_n=n,correction=rule,status=state,note=note))
 for c,b in [('GSE246315','P8'),('GSE314596','P16')]:
  family(f'{c}_{b}_FULLBACKGROUND_GENE',f'All tested nondefinition expression-filtered genes in {b}',3447 if c=='GSE246315' else 1159,'BH over full tested gene set','PROPOSED_NOT_RUN','Do not reuse old fixed853 FDR; definition genes stay in fit context')
  family(f'{c}_{b}_FULLBACKGROUND_CORE17','Original fixed17 programs in full gene ranking',17,'Original bh(): eligible finite P only; report planned and tested n','PROPOSED_NOT_RUN','Same preset17 membership; no post-result selection')
  family(f'{c}_{b}_FULLBACKGROUND_ALL41','Original fixed41 programs in full gene ranking',41,'Original bh(): eligible finite P only; report planned and tested n','PROPOSED_NOT_RUN','IFNgamma/IFNalpha interpreted with this q; incomplete coverage NA')
 family('HISTORICAL_RESTRICTED853_FAMILIES','Old per-branch853/17/41 families','original','Preserve old correction verbatim','COMPLETED_REFERENCE_ONLY','Not interchangeable with new full-background q')
 family('COMPLETED_PROTEIN_IFN12','6 sensitivity sets x2 protein branches',12,'BH n=12;10 testable2NA','COMPLETED_DO_NOT_REPEAT','No substituting original41 q for this family')
 family('RNA_A_MINUS_B_FAMILIES','Existing A minus B results','existing','Preserve existing correction','COMPLETED_SEPARATE_COMPARISON','Not AB minus reference; not mixed in replication claim')
 write('TEST_FAMILIES_PROPOSED.csv',fam)
 notes='''# 公开来源与证据归属

直接本轮核查：Cai Zenodo7309628归档记录；本项目缓存原gsea_funcs.R及既有适配；Feinstein作者仓库main的Read10X库名/2500阈值；muscat作者README论文引用及R/utils-pbDS.R的完整table/data/fit；Heinig README的raw.X说明和研究条目。没有把Nature页面失败读当全文已读。GEO实时查询返回验证码，未绕过；下载URL来自本地已归档官方SOFT，公开FTP矩阵文件成功经HTTPS下载。

父任务2026-10-19实际核验、在本地原样保留为UPSTREAM_VERIFIED_SOURCE（不是本执行者重新下载对象验证）：
- CELLxGENE API https://api.cellxgene.cziscience.com/curation/v1/collections/db70986c-7d91-49fe-a399-a4730be394ac ：schema7.1，2026-06-11版本ad9f52c0-054b-4dc5-944c-46c376a544cf，259116×25379，H5AD3056522616 bytes，raw_data_location=raw.X；donor包含1_2_Slysz及1_2_3_Slysz_femoral。
- Heinig https://github.com/heiniglab/reproducibility-plaque-atlas 的1_preprocessing.ipynb Slysz/femoral代码：scDblFinder(samples=sample)→decontX(batch=sample)，先保存layers['uncorrected_counts']，再令X为round(raw_decontXcounts).astype(int)，max_genes=10000。对象raw.X与该转换的精确导出关系仍须追踪，不当原GEO UMI；整数性不能证明原始计数。62616是README两部分相加，未实测本版子集。
- GSE234077原GEO tar468531200 bytes/30文件；filelist https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234077/suppl/filelist.txt 。本执行者已实测tar与30gzip、10矩阵，详见QA回执。
- 作者repo main及840f3f8既有检查；补图S2/代码200–2500与正文/GEO10000冲突，等待作者，不选择阈值。

本轮CELLxGENE API的web.open返回Internal Error，未重复请求；没有以父任务的对象schema核查宣称本地对象条码已核。未下载atlas或作者376.4MB代码包；复用现有Cai代码缓存。
'''
 (OUT/'sources/PUBLIC_SOURCE_NOTES.md').write_text(notes,encoding='utf-8')
 readme='''# 使用与交付入口

先读PLAN_REVIEW.md；tables/提供33历史分支、160源文件、家族建议、最小代码改动、GSE234077文件和每库QA。data/GSE234077_RAW.tar和data/mtx/是实际公开处理后数据；不是FASTQ。tables/GSE234077_CELL_METADATA_TEMPLATE.csv含全部83121条码，作者字段留空。

code/fullbackground_adapter.R：只定义函数，默认明确拒绝重拟合。正式授权后还需旧版科学环境合成预检、来源hash核对和原853一致性验收。当前只运行test_adapter_synthetic.R，未运行edgeR/fgsea。code/original_paired_v1b.R仅来源快照，含旧执行入口，不应直接运行。paired_core.R和cai_runGSEA_adapted.R为原有副本，sha见来源清单；ATTRIBUTION.md保留原说明，其中相对路径属于旧设计目录，新目录统一以SOURCE_FILE_INVENTORY.csv为准。

scripts/fullbackground_prep_gse234077.py复用旧extract_unit的SciPy读取/QA块。实际环境：Python3.12、现有NumPy2.5.2、旧私有SciPy1.16.2；未安装包。IO_PREFLIGHT.json记录实际合成链路，通过后仅做矩阵完整性与模板导出。

可重用入口：项目scripts/fullbackground_prep_download.py（已完整时跳过、不重下）；fullbackground_prep_inventory.py（只读既有小型pseudobulk和表格）；fullbackground_prep_gse234077.py（已有完整metadata时停止，避免覆盖；不要重跑已完成QA）；fullbackground_prep_finalize.py（交付清单）。脚本快照在code/。新统计结果目录本轮未创建。

原统筹实际只读回复见evidence/CONTROLLER_COORDINATION.md；技术中断和修复见logs/TECHNICAL_REPAIRS.md。作者最终名单仍缺；接入完成不等于可开始正式生物学验证。
'''
 (OUT/'README.md').write_text(readme,encoding='utf-8')
 put(OUT/'evidence/ADAPTER_SYNTHETIC_TEST.json',dict(status='PASS',command='Rscript --vanilla code/test_adapter_synthetic.R code',R='4.6.1',checks=['parse','unaltered_paired_function_AST','definition_exclusion_after_full_table','BH_scope','full_rank','review_only_guard'],real_models=0,real_data_read=False,edgeR_loaded=False,warning='Windows locale C.UTF-8 startup warnings; exit0, base-R tests passed'))
 for name in ['fullbackground_prep_download.py','fullbackground_prep_gse234077.py','fullbackground_prep_inventory.py','fullbackground_prep_finalize.py']:shutil.copy2(ROOT/'scripts'/name,OUT/'code'/name)
 inventory=list(csv.DictReader((OUT/'tables/SOURCE_FILE_INVENTORY.csv').open(encoding='utf-8-sig')))
 assert all((ROOT/r['path']).exists() and sha(ROOT/r['path'])==r['sha256'] for r in inventory)
 meta=list(csv.DictReader((OUT/'tables/GSE234077_CELL_METADATA_TEMPLATE.csv').open(encoding='utf-8-sig')))
 assert len(meta)==83121 and len({x['cell_key'] for x in meta})==83121
 assert all(not x[k] for x in meta for k in ['author_final_keep','celltype','lymphoid_subtype'])
 assert all(x['cell_key']==x['library']+'::'+x['original_barcode'] for x in meta)
 m=list(csv.DictReader((OUT/'tables/GSE234077_FILE_MANIFEST.csv').open(encoding='utf-8-sig')))
 assert len(m)==30 and all(sha(ROOT/x['path'])==x['sha256'] for x in m)
 put(OUT/'evidence/DELIVERY_QA.json',dict(status='PASS',protected_source_records=len(inventory),source_hashes_unchanged=True,downloaded_members_sha_verified=30,metadata_rows=83121,unique_cell_keys=True,author_fields_all_blank=True,new_DE_fits=0,new_GSEA_runs=0,new_cell_annotation=0,third_party_atlas_downloaded=False,remaining=['author_final_metadata','author_QC_version','future_same_model_rebuild_approval','future_actual_scientific_environment_preflight'],time=datetime.datetime.now(datetime.timezone.utc).isoformat()))
 manifest=[dict(path=str(p.relative_to(OUT)),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.rglob('*')) if p.is_file() and p.name!='DELIVERY_MANIFEST.json']
 put(OUT/'DELIVERY_MANIFEST.json',manifest)
 print(json.dumps(dict(status='DELIVERY_QA_PASS',files=len(manifest),protected_source_records=len(inventory),metadata_rows=83121)))
if __name__=='__main__':main()
