from pathlib import Path
import csv,json,hashlib,shutil,datetime
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1'
PREP=ROOT/'reports/planning/HUMAN_CD8_FULLBACKGROUND_AND_GSE234077_PREP_20261019'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 assert not OUT.exists(),'Existing task: inspect receipts rather than restaging/restarting'
 for d in ['code','inputs','logs','receipts','preflight','tables','figures','reports','administrative_before']:(OUT/d).mkdir(parents=True,exist_ok=True)
 for f in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/f,OUT/'administrative_before'/f)
 for f in ['PLAN_REVIEW.md','tables/TEST_FAMILIES_PROPOSED.csv']:shutil.copy2(PREP/f,OUT/'administrative_before'/Path(f).name)
 protected=list(csv.DictReader((PREP/'tables/SOURCE_FILE_INVENTORY.csv').open(encoding='utf-8-sig')))
 assert all(sha(ROOT/x['path'])==x['sha256'] for x in protected)
 shutil.copy2(PREP/'tables/SOURCE_FILE_INVENTORY.csv',OUT/'inputs/protected_sources.csv')
 manifest=[]
 def cp(src,dst):
  src=ROOT/src;dst=OUT/dst;shutil.copy2(src,dst)
  manifest.append(dict(source=str(src.relative_to(ROOT)),path=str(dst.relative_to(OUT)).replace('\\','/'),bytes=dst.stat().st_size,sha256=sha(dst)))
 for n in ['paired_core.R','cai_runGSEA_adapted.R','original_paired_v1b.R','ATTRIBUTION.md']:cp(str((PREP/'code'/n).relative_to(ROOT)),'code/'+n)
 for n in ['gene_sets41.json','core17.csv']:cp('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/inputs/'+n,'inputs/'+n)
 for cohort,branch in [('GSE246315','P8'),('GSE314596','P16')]:
  dest='inputs/'+cohort; (OUT/dest).mkdir()
  if cohort=='GSE246315':
   base='results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01/'
   analysis=base+'remote_final/analysis/'
   files={'counts.csv.gz':base+'input/all_counts.csv.gz','library_design.csv':base+'input/library_design.csv','definition.csv':base+'input/definition.csv','feature_map.tsv':'results/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01_v1/run01/patients/GSM8393425/features.tsv','old_programs.csv':'results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1/remote/analysis/P8/all41.csv'}
  else:
   base='results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/'
   analysis=base+'remote/de/'
   files={'counts.csv.gz':base+'remote/pseudobulk/P16_full_counts.csv.gz','library_design.csv':base+'remote/pseudobulk/P16_design.csv','definition.csv':base+'inputs/definition.csv','old_programs.csv':base+'remote/programs/P16/all41.csv'}
  files.update({'filter_ledger.csv':analysis+'primary_filter_ledger.csv','old_parameters.json':analysis+branch+'/parameters_before_fit.json','old_design_matrix.csv':analysis+branch+'/design_matrix.csv','old_library_QC.csv':analysis+branch+'/library_QC.csv','old853.csv':analysis+branch+'/fixed853_effects.csv'})
  for name,src in files.items():cp(src,dest+'/'+name)
 cfg=dict(task='HUMAN-CD8-FULLBACKGROUND-VALIDATION-01',authorized=True,authorization='2026-10-19 user explicitly approved two original-model primary refits and full-background GSEA',cohorts=['GSE246315','GSE314596'],branches={'GSE246315':'P8','GSE314596':'P16'},seed=25390341,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,primary_family='original fixed core17; BH eligible finite within cohort',supplementary_family='original fixed all41; BH eligible finite within cohort; IFN uses this q',no_new_family=True,workers=2,internal_threads=1,total_memory_budget_GiB=4,comparison='A+B minus C+U; frozen RNA backgrounds',versions={'edgeR':'4.8.2','limma':'3.66.0','statmod':'1.5.2','fgsea':'1.36.2','BiocParallel':'1.44.0'},scientific_runtime='local reused MYC private R-library; actual preflight required',staged=manifest)
 (OUT/'inputs/CONFIG.json').write_text(json.dumps(cfg,indent=2,ensure_ascii=False),encoding='utf-8')
 (OUT/'receipts/AUTHORIZATION.json').write_text(json.dumps(dict(at=datetime.datetime.now(datetime.timezone.utc).isoformat(),user_text='同意，并且这个方案是不是主要都是用已经发表论文和代码的方法，不需要我再检查了。',scope=cfg['cohorts'],no_additional_branches=True,author_QC_pending_frozen_cells_unchanged=True),ensure_ascii=False,indent=2),encoding='utf-8')
 print('STAGED',len(manifest),'protected',len(protected))
if __name__=='__main__':main()
