"""Read-only small-file/input inventory; no DE model or enrichment execution."""
from pathlib import Path
import csv,json,gzip,hashlib,shutil
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'reports/planning/HUMAN_CD8_FULLBACKGROUND_AND_GSE234077_PREP_20261019'
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(name,rows):
    with (OUT/'tables'/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
sources=[]
def register(p,role):
    p=Path(p);p=p if p.is_absolute() else ROOT/p
    sources.append(dict(path=str(p.relative_to(ROOT)),role=role,available=p.exists(),bytes=p.stat().st_size if p.exists() else '',sha256=sha(p) if p.exists() else '',inspection='small_file_read_or_hash; no_scientific_model'))
    return p
def main():
    a=ROOT/'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01'
    b=ROOT/'results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01'
    branches=[];countsqa=[]
    for cohort,base,analysis,pb,design,primary in [('GSE246315',a,a/'remote_final/analysis',a/'input/all_counts.csv.gz',a/'input/library_design.csv','P8'),('GSE314596',b,b/'remote/de',b/'remote/pseudobulk/P16_full_counts.csv.gz',b/'remote/pseudobulk/P16_design.csv','P16')]:
        register(pb,'full_gene_pseudobulk');register(design,'library_design')
        with gzip.open(pb,'rt') as f:
            rr=csv.reader(f);header=next(rr);cols=header[1:];genes=[];sums=[0]*len(cols)
            for r in rr:
                assert len(r)==len(header)
                vals=[int(x) for x in r[1:]];assert min(vals)>=0
                genes.append(r[0]);sums=[x+y for x,y in zip(sums,vals)]
        ds=read(design);lookup={r['library']:r for r in ds}
        assert len(genes)==33538 and len(set(genes))==33538 and all(int(lookup[k]['total_UMI'])==sums[i] for i,k in enumerate(cols))
        countsqa.append(dict(cohort=cohort,features=len(genes),libraries=len(cols),integer_nonnegative=True,library_UMI_matches_design=True,source=str(pb.relative_to(ROOT))))
        ledger=register(analysis/'primary_filter_ledger.csv','frozen_filter_mask');lr=read(ledger)
        assert [r['feature_id'] for r in lr]==genes
        totalkeep=sum(r['keep'].lower()=='true' for r in lr)
        keptdef=sum(r['keep'].lower()=='true' and r['definition'].lower()=='true' for r in lr)
        for p in sorted(analysis.glob('*/parameters_before_fit.json')):
            register(p,'original_fit_parameters');j=json.loads(p.read_text());label=j['label']
            register(p.parent/'design_matrix.csv','original_design_matrix')
            register(p.parent/'fit_receipt.json','original_fit_receipt_NOT_fit_object')
            register(p.parent/'fixed853_effects.csv','old_restricted_output')
            isprimary=label==primary
            if cohort=='GSE246315': available='LOCAL_ALL_BRANCH_COUNTS';cnt=str(pb.relative_to(ROOT))
            elif label==primary or label.startswith('LOO_'):available='LOCAL_P16_COUNTS_OR_COLUMN_SUBSET';cnt=str(pb.relative_to(ROOT))
            else:available='REMOTE_PSEUDOBULK_RDS_OR_REAGGREGATE_FROZEN_LOCAL_COUNTS';cnt=f'/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/pseudobulk/{label}.rds'
            branches.append(dict(cohort=cohort,comparison='RNA_frozen_AplusB_vs_'+('U' if label.startswith('U') else 'CplusU'),branch=label,priority='PROPOSED_MAIN' if isprimary else 'DEFER_OPTIONAL_SENSITIVITY',patient_n=len(j['patients']),library_n=j['libraries'],rank=j['rank'],residual_df=j['residual_df'],n_fit_features=j['n_fit_features'],primary_mask_features=totalkeep,primary_definition_genes_in_fit=keptdef,primary_nondefinition_test_universe=totalkeep-keptdef if isprimary else '',formula=j['model'],contrast=j['coef'],restriction_stage='POST_FULL_QL_TEST_EXPORT_853',saved_full_QL_fit='NOT_FOUND_PRIOR_REMOTE_INVENTORY_AND_ORIGINAL_SOURCE',action='MUST_REFIT_IDENTICAL_MODEL_AFTER_APPROVAL',counts_availability=available,counts_source=cnt,model_ready_now=False))
    for f,role in [
      ('scripts/atlas/HUMAN_GSE246315_paired_replication_v1b.R','original_fit_base_qlfit_target_ql_test'),
      ('scripts/atlas/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_analysis01/g314596_analysis.R','original_aggregation_and_reuse'),
      ('scripts/atlas/HUMAN_GSE246315_FROZEN41_run.R','original_run_branch'),
      ('scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py','original_extract_unit_IO'),
      ('results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_cell_rule_sidecar_v1.csv','frozen_cell_labels'),
      ('results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_depth_cell_eligibility_v1.csv','frozen_depth_membership'),
      ('results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_pseudobulk_library_design_v1.csv','frozen_library_design'),
      ('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/inputs/cells.csv','frozen_all_cells'),
      ('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/inputs/branch_members.csv','frozen_branch_members'),
      ('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/inputs/definition.csv','definition25'),
      ('results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01/input/definition.csv','definition25'),
      ('results/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01_v1/run01/patients/GSM8393425/features.tsv','full_Ensembl_symbol_mapping'),
      ('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/receipts/remote_fit_inventory.json','prior_actual_remote_inventory_20261018'),
      ('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/inputs/ANALYSIS_CATALOG.json','other_comparisons_separate'),
      ('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/inputs/RUN_CONFIG.json','completed_IFN12_configuration'),
      ('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/paired_core.R','unmodified_extracted_functions'),
      ('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/cai_runGSEA_adapted.R','existing_Cai_interface'),
      ('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/design_source/reference/ATTRIBUTION.md','Cai_code_license'),
      ('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/design_source/reference/gsea_funcs.R','original_Cai_source'),
      ('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/inputs/gene_sets41.json','frozen41_sets'),
      ('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/design_freeze.json','frozen_branch_design'),
      ('results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE234077_metadata.txt','cached_official_GEO_SOFT')]:register(f,role)
    write('BRANCH_AVAILABILITY_AND_PARAMETERS.csv',branches);write('OLD_PSEUDOBULK_INTEGRITY.csv',countsqa)
    write('SOURCE_FILE_INVENTORY.csv',sources)
    for name,src in [('paired_core.R','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/paired_core.R'),('cai_runGSEA_adapted.R','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/cai_runGSEA_adapted.R'),('ATTRIBUTION.md','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/design_source/reference/ATTRIBUTION.md'),('original_paired_v1b.R','scripts/atlas/HUMAN_GSE246315_paired_replication_v1b.R')]:
        dst=OUT/'code'/name
        if not dst.exists():shutil.copy2(ROOT/src,dst)
    print(json.dumps(dict(branches=len(branches),protected_sources=len(sources),counts_integrity=countsqa),ensure_ascii=False))
if __name__=='__main__':main()
