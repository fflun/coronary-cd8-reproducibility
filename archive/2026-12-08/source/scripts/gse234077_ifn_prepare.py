"""Prepare independent task; reuse cached data without download or matrix parsing."""
from pathlib import Path
from datetime import datetime, timezone
import ast, csv, gzip, hashlib, json, os, shutil
B=Path(__file__).resolve().parents[1]
R=B/'results/HUMAN_CD8_GSE234077_IFN_VALIDATION_01_v1'
PRE=B/'reports/planning/HUMAN_CD8_FULLBACKGROUND_AND_GSE234077_PREP_20261019'
F=B/'results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def js(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf-8')
def rows(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def csvout(p,data):
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
assert not R.exists(),'Inspect existing stage instead of repeating preparation'
for sub in ['inputs','author_originals','code','preflight','receipts','reports','tables','logs','administrative_before']:(R/sub).mkdir(parents=True,exist_ok=True)
for name in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:shutil.copy2(B/name,R/'administrative_before'/name)
now=datetime.now(timezone.utc).isoformat()
js(R/'receipts/AUTHORIZATION.json',{'at':now,'task':'HUMAN-CD8-GSE234077-IFN-VALIDATION-01','user':'可以开始','authorized_question':'Independent femoral plaque: frozen A+B versus comparable memory-like CD8 background, lower IFNg response?','required_order':['author final metadata/QC','CD8 and comparable memory background and coverage lock before IFN outcome','unchanged A/B implementation and entry scope lock','patient paired edgeR and Cai GSEA'],'missing_author_stop':'WAITING_AUTHOR_METADATA','no_email':True,'no_duplicate_download':True})
sources=[]
def cp(p,dst):
    q=R/dst;shutil.copy2(p,q);sources.append({'source':str(p.relative_to(B)),'copy':dst,'bytes':p.stat().st_size,'sha256':sha(p)})
for name in ['paired_core.R','original_paired_v1b.R','cai_runGSEA_adapted.R']:
    cp(F/'code'/name,'code/'+name)
for name in ['gene_sets41.json','core17.csv']:cp(F/'inputs'/name,'inputs/'+name)
cp(F/'inputs/GSE246315/definition.csv','inputs/definition25.csv')
for name in ['GSE234077_FILE_MANIFEST.csv','GSE234077_SAMPLE_QA.csv']:cp(PRE/'tables'/name,'inputs/'+name)
for name in ['GSE234077_QA_COMPLETE.json','IO_PREFLIGHT.json']:cp(PRE/'evidence'/name,'receipts/REUSED_'+name)
cp(PRE/'sources/PUBLIC_SOURCE_NOTES.md','inputs/PRIOR_PUBLIC_SOURCE_NOTES.md')
cp(PRE/'PLAN_REVIEW.md','administrative_before/PRIOR_PREPARATION.md')
cp(B/'reports/tasks/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_executor_task_v1.md','inputs/ORIGINAL_RULE_TRANSFER_TASKBOOK.md')
specp=B/'results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_design_spec_v1.json'
cp(specp,'inputs/ORIGINAL_RULE_SPEC.json')
spec=json.loads(specp.read_text(encoding='utf-8-sig'))
keys=['memory8','memory4','terminal2','effector4','cytotoxic4','normalize','sd_ddof','quantile_method','quantiles','minimum_candidate','minimum_reference','minimum_patients']
rules={k:spec[k] for k in keys};rules.update({'entry_scope_resolved':False,'entry_library_set':None,'author_CD8_nonMAIT_labels':None,'memory_reference_labels':None,'baseline_rule':'all cells of fixed author post-QC non-MAIT CD8 entry, cell-weighted; not memory subset or eligible-patient subset','quantile_rule':'within independent biological patient all fixed entry cells; no within-memory retuning','pooled_scope':'not independent patients; no scoring scope assigned until final metadata and entry freeze','scientific_status':'ALGORITHM_FIXED_APPLICATION_SCOPE_PENDING_AUTHOR'})
js(R/'inputs/RULE_PARAMETERS.json',rules)
src=B/'scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py';cp(src,'code/ORIGINAL_TRANSFER_SOURCE.py')
s=src.read_text(encoding='utf-8');tree=ast.parse(s);names=['z_scores','assign_layers','independent_labels','eligible']
parts=[ast.get_source_segment(s,n) for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
assert len(parts)==4
core="import math\nimport numpy as np\nimport pandas as pd\nimport json\nfrom pathlib import Path\nSPEC=json.loads((Path(__file__).resolve().parents[1]/'inputs/RULE_PARAMETERS.json').read_text(encoding='utf-8'))\nGENES=SPEC['memory8']+SPEC['effector4']+SPEC['cytotoxic4']\nLAYERS=['A','B','C','U']\n\n"+'\n\n'.join(parts)+'\n'
(R/'code/frozen_rule_core.py').write_text(core,encoding='utf-8')
mapping=[];files=rows(PRE/'tables/GSE234077_FILE_MANIFEST.csv')
for row in files:
    p=B/row['path'];assert p.exists() and p.stat().st_size==int(row['bytes'])
    if '_features.tsv.gz' in p.name:
        with gzip.open(p,'rt',encoding='utf-8') as f:features=[line.rstrip('\n').split('\t') for line in f]
        for gene in spec['memory8']+spec['effector4']+spec['cytotoxic4']:
            hits=[x[0] for x in features if x[1]==gene]
            mapping.append({'library':p.name.split('_')[0],'gene':gene,'n_mapping':len(hits),'feature_id':';'.join(hits),'status':'UNIQUE' if len(hits)==1 else 'BLOCKED','source':row['path']})
assert len(mapping)==160 and all(x['n_mapping']==1 for x in mapping)
csvout(R/'tables/REQUIRED16_FEATURE_MAPPING.csv',mapping)
archive=PRE/'data/GSE234077_RAW.tar';assert archive.stat().st_size==468531200
meta=PRE/'tables/GSE234077_CELL_METADATA_TEMPLATE.csv';q=json.loads((PRE/'evidence/GSE234077_QA_COMPLETE.json').read_text(encoding='utf-8'))
assert sha(meta)==q['metadata_sha256']
mr=rows(meta);assert len(mr)==83121 and len({x['cell_key'] for x in mr})==83121
assert all(not x[k] for x in mr for k in ['author_final_keep','celltype','lymphoid_subtype'])
js(R/'receipts/CACHED_INPUT_REUSE.json',{'at':now,'status':'REUSE_PRIOR_QA','archive':str(archive.relative_to(B)),'bytes':archive.stat().st_size,'prior_sha256':'64acb94458b230367584fc3e55002b86d63c7763c3008a3a5306b6bd63805cf8','current_archive_check':'existence+size; prior SHA retained, archive not reread','matrix_files':30,'current_matrix_check':'existence+size only; prior CRC/matrix QA reused','metadata':str(meta.relative_to(B)),'metadata_SHA_rechecked':sha(meta),'metadata_rows':len(mr),'author_fields_all_blank':True,'required16_unique_mapping_in_all10':True,'real_matrix_reads':0,'download_attempts':0})
samples=rows(PRE/'tables/GSE234077_SAMPLE_QA.csv')
for x in samples:x['task_role']='primary_candidate_library' if x['tissue']=='femoral' and x['pool_status']=='unpooled' else ('separate_descriptive_carotid' if x['pool_status']=='unpooled' else 'pooled_not_independent_patient')
csvout(R/'inputs/LIBRARY_ROLES.csv',samples)
primary=[x['gsm'] for x in samples if x['task_role']=='primary_candidate_library'];assert len(primary)==6
cfg={'task':'HUMAN-CD8-GSE234077-IFN-VALIDATION-01','status':'WAITING_AUTHOR_METADATA','scientific_execution_enabled':False,'primary_question':'frozen AB vs C+U in comparable author RNA memory-like CD8 background in independent unpooled femoral plaque samples','primary_libraries':primary,'primary_eligible_patients':None,'carotid_libraries':['GSM7445269','GSM7445271'],'carotid_role':'descriptive separate; 2 patients cannot satisfy original df>=5 gate; no additional formal model authorized','pooled_libraries':['GSM7445263','GSM7445264'],'pooled_role':'no independent patient units; no split or fallback','metadata_template_path':str(meta.relative_to(B)),'metadata_template_sha256':sha(meta),'raw_manifest':'inputs/GSE234077_FILE_MANIFEST.csv','primary_candidate':'A+B','primary_reference':'C+U within author memory-like background; labels not yet known','rule_scope_lock':False,'reference_label_lock':False,'author_QC_lock':False,'freeze_complete':False,'minimum_candidate_cells':5,'minimum_reference_cells':10,'minimum_patients':6,'minimum_residual_df':5,'model':'~patient_unit + candidate_status','positive_direction':'A+B higher than C+U','filter':{'group':'arm','min.count':10,'min.total.count':15,'large.n':10,'min.prop':0.7},'TMM':'original complete filtered background; definition genes retained in normalization and fit','QL':{'dispersion':'NULL','robust':True,'legacy':False,'abundance.trend':True,'winsor.tail.p':[0.05,0.10],'top.proportion':'chooseLowessSpan(n_fit_features*sqrt(residual_df),small.n=20,min.span=.02)'},'definition25':'exclude after fit from gene inference and all GSEA ranks','rank':'all filtered estimable nondefinition unique-symbol genes; logFC descending then feature ID; no P/FC cutoff','gene_BH':'within all eligible nondefinition genes','program_family':'original fixed41, BH eligible finite P within primary cohort branch; IFNgamma uses this q','core17':'existing predefined supplementary family only, cannot replace all41 IFNgamma q','IFNalpha_added':False,'seed':25390341,'nperm':10000,'minSize':5,'maxSize':500,'scoreType':'std','gseaParam':1,'versions':{'edgeR':'4.8.2','limma':'3.66.0','statmod':'1.5.2','fgsea':'1.36.2','BiocParallel':'1.44.0'},'planned_resources':{'aggregation_workers':1,'model_workers':1,'internal_threads':1,'memory_budget_GiB':8,'reason':'at most one primary model; sequential sparse library aggregation avoids duplicate large matrices','hard_memory_cap_implemented':False},'stop_conditions':['missing author final keep or labels/QC','barcode/library ambiguity or duplicate mapping','new substantive reference/entry definition required','necessary marker mapping not unique or variance zero','fewer than 6 eligible unpooled femoral patients or df<5','input identity or source version conflict','new inferential branch/family requested'],'no_rescue':['no 2500/10000 threshold choice','no cluster-number transfer','no Heinig decontX substitute','no pool splitting','no carotid pooling to rescue femoral','no within-background AB retuning']}
js(R/'inputs/EXECUTION_CONFIG.json',cfg)
js(R/'inputs/AUTHOR_PROVENANCE_REQUIRED.template.json',{'author_final_version_confirmed':False,'qc_conflicts_resolved':False,'annotation_table_scope':None,'allowed_scope_values':['all_public_barcodes','exhaustive_final_kept_only'],'source_message_or_archive':None,'received_at':None,'author_version':None,'file_sha256':None,'barcode_renaming_documentation':None,'sample_donor_pool_mapping_confirmed':False,'nFeature_final_rule':None,'doublet_rule_and_final_keep_semantics':None,'CD8_nonMAIT_label_mapping':None,'comparable_memory_label_mapping':None})
csvout(R/'inputs/AUTHOR_METADATA_REQUIRED.template.csv',[{'library':'','original_barcode':'','author_final_keep':'','celltype':'','lymphoid_subtype':'','author_cell_id':'','donor_id':''}])
js(R/'inputs/SOURCE_CODE_MANIFEST.json',{'at':now,'sources':sources,'core_extraction':{'source':str(src.relative_to(B)),'function_bodies_unmodified':names,'no_old_entrypoint_imported':True},'Cai_reference':'Cai 2022 doi:10.1038/s41467-022-35281-7; Zenodo7309628 CC-BY-4.0, prior verified cache','Slysz_reference':'Slysz2023 doi:10.1172/jci.insight.171359; Feinstein-Lab/single-cell-leukocyte-profiling-of-human-atheroma; reference only, no conflicting QC replay'})
found=[]
for base,ds,fs in os.walk(B):
    ds[:]=[d for d in ds if d not in ['.git','R-library','node_modules','__pycache__','weichatdata']]
    for f in fs:
        p=Path(base)/f
        if R in p.parents:continue
        if any(k in str(p).lower() for k in ['234077','slysz','feinstein']) and p.suffix.lower() in ['.csv','.tsv','.xlsx','.json','.md','.txt','.zip','.rds','.h5ad','.eml']:
            found.append({'path':str(p.relative_to(B)),'bytes':p.stat().st_size,'mtime_utc':datetime.fromtimestamp(p.stat().st_mtime,timezone.utc).isoformat()})
csvout(R/'tables/LOCAL_FILE_CANDIDATES.csv',found)
js(R/'receipts/LOCAL_AUTHOR_FILE_CHECK.json',{'at':now,'scope':'project filename inventory; relevant names at top-level Downloads/Desktop/staging; original controller independent project/process check','received_author_final_file_found':False,'author_fields_in_existing_template':'all 83121 final_keep/celltype/lymphoid_subtype blank','email':'parent thread checks; not inspected here','claim_limit':'does not assert no email reply exists','raw_matrix_loaded':False})
print(str(R));print('PREPARED; WAITING_AUTHOR_METADATA; 16 required genes uniquely mapped across 10 libraries; no real matrix read')
