"""Versioned schema correction plus provenance/suitability descriptions, no RDS."""
from pathlib import Path
import json,re,hashlib,datetime
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01';T=RUN/'tables';S=RUN/'sources';B=RUN/'logs/transport03/snapshot/body'
IR=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1';bundle=IR/'interface_revision02/staging/remote/I1/bundle'
def put(n,x):
 p=T/(n+'.csv');assert not p.exists();pd.DataFrame(x).to_csv(p,index=False,na_rep='NA')
rf=pd.read_csv(B/'reference_features.csv');hvg=pd.read_csv(bundle/'HVG_full_list.csv');cat=pd.read_csv(bundle/'RNA_feature_catalog.csv')
assert list(hvg.columns)==['order','gene'] and hvg.gene.nunique()==3000
cov=pd.read_csv(T/'reference_feature_coverage.csv');sets={'project_original_HVG':set(hvg.gene),'project_all_features':set(cat.iloc[:,0])}
for i,r in cov.iterrows():
 if r.feature_set in sets:
  a=set(rf.loc[rf.assay==r.reference_assay,'feature']);q=sets[r.feature_set];cov.loc[i,['present_n','coverage','missing']]=[len(a&q),len(a&q)/len(q),';'.join(sorted(q-a))]
put('reference_feature_coverage_v2',cov)
rev=[]
for an in ['RNA','integrated']:
 a=set(rf.loc[rf.assay==an,'feature'])
 for name,q in sets.items():rev.append(dict(reference_assay=an,query_list=name,reference_n=len(a),exact_shared_n=len(a&q),missing_in_project=';'.join(sorted(a-q)),scope='Reference-space denominator; names only; no alias normalization; no expression reads'))
put('reference_space_coverage',rev)
assert int(cov.loc[(cov.reference_assay=='RNA')&(cov.feature_set=='project_original_HVG'),'present_n'].iloc[0])==2920
a=pd.read_csv(T/'cluster_literature_evidence.csv');papers=pd.read_csv(T/'paper_definition_evidence.csv').set_index('evidence_id')
a['paper_doi']=a.paper_evidence_ids.map(lambda s:';'.join(dict.fromkeys(papers.loc[x,'doi'] for x in s.split(';'))))
a['paper_exact_anchors']=a.paper_evidence_ids.map(lambda s:' | '.join(x+': '+papers.loc[x,'source_anchor'] for x in s.split(';')))
put('cluster_literature_evidence_v2',a)
md=pd.read_csv(B/'reference_public_metadata.csv',keep_default_na=False);links=pd.read_csv(T/'reference_accession_study_links.csv',keep_default_na=False).set_index('accession')
sr=S/'NCBI_SRR13806075.txt';txt=sr.read_text(encoding='utf-8')
srp=';'.join(sorted(set(re.findall(r'(?:PRJNA|SRP|SAMN)\d+',txt))))
source=[];project=['GSE314596','GSE198750','GSE184073','GSE131778','GSE317680']
for label,g in md.groupby('SampleLabel'):
 r=g.iloc[0];acc=r.GEO_RNA
 studies=links.loc[acc,'gse'] if acc in links.index and links.loc[acc,'gse']!='NA' else ''
 relation='NO_DOCUMENTED_OVERLAP' if studies and not set(studies.split(';'))&set(project) else 'UNKNOWN'
 source.append(dict(SampleLabel=label,n=len(g),GEO_RNA=acc,official_study_ids=studies if studies else srp if acc.startswith('SRR') else 'UNKNOWN',study_comparison_status=relation,sample_donor_overlap_status='UNKNOWN',source_key='NCBI_'+acc+'.txt' if acc not in ['NA',''] else 'reference_public_metadata.csv',title=r.SampleID,source_sample_label=r.Sample,source_tissue=r.Tissue,sorted_prior='PD1+ CD8 TIL title verified in official GEO' if 'PD1+' in r.SampleID else 'Sort field exists in body but not exported; exact sorting not inferred',scope='Accession-to-study crosscheck; not independence proof; source Sample label not verified donor'))
put('reference_source_study_audit',source)
mapped=set(x for r in source if r['study_comparison_status']=='NO_DOCUMENTED_OVERLAP' for x in r['official_study_ids'].split(';'))
put('reference_project_overlap',[dict(project_dataset=p,mapped_reference_GSE=';'.join(sorted(mapped)),dataset_level='NO_DOCUMENTED_OVERLAP',sample_donor_level='UNKNOWN',overall_independence='UNKNOWN',limitation='17 GSM-linked units have no same GSE; renal SRR and 2 Breast units lack GSE closure; project exact sample/donor crosswalk not established; reused studies not ruled out') for p in project])
training=[
('training_prior','construction_README.md:7-14; construction_1-QC_CD8_atlas.Rmd:260-278,488-527','scGate CD8 purification and six prior classes; semisupervised STACAS stated by authors','Prior-aware atlas, not fully unsupervised discovery; model calls include fixed v0.12 for purification and dev/force_update elsewhere'),
('cycling_IFN_filter','construction_1-QC_CD8_atlas.Rmd:330-349,387-392','Retain cellCycle.G1S<0.1 AND cellCycle.G2M<0.1 AND IFN<0.25; IFN set ISG15/IFI6/IFI44L/MX1','Construction preprocessing; not project exclusion thresholds; no independent cycling/IFN classification guarantee'),
('metadata_attachment','construction_1-QC_CD8_atlas.Rmd:135-160','sample.directory.xlsx sorted by SampleLabel then added by index','Code not proof of correct historical correspondence; SampleLabel/SampleID/Sample roles need source validation; Cohort8/Type2/Sorted5 exist but not exported'),
('build_save_stage','construction_3-Clustering_annotation.Rmd:208-213,314-342','v1_large saved first; downsample2000 then make.reference and v1 saved','Actual10045 with max2000/class consistent with stage, but exact binary-to-commit build identity UNKNOWN'),
('actual_labels','body/reference_public_metadata.csv:functional.cluster','NaiveLike/CM/EM/TEMRA/TPEX/TEX/MAIT; exact 10045 cells','Object authoritative over old README11021; no rebuilding to reconcile'),
('data_scale','body/reference_commands_dput.txt:16,279-301; body/reference_misc_structure.txt','IntegrateData normalization.method LogNormalize; integrated centered/scaled; PCA/UMAP misc objects present','Exact RNA per-source normalization/scale factor not fully recoverable from surviving commands; no new normalization; empty integrated counts not measured zero counts'),
('model_metadata','body/reductions.csv; body/reference_misc_structure.txt','PCA10045x50; UMAP10045x2; pca_object800 loading rows and umap_object config in misc','Presence only; transform usability/runtime compatibility NOT_TESTED; no query mapping'),
('construction_pin','reports/sources/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_v1/source_manifest.json','3308c6605a7c36d87dcaea90aa2e5bf772255330','Source snapshots hash-bound; live GitHub API rate-limited; not a rebuilt reference'),
('ProjecTILs_pin','taskbook section5 B0; existing author-code snapshot','1159e1778820180fd0233bbfc0d7f296e35bd25f','Fixed code pointer only; installed ProjecTILs projection not run or calibrated'),
('source_collection','collection_zenodo6325603_metadata.json; official individual accession sidecars','v0.4 collection public metadata, utility.zip34608875328bytes','Whole original expression archive NOT_DOWNLOADED; source directory values not independently recovered')]
put('reference_training_provenance',pd.DataFrame(training,columns=['topic','source_anchor','observed','limitation']))
bl=[]
for name,present,limit in [('naive/Tcm',True,'NaiveLike and CM separate labels but not a gold standard for coronary ordinary memory'),('ordinary_EM',True,'EM label exists; reference-dependent classification only'),('activated_memory',False,'No independent activated-memory label; TPEX prediction would not eliminate this competitor'),('cycling',False,'No separate label; construction filtered cycling; overlay cannot be called biological absence'),('IFN_ISG',False,'No separate label; construction filtered IFN-high; IFNG functional output not same as ISG'),('TPEX',True,'898 author-labeled reference cells, not current project target confirmation'),('TEX_terminal',True,'TEX and TEMRA exist but cytotoxic != exhaustion'),('MAIT',True,'529 reference-labeled cells; not proof project missing-feature TRAV1-2 is negative')]:bl.append(dict(state=name,label_present=present,limit=limit,scope='Actual reference labels + pinned construction source; no projection'))
put('reference_state_blindspots',bl)
backup=[dict(reference='Xue CD8 full model',status='METADATA_ONLY_BACKUP_REVIEW',source='https://huarc.net/v2/download/; https://github.com/WanluLiuLab/scAtlasVAE',observed='Author lists19957 gene raw matrix/HVG4000/full-CD8 checkpoint; repo BSD3-Clause software; broad CD8 parent advertised',labels='UNKNOWN_NOT_BODY_REVIEWED',source_independence='UNKNOWN',license='Software BSD3-Clause is not dataset/model license; data license not verified',version='huARdb v2 page; exact model build/version UNKNOWN',limit='Nature HTTP200 Client Challenge is NOT methods text; API rate-limit and main README404 retained; no body/model download'),dict(reference='Xue Tex submodel',status='METADATA_ONLY_BACKUP_REVIEW',source='https://huarc.net/v2/download/',observed='Tex supervised checkpoint listed separately; supposed Tex matrix hyperlink duplicates full CD8 HVG link',labels='UNKNOWN_NOT_BODY_REVIEWED',source_independence='UNKNOWN',license='Data/model license UNKNOWN',version='Exact checkpoint version UNKNOWN',limit='Tex-conditioned parent cannot establish whether arbitrary CD8 is Tex; no independent naive/activation discrimination verified')]
put('backup_reference_suitability',backup)
decision=[('Reference-conditional descriptive projection','USABLE_WITH_LIMITATIONS_FOR_DESCRIPTIVE_PROJECTION','Body valid/counts available;7labels/source biases/name mismatches; future authorization and frozen feature-ID handling required'),('Specific ordinary activation versus TPEX certification','UNSUITABLE_FOR_SPECIFIED_DISCRIMINATION','Missing activated-memory/cycling/ISG classes; source domain and prior selection; no target-specific calibration'),('Leakage-free independent validation','INPUT_UNRESOLVED','GSM-to-GSE no same project study only for resolved sources; donor/reused samples/three unit GSE routes unresolved'),('Current project identity upgrade','UNSUITABLE_FOR_SPECIFIED_DISCRIMINATION','No query mapped or independent functional validation; existing127/473 unchanged')]
put('reference_suitability_decision',pd.DataFrame(decision,columns=['use','executor_proposed_suitability','reason']))
put('implementation_revision_ledger',[dict(component='feature_coverage v1',issue='Selected first column of HVG table (order), not gene; produced false zero HVG overlap',impact='Only HVG coverage rows invalid in initial table; no expression or membership effect',correction='reference_feature_coverage_v2.csv explicit gene; asserts3000 unique and2920 sharedRNA; reverse reference-space coverage added',original_preserved=True),dict(component='cluster evidence v1',issue='DOIs/anchors in referenced lookup not inline',impact='Traceability presentation only',correction='cluster_literature_evidence_v2.csv embeds DOI/exact anchors; original44values unchanged',original_preserved=True),dict(component='transport',issue='Server Figshare metadata403 before body',impact='No bodydownload/read in failed stage',correction='Same official source local metadata200/bodyhashPASS, exact transfer to recovery01; once bodyread; no toy rerun',original_preserved=True)])
print('Versioned coverage corrected; source, overlap, training and suitability tables complete')
