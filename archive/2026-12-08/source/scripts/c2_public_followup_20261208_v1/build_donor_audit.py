"""Public clinical-record linkage audit, not an expression analysis or donor-ID certification."""
from audit_sources import ROOT,OUT,SRC,sha,dump
from pathlib import Path
import pandas as pd,re,json
TAB=ROOT/'results/tables/C2_DONOR_AND_PUBLIC_OPTIONS_20261208_v1'
TAB.mkdir(parents=True,exist_ok=True)
mainpath=ROOT/'results/HUMAN_CLINICAL_CROSSWALK_02_v1/run01/sources/NIHMS2195233-supplement-Supplemental_Table_1.csv'
oldmeta=ROOT/'results/C2_CD127_RNA_COUPLING_20261208_v1/run01/literature/GSE217494_sample_metadata_distinct.csv'
basepath=ROOT/'results/tables/C2_CD127_RNA_COUPLING_20261208_v1/T05_patient_joint_table_all26.csv'
clinical=pd.read_csv(mainpath,skiprows=1,dtype=str).fillna('')
hf=pd.read_csv(OUT/'HF_TableS1_clinical_raw.csv',skiprows=2,dtype=str).fillna('')
hf['harvest_date_iso']=(pd.Timestamp('1899-12-30')+pd.to_timedelta(pd.to_numeric(hf['Date of harvest']),unit='D')).dt.strftime('%Y-%m-%d')
base=pd.read_csv(basepath,dtype=str).fillna('')
frozen=[mainpath,oldmeta,basepath,ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md',ROOT/'AGENTS.md']
before={str(p.relative_to(ROOT)):sha(p) for p in frozen}
def eq(a,b):
 a=str(a).strip();b=str(b).strip()
 try:return abs(float(a.rstrip('%'))-float(b.rstrip('%')))<1e-7
 except ValueError:return a==b
def numdiff(a,b):
 try:return abs(float(a.rstrip('%'))-float(b.rstrip('%')))
 except ValueError:return None
# All manually reviewed candidates are explicit, with conflicts retained. These are NOT assigned patient IDs.
pairs=[('sample6','T1042','A',''),('sample12','T1053','A',''),('sample15','T1060','A',''),('sample17','T1055','A',''),('sample29','T1078','A',''),('sample30','T1083','A',''),('sample34','D21-06-09','A','冠脉日期9/6/21有日月格式歧义；标签D21-06-09及其他临床字段支持6月9日'),('sample39','D1118','A',''),('sample9','T1049','B','性别M/F冲突；日期、年龄、BMI、EF、CO和病因一致'),('sample28','D23-01-21','B','EF 37/27；冠脉sample26作者Donor与临床ICM不一致，既有编号链接未决'),('sample32','D26-03-21','B','冠脉日期原值21/19/3不合法，BMI原值29/16；不静默修成19 Mar和29.16'),('sample41','D1119','B','EF 74/73；其他关键字段一致'),('sample27','T1117','C','仅人口学病因接近；不同取材日期、LVAD/Txp、BMI、EF、CO；既有冠脉编号也存在歧义'),('sample27','T1131','C','仅人口学病因接近；不同取材日期、LVAD/Txp、BMI、EF、CO；既有冠脉编号也存在歧义'),('sample2','T1149','C','人口学病因一致，但取材间隔与LVAD/Txp不同；不能排除同一人纵向取材，也不能认定同一人')]
fields=['Age','Sex','Race','HF etiology','BMI','EF','CO','HTN','DM','MI','Stent','CABG','CKD','Smoker']
rows=[];details=[]
for hs,ml,grade,note in pairs:
 h=hf.loc[hf.SampleID.eq(hs)].iloc[0];m=clinical.loc[clinical.Label.eq(ml)].iloc[0]
 matches=[];conflicts=[]
 for f in fields:
  same=eq(h[f],m[f]);(matches if same else conflicts).append(f)
  details.append({'HF_sample':hs,'coronary_clinical_label':ml,'field':f,'HF_value':h[f],'coronary_value':m[f],'equal_after_whitespace_numeric_format':same})
 if grade=='A':assert all(eq(h[f],m[f]) for f in fields[:7])
 b=base.loc[base.donor_label.str.strip().eq(ml)]
 rows.append({'HF_sample':hs,'coronary_clinical_label_candidate':ml,'evidence_grade':grade,'meaning':{'A':'强支持临床记录重叠；非作者直接ID桥接','B':'高度疑似重叠但有源表冲突','C':'人口信息相近；不足认定或排除纵向重复'}[grade], 'HF_harvest':h.harvest_date_iso,'coronary_date_raw':m['Date of Tx'],'HF_Txp_LVAD':h['Txp/LVAD'],'coronary_Txp_LVAD':m['Txp/LVAD'],'n_matching_of_14_fields':len(matches),'conflicting_fields':';'.join(conflicts),'note':note,'current_work_sample':';'.join(b.sample_batch),'current_primary_eligible':';'.join(b.primary_eligible),'current_unique_clinical':';'.join(b.unique_clinical)})
pd.DataFrame(rows).to_csv(TAB/'T01_cross_study_record_candidates.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(details).to_csv(TAB/'T02_field_by_field_evidence.csv',index=False,encoding='utf-8-sig')
hf.to_csv(TAB/'T03_HF22_published_clinical.csv',index=False,encoding='utf-8-sig')
status=[]
for _,h in hf.iterrows():
 rr=[r for r in rows if r['HF_sample']==h.SampleID]
 status.append({'HF_sample':h.SampleID,'HF_group_published':h['HF etiology'],'highest_evidence_grade':min((r['evidence_grade'] for r in rr),default='D'),'candidate_labels':';'.join(r['coronary_clinical_label_candidate'] for r in rr),'independent_donor_certified':False,'decision':'不得作为已认证独立供体；本轮不建立正式配对或剔除名单'})
pd.DataFrame(status).to_csv(TAB/'T04_all22_independence_status.csv',index=False,encoding='utf-8-sig')
# GEO metadata-only eligibility of the newly identified clinical RNA cohort.
soft=(SRC/'GSE289422_family.soft').read_text()
grows=[]
for block in soft.split('^SAMPLE = ')[1:]:
 row={'GSM':block.splitlines()[0].strip()}
 for key,val in re.findall(r'!Sample_characteristics_ch1 = ([^:\n]+): ([^\n]*)',block):row[key]=val.strip()
 row['title']=re.search(r'!Sample_title = ([^\n]+)',block).group(1)
 row['processed_matrix_url']=re.search(r'!Sample_supplementary_file_\d+ = ([^\n]+matrix\.mtx\.gz)',block).group(1)
 grows.append(row)
pd.DataFrame(grows).to_csv(TAB/'T05_GSE289422_44_public_metadata.csv',index=False,encoding='utf-8-sig')
assert len(grows)==44
assert len(hf)==22 and len({x['HF_sample'] for x in rows if x['evidence_grade']=='A'})==8
after={str(p.relative_to(ROOT)):sha(p) for p in frozen}
assert before==after
receipt={'date':'2026-12-08','scope':'Metadata/source eligibility only; no expression read or scientific recomputation','HF_library_count':22,'A_strong_record_overlap':8,'B_likely_overlap_with_source_conflicts':4,'C_weak_candidates_unique_HF_samples':2,'D_no_identified_candidate':8,'certified_independent_donors':None,'author_direct_cross_study_ID_bridge':False,'GSE289422_libraries':44,'GSE289422_disease_counts':pd.DataFrame(grows).disease.value_counts().to_dict(),'frozen_unchanged':before,'checks_passed':True}
dump(OUT/'audit_receipt.json',receipt)
print(pd.DataFrame(rows).to_string(index=False));print(json.dumps(receipt,ensure_ascii=False,indent=2))
