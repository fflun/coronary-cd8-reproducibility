"""Read-only matched RNA reuse and frozen cell-identity QA; no fit/test/normalization."""
from pathlib import Path
import json, hashlib, shutil
import numpy as np
import pandas as pd

R=Path(__file__).resolve().parents[1]
W=R/'results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1'
sources={}
def read(path):
    p=R/path
    sources[path]={'path':path,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
    return pd.read_csv(p)
def save(d,name): d.to_csv(W/'tables'/name,index=False,encoding='utf-8-sig',na_rep='NA')
members=pd.read_csv(W/'inputs/ADT_FORMAL_MEMBERSHIPS.csv')
cov=read('results/HUMAN_CD8_IFN_COMPOSITION_AND_SENSITIVITY_PREP_01_v1/tables/STAGE2_existing_formal_cell_covariates.csv')
rna=cov[cov.cohort=='GSE314596'].copy();rna['background']='RNA_P16'
base='results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/'
cells=read(base+'inputs/cells.csv');gates=read(base+'tables/cell_backgrounds.csv.gz');qc=read(base+'tables/TR_Tcm_library_QC.csv')
protein=cells.merge(gates[['cell_key','TR_Tcm']],on='cell_key',validate='one_to_one')
protein=protein[protein.TR_Tcm & protein.patient_unit.isin(qc.patient_unit)].copy()
protein['arm']=np.where(protein.is_AB,'candidate','reference');protein['background']='PROTEIN_TR_TCM'
keys=['background','cell_key','patient_unit','arm']
expected=pd.concat([rna[keys],protein[keys]],ignore_index=True)
assert set(map(tuple,expected[keys].to_numpy()))==set(map(tuple,members[keys].to_numpy()))
assert len(expected)==len(members)==1745 and members.cell_key.nunique()==1697
lib=read('results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/inputs/GSE314596/library_design.csv');lib['background']='RNA_P16'
qc['background']='PROTEIN_TR_TCM'
counts=members.groupby(['background','patient_unit','arm']).size().rename('frozen_n_cells').reset_index()
inc=counts.merge(pd.concat([lib,qc])[['background','patient_unit','arm','n_cells']],on=['background','patient_unit','arm'],validate='one_to_one')
inc=inc.rename(columns={'n_cells':'existing_RNA_n_cells'});inc['exact_cell_identity']='PASS';inc['counts_match']=inc.frozen_n_cells==inc.existing_RNA_n_cells
assert len(inc)==48 and inc.counts_match.all();save(inc,'INCLUSION_CHECK.csv')
mapping=[('HLA-DR','HLA-DRB1','related panel, not one-to-one'),('HLA-A.B.C','HLA-A','pan-HLA-I, not one-to-one'),('HLA-A.B.C','HLA-B','pan-HLA-I, not one-to-one'),('HLA-A.B.C','HLA-C','pan-HLA-I, not one-to-one'),('CD74.1','CD74','surface ADT vs RNA; not total intracellular CD74'),('CD38.1','CD38','different modalities'),('CD69.1','CD69','different modalities')]
spec=[('RNA_P16','results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/GSE314596/','full_nondefinition_rank.csv','patient_deltas.csv','q_BH_full_nondefinition',1159),('PROTEIN_TR_TCM',base+'tables/','TR_Tcm_all_genes.csv','TR_Tcm_patient_deltas.csv','q_BH_all',780)]
effects=[];deltas=[]
for bg,prefix,e,d,qcol,bh in spec:
    ef=read(prefix+e);de=read(prefix+d)
    assert ef.feature_id.is_unique and de.feature_id.is_unique
    patients=sorted(members.loc[members.background==bg,'patient_unit'].unique())
    assert set(patients)<=set(de.columns)
    for adt,gene,caution in mapping:
        a=ef[ef.feature_id==gene];b=de[de.feature_id==gene]
        assert len(a)<=1 and len(b)<=1
        effects.append(dict(background=bg,ADT_feature=adt,RNA_feature=gene,comparison='AB_minus_CU',existing_logFC=a.iloc[0].logFC if len(a) else np.nan,existing_P=a.iloc[0].PValue if len(a) else np.nan,existing_q=a.iloc[0][qcol] if len(a) else np.nan,existing_BH_n=bh,q_field=qcol,status='EXISTING_MATCHED_OUTPUT' if len(a) else 'NO_EXISTING_MATCHED_OUTPUT',source=prefix+e,interpretation_boundary=caution))
        for pat in patients:
            v=b.iloc[0][pat] if len(b) else np.nan
            deltas.append(dict(background=bg,ADT_feature=adt,RNA_feature=gene,patient_unit=pat,existing_delta_AB_minus_CU=v,scale='existing TMM log2CPM prior.count=2; NOT ADT median CLR',status='EXISTING_MATCHED_OUTPUT' if pd.notna(v) else 'NO_EXISTING_MATCHED_OUTPUT',source=prefix+d))
save(pd.DataFrame(effects),'RNA_EXISTING_MATCHED_EFFECTS.csv');save(pd.DataFrame(deltas),'RNA_EXISTING_MATCHED_PATIENT_DELTAS.csv')
assert len(effects)==14 and len(deltas)==168
assert sum(x['status']=='NO_EXISTING_MATCHED_OUTPUT' for x in effects)==2
assert sum(x['status']=='NO_EXISTING_MATCHED_OUTPUT' for x in deltas)==24
save(pd.DataFrame(sources.values()),'LOCAL_RNA_SOURCE_MANIFEST.csv')
receipt=dict(status='PASS_LOCAL_REUSE_ONLY',exact_membership_rows=1745,unique_cells=1697,overlap_cells=48,patient_arm_checks=48,effect_positions=14,existing_effect_rows=12,patient_delta_positions=168,existing_delta_values=144,missing_feature='CD38 in both existing matched outputs; does not mean unexpressed',new_normalizations=0,new_models=0,new_tests=0,ADT_export_received=False,sources=len(sources))
(W/'receipts/LOCAL_RNA_REUSE_QA.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print(json.dumps(receipt))
