"""Read-only reconstruction of existing gates, not a new scientific cell definition."""
from pathlib import Path
import json, hashlib, platform
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'reports/GSE190570与修订汇报独立复核_20261203_v1'
OUT.mkdir(exist_ok=True,parents=True)
def valley(x,ql,qh):
    hist,edges=np.histogram(x,bins=60,range=(np.min(x),np.max(x)))
    centers=(edges[:-1]+edges[1:])/2
    sm=np.convolve(hist,np.array([1,2,3,2,1])/9,mode='same')
    limits=np.quantile(x,[ql,qh])
    eligible=np.flatnonzero((centers>=limits[0])&(centers<=limits[1]))
    j=eligible[np.argmin(sm[eligible])]
    return centers[j],{'position_in_search':int(np.flatnonzero(eligible==j)[0]),'search_bins':len(eligible),'cdf_at_threshold':float(np.mean(x<centers[j])),'local_minimum':bool(0<j<len(sm)-1 and sm[j]<sm[j-1] and sm[j]<sm[j+1])}
synthetic=np.log1p(np.arange(1000))
cut,detail=valley(synthetic,.25,.85)
assert np.isfinite(cut)
(OUT/'gating_preflight.json').write_text(json.dumps({'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'synthetic_histogram_PASS':True,'real_data_read':False},indent=2),encoding='utf-8')
raw=ROOT/'data/raw/GSE190570_CAD_PBMC_CITEseq'
m0=pd.read_csv(raw/'GSE190570_Metadata.csv.gz')
a0=pd.read_csv(raw/'GSE190570_Antibodies_Raw.csv.gz')
r0=pd.read_csv(raw/'GSE190570_Genes_Raw.csv.gz')
summary={'rows':{'metadata':len(m0),'adt':len(a0),'rna':len(r0)},'duplicates':{name:int(x.Cell_Index.duplicated().sum()) for name,x in [('metadata',m0),('adt',a0),('rna',r0)]}}
m=m0.dropna(subset=['Group','Pat_ID']).set_index('Cell_Index')
a=a0.set_index('Cell_Index').loc[m.index];r=r0.set_index('Cell_Index').loc[m.index]
a.columns=[c.split('|')[0] for c in a.columns]
a=a.loc[:,~a.columns.str.startswith('Streptavidin')]
log=np.log1p(a);clr=log.sub(log.mean(axis=1),axis=0)
pure=pd.Series(False,index=m.index);gate_audit=[];flagall=[]
lineage={'CD3':(.25,.70),'CD8':(.55,.90),'CD4':(.50,.85),'CD14':(.45,.82),'CD19':(.70,.95)}
for pl,idx in m.groupby('Plate_ID').groups.items():
    s=clr.loc[idx]; cuts={}
    for mk,(lo,hi) in lineage.items():
        cut,diag=valley(s[mk].to_numpy(),lo,hi);cuts[mk]=cut
        gate_audit.append({'layer':'lineage','plate':pl,'marker':mk,'threshold':cut,**diag})
    pure.loc[idx]=(s.CD3>=cuts['CD3'])&(s.CD8>=cuts['CD8'])&(s.CD4<cuts['CD4'])&(s.CD14<cuts['CD14'])&(s.CD19<cuts['CD19'])&(r.loc[idx,'CD4']==0)
m8=m.loc[pure];c8=clr.loc[pure];r8=r.loc[pure]
f=pd.DataFrame(index=m8.index)
gates={'CD197':(.25,.85),'CD45RA':(.15,.85),'CD45RO':(.15,.85),'CD95':(.15,.85),'CD69':(.40,.92),'CD127':(.15,.80)}
for pl,idx in m8.groupby('Plate_ID').groups.items():
    for mk,(lo,hi) in gates.items():
        cut,diag=valley(c8.loc[idx,mk].to_numpy(),lo,hi)
        f.loc[idx,mk]=c8.loc[idx,mk]>=cut
        gate_audit.append({'layer':'substate','plate':pl,'marker':mk,'threshold':cut,**diag})
f=f.astype(bool)
ra=c8.CD45RA>c8.CD45RO
actual=f.CD197&ra&f.CD95
named=f.CD197&f.CD45RA&f.CD95
triple=f.CD197&f.CD69&f.CD95
cyto=(r8[['GZMB','PRF1','GNLY']].sum(axis=1)>0)
early=(r8[['TCF7','LEF1','CCR7','SELL']].sum(axis=1)>0)&~cyto
summary.update({'n_valid':len(m),'n_cd8':len(m8),'n_patients':m.Pat_ID.nunique(),'n_tscm_actual_RA_gt_RO':int(actual.sum()),'n_tscm_if_reported_RA_positive_gate':int(named.sum()),'actual_tscm_RA_gate_negative':int((actual&~f.CD45RA).sum()),'RA_gate_only_count':int((named&~actual).sum()),'n_triple':int(triple.sum()),'triple_earlyRNA':int((triple&early).sum()),'triple_cytotoxicRNA':int((triple&cyto).sum()),'triple_TCF7':int((triple&(r8.TCF7>0)).sum()),'n_CD69_CD95_no_CCR7':int((f.CD69&f.CD95).sum()),'triple_patients':m8.loc[triple,'Pat_ID'].nunique(),'earlyRNA_n':int(early.sum()),'ADT_features':len(a.columns),'RNA_features':len(r.columns)})
checks=[]
t2=pd.read_csv(ROOT/'results/CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261203_v1/tables/T2_Patient40_Clinical_Multimodal_Table.csv').set_index('Pat_ID')
for pid,idx in m8.groupby('Pat_ID').groups.items():
    checks.append({'Pat_ID':pid,'n_cd8_reconstructed':len(idx),'n_cd8_saved':int(t2.loc[pid,'n_PureCD8']),'tscm_reconstructed':int(actual.loc[idx].sum()),'tscm_saved':int(t2.loc[pid,'n_Surf_TSCM']),'triple_reconstructed':int(triple.loc[idx].sum()),'triple_saved':int(t2.loc[pid,'n_Surf_Early_CD69pCD95p'])})
pd.DataFrame(checks).to_csv(OUT/'gate_count_reconciliation.csv',index=False)
pd.DataFrame(gate_audit).to_csv(OUT/'threshold_search_diagnostics.csv',index=False)
(OUT/'raw_gate_audit.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
files=list(raw.glob('*.gz'))+[ROOT/'scripts/run_gse190570_cad_clinical_validation_20261203.py']+list((ROOT/'results/CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261203_v1').rglob('*'))
hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files if p.is_file()}
(OUT/'reviewed_input_sha256.json').write_text(json.dumps(hashes,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
print(pd.DataFrame(gate_audit).query("layer=='substate'").to_string(index=False))
