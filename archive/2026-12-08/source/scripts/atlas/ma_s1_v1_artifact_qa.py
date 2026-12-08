"""Independent output-rule reconstruction; no expression RDS or human reads."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from PIL import Image,ImageOps,ImageDraw
root=Path(__file__).resolve().parents[2]; run=root/'results/MA_S1_v1/run01';t=run/'tables'
def read(n):return pd.read_csv(t/(n+'.csv'))
checks=[]
def ck(n,b):
    checks.append({'check':n,'passed':bool(b)})
    if not b: raise AssertionError(n)
s=read('cell_program_scores').set_index('cell_key'); f=read('thresholds_and_working_flags').set_index('cell_key')
raw=read('cell_marker_evidence').pivot(index='cell_key',columns='gene',values='raw_count').reindex(s.index)
pr=pd.read_csv(root/'results/tables/MA-S1_mouse_programs_v1.tsv',sep='\t');pc=read('panel_interpretability');th=read('cohort_thresholds')
ck('1757 unique and ordered flags',len(s)==1757 and s.index.is_unique and s.index.equals(f.index))
ck('8 clusters 5 cohorts 29 registered units',s.cluster.nunique()==8 and s.cohort.nunique()==5 and s.registered_unit.nunique()==29)
ck('31 frozen inputs pre/post',len(read('input_pre_post'))==31 and read('input_pre_post').unchanged.all())
ck('analysis QC',read('qc_checks').passed.all())
ck('Wang70 retained',s.Wang70.sum()==70)
panels={r.program:r.genes.split(';') for r in pr.itertuples()}
ck('coverage panel rows',len(pc)==90 and len(th)==270)
boundary=['NK_boundary','myeloid_boundary','gdT_boundary','innate_like_boundary','CD4_Treg_boundary','IFN_response','IEG_stress','cycling']
def or_genes(gs):
    v=raw[gs]; out=v.gt(0).any(axis=1).astype('boolean');out[~out & v.isna().any(axis=1)]=pd.NA;return out
for q,qn in [(.75,'Q75'),(.67,'Q67'),(.8,'Q80')]:
    h=pd.DataFrame(index=s.index)
    for p,gs in panels.items():
        h[p]=pd.Series(pd.NA,index=s.index,dtype='boolean')
        for co,sub in s.groupby('cohort'):
            ix=sub.index;cov=pc[(pc.cohort==co)&(pc.program==p)].iloc[0]
            present=raw.loc[ix,gs].notna().any().sum();minimum=2 if p=='CD8_support' else max(3,int(np.ceil(.6*len(gs))))
            ck(f'coverage {co} {p} {qn}',present==cov.n_present and minimum==cov.min_features)
            det=raw.loc[ix,gs].gt(0).sum(axis=1)
            ck(f'detection {co} {p} {qn}',np.array_equal(det,sub[p+'_detect_n']))
            v=sub[p+'_score'];tr=th[(th.cohort==co)&(th.program==p)&(th.Q==q)].iloc[0]
            if present<minimum:
                ck(f'NA preserved {co} {p} {qn}',v.isna().all() and pd.isna(tr.threshold));continue
            cutoff=v.quantile(q,interpolation='linear')
            ck(f'quantile {co} {p} {qn}',np.isclose(cutoff,tr.threshold,atol=1e-13))
            h.loc[ix,p]=((v>0)&(v>=cutoff-1e-14)&(det>=2)).astype('boolean')
            ck(f'high count {co} {p} {qn}',h.loc[ix,p].sum()==tr.n_high)
    joint=h.memory_preservation & or_genes(['Tcf7','Lef1']) & or_genes(['Slamf6','Id3','Bcl6','Myb']) & h.checkpoint_context & or_genes(['Pdcd1','Tox']) & ~h.terminal_exhaustion & ~h.cytotoxic
    joint[h[['memory_preservation','checkpoint_context','terminal_exhaustion','cytotoxic']].isna().any(axis=1)]=pd.NA
    b=h[boundary].fillna(False).any(axis=1).astype('boolean');b[~b & h[boundary].isna().any(axis=1)]=pd.NA
    b=b|s.original_mixed|s.Wang70
    cls=pd.Series('NO_JOINT_WORKING_FLAG',index=s.index);cls[joint.isna()]='UNRESOLVED'
    cls[(joint&~b).fillna(False)]='cleaner_joint_evidence';cls[(joint&b).fillna(False)]='joint_evidence_with_boundary';cls[joint.fillna(False)&b.isna()]='UNRESOLVED'
    expected=read('sensitivity_cell_changes');expected=expected[expected.sensitivity==qn].set_index('cell_key').reindex(s.index)
    ck('joint reconstruction '+qn,joint.fillna(False).astype(bool).equals(expected.view_joint.fillna(False).astype(bool)))
    ck('class reconstruction '+qn,cls.equals(expected.view_class))
    if qn=='Q75':
        for p in panels:ck('primary high flags '+p,h[p].fillna(False).astype(bool).equals(f[p+'_high'].fillna(False).astype(bool)))
for r in read('pattern_representation').itertuples():
    sub=f if r.cohort=='ALL' else f[f.cohort==r.cohort]
    ix=sub.joint_flag if r.pattern=='joint' else sub.joint_class.eq(r.pattern)
    u=sub.loc[ix.fillna(False),'registered_unit'].value_counts();ck('representation '+r.cohort+' '+r.pattern,int(ix.sum())==r.n and int((u>=3).sum())==r.units_ge3)
local=[]
for r in read('staging_manifest').itertuples():
    if r.location!='local':continue
    p=Path(r.path);actual=hashlib.sha256(p.read_bytes()).hexdigest();local.append(dict(path=str(p),expected_sha256=r.sha256,post_sha256=actual,unchanged=actual==r.sha256))
    if r.relative_path!='STATUS.md':ck('local frozen '+r.relative_path,actual==r.sha256)
pd.DataFrame(local).to_csv(t/'local_source_post_hash.csv',index=False)
pd.DataFrame(checks).to_csv(t/'independent_artifact_qc.csv',index=False)
# Review contact sheets only; scientific PNGs remain untouched.
files=sorted((run/'figures').glob('*.png'))
for batch in range(0,len(files),4):
    page=Image.new('RGB',(1800,1200),'white');d=ImageDraw.Draw(page)
    for j,p in enumerate(files[batch:batch+4]):
        im=Image.open(p);thumb=ImageOps.contain(im,(890,560));x=(j%2)*900;y=(j//2)*600
        page.paste(thumb,(x,y+30));d.text((x+5,y+5),p.name,fill='black')
    page.save(run/'report'/f'visual_qa_contact_{batch//4+1}.png')
print(json.dumps({'checks':len(checks),'all_passed':all(x['passed'] for x in checks),'figure_count':len(files),'joint':int(f.joint_flag.sum()),'classes':f.loc[f.joint_flag,'joint_class'].value_counts().to_dict()}))
j=f[f.joint_flag]
print(j[['cohort','cluster','registered_unit','joint_class','activation_context_high','naive_Tcm_high','GZMK_associated_high','IFN_response_high','IEG_stress_high','cycling_high']].to_string())
d=read('depth_diagnostics');print(d[d.program.isin(['memory_preservation','checkpoint_context'])].to_string(index=False))
ref=read('reference_overlap');print(ref[ref.reference_b.eq('joint')].to_string(index=False))
