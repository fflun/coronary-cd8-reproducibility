"""Frozen overlay/key preflight and protein-only remote control. No expression read."""
import csv,json,hashlib
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/MA_ID_ADT_EXPLORATORY_01_v1/run01'
MARKERS='CD279 CD62L CD127 Sca1 CD49d CX3CR1 CD103 CD3 CD8a CD4 NK11 TCRgd CD11b Ly6G CD19'.split()
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rs):
    rs=list(rs);keys=list(dict.fromkeys(k for r in rs for k in r))
    with Path(p).open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows({k:'NA' if v is None else v for k,v in r.items()} for r in rs)
def tr(x):return True if str(x).upper() in ['TRUE','1'] else False if str(x).upper() in ['FALSE','0'] else None
def AND(*v):return False if False in v else None if None in v else True
def OR(*v):return True if True in v else None if None in v else False
def NOT(v):return None if v is None else not v
def views(r):
    t=lambda k:tr(r[k])
    return dict(N=AND(t('naive_Tcm_high'),NOT(t('checkpoint_context_high'))),M=AND(OR(t('memory_support_high'),t('GZMK_associated_high')),NOT(t('checkpoint_context_high')),NOT(t('activation_context_high')),NOT(t('IEG_stress_high'))),A=AND(t('activation_context_high'),OR(t('memory_preservation_high'),t('memory_support_high'),t('GZMK_associated_high'))))
def main():
    RUN.mkdir(parents=True,exist_ok=False)
    for d in ['tables','figures','logs']: (RUN/d).mkdir()
    freeze=ROOT/'results/tables/MA-ID-ADT-EXPLORATORY-01_task_freeze_v1.json';f=json.loads(freeze.read_text(encoding='utf-8-sig'))
    rev=json.loads((ROOT/'results/tables/MA-GDT-ALIAS-TR1_reviewed_freeze_v1.json').read_text(encoding='utf-8-sig'))
    extra=['reports/MA-GDT-ALIAS-TR1_controller_adjudication_v1.md','results/MA_GDT_ALIAS_TR1_v1/run02/tables/CD8_boundary_shadow.csv','results/MA_GDT_ALIAS_TR1_v1/run02/tables/upstream_membership_shadow.csv']
    entries=f['inputs']+[r for r in rev['artifacts'] if r['path'] in extra]
    for p in [freeze,ROOT/'STATUS.md',ROOT/'reports/MA-U1_controller_acceptance_v1.md']:
        entries.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
    pre=[];checks=[]
    def ck(n,v):checks.append(dict(check=n,passed=v));assert v,n
    for r in entries:
        p=ROOT/r['path'];h=sha(p);n=p.stat().st_size;ck('input '+r['path'],h==r['sha256'] and n==r['bytes']);pre.append(dict(path=str(p),bytes=n,sha256=h))
    write(RUN/'tables/input_pre.csv',pre)
    rna=read(ROOT/'results/MA_R2_v1/run01/tables/S1_flags_readonly.csv');orig=read(ROOT/'results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv');layer=read(ROOT/'results/MA_GDT_ALIAS_TR1_v1/run02/tables/layer_membership_v1.csv');overlay=read(ROOT/'results/MA_GDT_ALIAS_TR1_v1/run02/tables/ADT_exploration_input_overlay.csv');shadow=read(ROOT/'results/MA_GDT_ALIAS_TR1_v1/run02/tables/CD8_boundary_shadow.csv')
    rm={r['cell_key']:r for r in rna};lm={r['cell_key']:r for r in layer};om={r['cell_key']:r for r in orig};sm={r['cell_key']:r for r in shadow}
    ck('1757 unique all universes',len(rna)==len(layer)==len(orig)==1757 and len(rm)==len(lm)==len(om)==len(sm)==1757 and set(rm)==set(lm)==set(om)==set(sm))
    ck('315 15 13 frozen',sum(tr(r['L2_memory_preserving_exploratory']) is True for r in layer)==315 and sum(tr(r['L3_memory_checkpoint_context']) is True for r in layer)==15 and sum(tr(r['joint_flag']) is True for r in rna)==13)
    ck('95 entry conflicts',sum(r['lineage_review']=='ENTRY_CONFLICT_REVIEW_HOLD' for r in layer)==95)
    for key,r in rm.items():ck('RNA semantic '+key,all((tr(v) is not None and tr(v)==tr(om[key][k])) or v==om[key][k] or v.upper() in ['NA','NAN',''] and om[key][k].upper() in ['NA','NAN',''] for k,v in r.items()))
    cw=[r for r in read(ROOT/'results/MA_L1_v1/run02/MA_L1_v1_barcode_crosswalk.csv') if r['cell_key'] in rm]
    ck('607 exact and unique',len(cw)==len({r['cell_key'] for r in cw})==607 and len({(r['dataset'],r['library'],r['raw_barcode']) for r in cw})==607)
    locked=[]
    for c in cw:
        k=c['cell_key'];r=rm[k];l=lm[k]
        ck('unit/cohort closure '+k,c['biological_unit']==r['registered_unit']==l['unit'] and c['dataset']==r['cohort']==l['cohort'] and c['CD8_status']=='KEEP')
        conflict=l['lineage_review']=='ENTRY_CONFLICT_REVIEW_HOLD';ck('shadow closure '+k,conflict==(sm[k]['upstream_shadow_CD8']=='HOLD'))
        locked.append(dict(**r,**{k:v for k,v in c.items() if k not in r},lineage_review=l['lineage_review'],joint_reviewed_overlay=l['joint_reviewed_overlay'],entry_conflict=conflict,L2=tr(l['L2_memory_preserving_exploratory']),target=tr(l['L2_entry_conflict_free']),**{'view_'+k:v for k,v in views(r).items()}))
    ck('106target2joint',sum(r['target'] is True for r in locked)==106 and sum(tr(r['joint_flag']) is True for r in locked)==2)
    ck('109 mapped L2 3conflict',sum(r['L2'] is True for r in locked)==109 and sum(r['L2'] is True and r['entry_conflict'] for r in locked)==3)
    ck('66plus40',sum(r['target'] is True and r['cohort']=='Lavillegrand2024' for r in locked)==66 and sum(r['target'] is True and r['cohort']=='Slenders2022' for r in locked)==40)
    mapped={r['cell_key'] for r in locked}
    ck('frozen overlay mapped target equality',{r['cell_key'] for r in overlay if tr(r['ADT_exact_mapped']) is True and tr(r['L2_entry_conflict_free']) is True}=={r['cell_key'] for r in locked if r['target'] is True})
    write(RUN/'tables/cell_role_prelock.csv',sorted(locked,key=lambda r:r['cell_key']))
    write(RUN/'tables/mapping_missingness.csv',[dict(cell_key=k,cohort=r['cohort'],L2=lm[k]['L2_memory_preserving_exploratory'],joint=r['joint_flag'],entry_review=lm[k]['lineage_review'],ADT_scope='MAPPED_ALLOWED' if k in mapped else 'NOT_EVALUATED_NO_CURRENT_ADT',membership_modified=False) for k,r in sorted(rm.items())])
    control=dict(task='MA-ID-ADT-EXPLORATORY-01',markers=MARKERS,raw_files=read(ROOT/'results/tables/MA-L1_input_manifest_v1.csv'),feature_inventory=read(ROOT/'results/tables/MA-L1_feature_inventory_v1.csv'),crosswalk=cw,workers=1,reason='live shared load ~87; sequential three-library streaming sufficient; CPU1 internal threads1 <= resource ceiling',rna_prelock_sha256=sha(RUN/'tables/cell_role_prelock.csv'))
    with (RUN/'remote_control.json').open('x',encoding='utf-8') as out:json.dump(control,out,ensure_ascii=False,indent=2)
    write(RUN/'tables/preflight_QC.csv',checks)
    with (RUN/'logs/active.log').open('x',encoding='utf-8') as out:out.write(datetime.now(timezone.utc).isoformat()+' User explicitly authorized frozen ADT exploratory task; prelock complete; membership unchanged; no new protein read yet.\n')
    print(json.dumps(dict(cells=607,targets=106,joint=2,preflight_checks=len(checks),control_sha256=sha(RUN/'remote_control.json'))))
if __name__=='__main__':main()
