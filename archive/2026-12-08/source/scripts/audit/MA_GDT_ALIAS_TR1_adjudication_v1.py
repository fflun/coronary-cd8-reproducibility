"""Small-table shadow reconciliation + prespecified layer overlay, no new scores."""
import csv,json,hashlib
from pathlib import Path
from collections import Counter,defaultdict
R=Path(__file__).resolve().parents[2];O=R/'results/MA_GDT_ALIAS_TR1_v1/run02';D=O/'tables'
def rd(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def wr(n,z):
 with (D/(n+'.csv')).open('x',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(z[0]));w.writeheader();w.writerows(z)
def T(r,k):return r[k].upper()=='TRUE'
f=rd(R/'results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv')
raw=rd(D/'gamma_counts_15593.csv');sh=rd(D/'upstream_membership_shadow.csv');ov=rd(D/'CD8_boundary_shadow.csv')
si={r['cell_key']:r for r in sh};oi={r['cell_key']:r for r in ov};ri={r['cell_key']:r for r in raw}
assert len(raw)==len(sh)==15593 and len(f)==len(ov)==1757 and len(set(si))==15593
for r in raw:
 vals=[float(r[g]) for g in ['Trdc','Trgc1','Trgc2'] if r[g]!='NA']
 assert len(vals)==int(r['corrected_available'])
 if vals:assert sum(v>0 for v in vals)==int(r['corrected_detect'])
 assert T(si[r['cell_key']],'new_gdt_flag')==(any(v>0 for v in vals))
 for v in vals:assert v>=0 and v.is_integer()
assert not any(T(r,'T_changed') for r in sh)
layers=[];funnel=Counter()
for r in f:
 k=r['cell_key'];s=si[k];o=oi[k];v=ri[k]
 mh=T(r,'memory_preservation_high');b=mh and T(r,'memory_anchor') and T(r,'memory_additional_anchor')
 cx=b and T(r,'checkpoint_context_high');ca=cx and T(r,'context_anchor')
 jt=ca and r['terminal_exhaustion_high']=='FALSE' and r['cytotoxic_high']=='FALSE'
 assert jt==T(r,'joint_flag')
 for label,ok in [('memory_Q75_high',mh),('memory_dual_anchor_exploratory',b),('checkpoint_high_added',cx),('context_anchor_added',ca),('low_terminal_cytotoxic_joint',jt)]:funnel[label]+=int(ok)
 conflict=s['shadow_CD8']!='KEEP';unknown=o['gdT_high_corrected']=='NA'
 safety='ENTRY_CONFLICT_REVIEW_HOLD' if conflict else ('GDT_NOT_EVALUABLE_BOUNDARY' if unknown else 'NO_NEW_GDT_ENTRY_CONFLICT')
 joint_class='NOT_JOINT'
 if jt:joint_class='ENTRY_CONFLICT_REVIEW_HOLD' if conflict else ('BOUNDARY_UNFLAGGED_ON_EVALUATED_AXES' if o['joint_class_shadow']=='cleaner_joint_evidence' else o['joint_class_shadow'])
 layers.append(dict(cell_key=k,cohort=r['cohort'],unit=r['registered_unit'],tissue=r['tissue'],cluster=r['cluster'],
  L2_memory_preserving_exploratory=b,L2_entry_conflict_free=b and not conflict,L2_gdt_unmeasured=b and unknown,
  L3_memory_checkpoint_context=ca,old_joint_unchanged=jt,upstream_shadow_status=s['shadow_CD8'],
  lineage_review=safety,joint_reviewed_overlay=joint_class,gdT_program_high=o['gdT_high_corrected'],
  naive_Tcm_high=r['naive_Tcm_high'],activation_high=r['activation_context_high'],GZMK_high=r['GZMK_associated_high'],
  cytotoxic_high=r['cytotoxic_high'],terminal_high=r['terminal_exhaustion_high'],other_boundary=r['boundary_high'],
  original_ambient=r['original_ambient'],identity='NOT_ESTABLISHED',old_membership_modified=False))
wr('layer_membership_v1',layers);wr('funnel_audit',[dict(step=k,n=v,identity_label='NOT_GRANTED') for k,v in funnel.items()])
stats=[]
for co in sorted({r['cohort'] for r in layers}):
 z=[r for r in layers if r['cohort']==co];a=[r for r in sh if r['cohort']==co];n=[ri[r['cell_key']] for r in z if r['upstream_shadow_status']=='HOLD']
 stats.append(dict(cohort=co,CD8_original=len(z),new_entry_review_hold=len(n),multi_gene_in_new_holds=sum(int(r['corrected_detect'])>=2 for r in n),
  T_membership_changed=sum(T(r,'T_changed') for r in a),all_CD8_decision_changed=sum(T(r,'CD8_changed') for r in a),
  gamma_program_evaluable=sum(r['gdT_program_high']!='NA' for r in z),gamma_program_high=sum(r['gdT_program_high']=='TRUE' for r in z),
  broad_L2=sum(r['L2_memory_preserving_exploratory'] for r in z),broad_L2_entry_clear=sum(r['L2_entry_conflict_free'] for r in z),
  broad_L2_gdt_unknown=sum(r['L2_gdt_unmeasured'] for r in z),context_L3=sum(r['L3_memory_checkpoint_context'] for r in z),
  joint=sum(r['old_joint_unchanged'] for r in z),joint_entry_conflict=sum(r['old_joint_unchanged'] and r['upstream_shadow_status']=='HOLD' for r in z)))
wr('controller_impact_summary',stats)
subset=[]
for tag,ks in [('original70',{r['cell_key'] for r in rd(R/'results/A1_TR1_IR2_v2_run03/tables/targeted_70_keys.csv')}),
 ('original9',{r['cell_key'] for r in rd(R/'results/A1_TR1_IR2_v2_run03/tables/targeted_9_keys.csv')}),
 ('original13joint',{r['cell_key'] for r in layers if r['old_joint_unchanged']})]:
 for k in sorted(ks):subset.append(dict(set_name=tag,**si[k]))
wr('targeted_70_9_13_shadow',subset)
cw={r['cell_key']:r for r in rd(R/'results/MA_L1_v1/run02/MA_L1_v1_barcode_crosswalk.csv')}
adt=[]
for r in layers:
 if r['L2_memory_preserving_exploratory'] or r['old_joint_unchanged']:
  adt.append(dict(**r,ADT_exact_mapped=r['cell_key'] in cw,library=cw.get(r['cell_key'],{}).get('library','NA'),
      protein_status='NOT_EVALUATED_TASK_DESIGN_ONLY'))
wr('ADT_exploration_input_overlay',adt)
post=rd(D/'input_pre_post.csv');assert len(post)==21 and all(T(r,'pre_post_same') for r in post)
assert funnel=={'memory_Q75_high':429,'memory_dual_anchor_exploratory':315,'checkpoint_high_added':15,'context_anchor_added':15,'low_terminal_cytotoxic_joint':13}
res=dict(technical='PASS',T_changed=0,CD8_KEEP_to_HOLD=sum(r['old_CD8']=='KEEP' and r['shadow_CD8']=='HOLD' for r in sh),
 CD8_DROP_to_HOLD=sum(r['old_CD8']=='DROP' and r['shadow_CD8']=='HOLD' for r in sh),funnel=dict(funnel),
 joint_classes=dict(Counter(r['joint_reviewed_overlay'] for r in layers if r['old_joint_unchanged'])),
 broad_total=sum(r['L2_memory_preserving_exploratory'] for r in layers),broad_entry_clear=sum(r['L2_entry_conflict_free'] for r in layers),
 broad_gdt_unknown=sum(r['L2_gdt_unmeasured'] for r in layers),
 ADT_broad_mapped=sum(r['L2_memory_preserving_exploratory'] and r['ADT_exact_mapped'] for r in adt),
 ADT_broad_entry_clear=sum(r['L2_entry_conflict_free'] and r['ADT_exact_mapped'] for r in adt),
 inputs_pre_post=len(post),frozen_membership_modified=False)
with (O/'controller_reconciliation.json').open('x',encoding='utf-8') as w:json.dump(res,w,indent=2)
print(json.dumps(res))
