"""Supplemental availability counts and fixed-pair routing only; no protein effects."""
from pathlib import Path
import pandas as pd,json
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2/qa_v1'
SRC=OUT.parent/'collected/original'
def read(p):return pd.read_csv(p,dtype=str,keep_default_na=False)
def tf(s):return s.str.lower().eq('true')
x=read(SRC/'tables/exact_cell_crosswalk.csv').set_index('barcode',drop=False)
p=read(SRC/'inputs/frozen_pair_trace_prelock.csv')
p=p[['barcode','dataset','unit_id','cluster','pairing_candidate_barcode']].copy()
p['reference_source_mapped']=p.barcode.map(tf(x.source_cell_hit));p['candidate_source_mapped']=p.pairing_candidate_barcode.map(tf(x.source_cell_hit));p['both_mapped']=p.reference_source_mapped&p.candidate_source_mapped
p['original_pair_retained']=True;p.to_csv(OUT/'fixed_pair_ADT_availability.csv',index=False)
pop=['candidate_full127','primary126','unmatched1','fixed_reference630','reference_N','reference_M','reference_A']
rows=[]
for keys,g in x.groupby(['dataset','unit_id','unit_level']):
    a=dict(dataset=keys[0],unit_id=keys[1],unit_level=keys[2],independent_donor_inference='NOT_AUTHORIZED')
    for role in pop:
        a[role+'_denominator']=int(tf(g[role]).sum());a[role+'_mapped']=int((tf(g[role])&tf(g.source_cell_hit)).sum())
    rows.append(a)
u=pd.DataFrame(rows);u.to_csv(OUT/'population_unit_coverage.csv',index=False)
summary=dict(candidate_positive_units=int((u.candidate_full127_mapped>0).sum()),fixed_pairs_both_mapped=int(p.both_mapped.sum()),candidate_primary_with_one_or_more_original_ref_mapped=p.loc[p.both_mapped,'pairing_candidate_barcode'].nunique(),candidate_primary_mapped_no_original_ref=int(tf(x.primary126).mul(tf(x.source_cell_hit)).sum()-p.loc[p.both_mapped,'pairing_candidate_barcode'].nunique()),probes=len(pd.read_csv(SRC/'tables/authorized_value_probes.csv')))
for ref in ['fixed_reference630','reference_N','reference_M','reference_A']:
    summary[ref+'_same_unit_with_candidate_n']=int(((u.candidate_full127_mapped>0)&(u[ref+'_mapped']>0)).sum())
(OUT/'availability_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary));print(u.loc[u.candidate_full127_denominator>0].to_csv(index=False))
