"""Presentation-only clarification from saved summaries; never runs a model."""
import csv,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
T='HUMAN-GSE253903-PATIENT-SYMPTOM-PROGRAM-01'
def read(n):
    with (ROOT/f'results/tables/{T}_{n}_v1.csv').open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
grades=read('evidence_grades');loo=read('leave_one_patient_out');primary=read('primary_results')
for g in grades:
    l=[r for r in loo if r['program']==g['program']]
    changes=[abs(float(r['change_from_primary'])) for r in l]
    g['max_influence_patient_original']=g['max_influence_patient']
    if max(changes)==0:
        g['max_influence_patient']='NA'
        g['influence_reason']='ALL_NINE_CHANGES_ZERO_NO_DISTINCT_INFLUENTIAL_PATIENT'
    else:g['influence_reason']='LARGEST_ABSOLUTE_LEAVE_ONE_OUT_EFFECT_CHANGE'
    p=next(r for r in primary if r['program']==g['program'])
    g['measurement_limitation']='ALL_PRIMARY_PATIENT_MEDIANS_IDENTICAL_CI_NOT_ESTIMABLE_NOT_FUNCTIONAL_EQUIVALENCE' if float(p['sd_S'])==0 and float(p['sd_A'])==0 and float(p['delta'])==0 else 'SMALL_N_SELECTION_DEPTH_AND_COMPOSITION_LIMITED'
    g['canonical_interpretation']='REVIEWED_DISPLAY_CLARIFICATION_NUMERIC_RESULTS_UNCHANGED'
p=ROOT/f'results/tables/{T}_evidence_grades_reviewed_v1.csv'
with p.open('x',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(grades[0]));w.writeheader();w.writerows(grades)
print('Reviewed display sidecar saved; no statistic changed.')
