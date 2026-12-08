import numpy as np
import pandas as pd
import math
SPEC={'task': 'HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01', 'version': 'v1', 'status': 'DESIGN_FROZEN_NOT_AUTHORIZED_NOT_STARTED', 'primary_state': 'IL7R+ Naïve CD8 T cell', 'descriptive_state': 'LEF1+ Naïve CD8 T cell', 'entry': 'AUTHOR_POST_QC_CD8_EXCLUDING_AUTHOR_MAIT', 'expected_entry_n': 12818, 'normalize': 'log1p(10000 * raw_count / full_gene_library)', 'z_baseline': 'ALL_12_PATIENT_FIXED_NONMAIT_ENTRY_CELL_WEIGHTED', 'sd_ddof': 1, 'quantile_scope': 'WITHIN_PATIENT_ALL_FIXED_NONMAIT_ENTRY_NOT_STATE', 'quantile_method': 'linear_type7', 'quantiles': [0.5, 0.75], 'memory8': ['TCF7', 'LEF1', 'CCR7', 'SELL', 'IL7R', 'LTB', 'MAL', 'BCL2'], 'memory4': ['TCF7', 'LEF1', 'CCR7', 'IL7R'], 'terminal2': ['GZMB', 'FGFBP2'], 'effector4': ['GZMK', 'CCL5', 'NKG7', 'GZMH'], 'cytotoxic4': ['PRF1', 'GZMB', 'FGFBP2', 'GNLY'], 'membership_logic': 'TASKBOOK_SECTION_4_STATIC_PORT_OF_ORIGINAL_CODE', 'primary_candidate': 'A+B', 'primary_reference': 'C+U', 'sensitivity_reference': 'U', 'minimum_candidate': 5, 'minimum_reference': 10, 'minimum_patients': 6, 'depth_rule': 'CANDIDATES_WITHIN_REFERENCE_MINMAX_ON_BOTH_LOG1P_UMI_AND_NFEATURE', 'depth_readiness': 'ALL_ORIGINAL_ELIGIBLE_PATIENTS_RETAIN_5_10', 'allow_state_substitution': False, 'allow_threshold_tuning': False, 'allow_DE': False, 'allow_mapping': False, 'allow_original_membership_change': False, 'allow_Tpex_identity_call': False, 'workers_max': 2, 'threads_per_worker': 1, 'total_memory_GiB': 8, 'execution_authorized': False}
GENES=SPEC["memory8"]+SPEC["effector4"]+SPEC["cytotoxic4"]
LAYERS=["A","B","C","U"]

def z_scores(expr):
    if not np.isfinite(expr.to_numpy()).all(): raise ValueError('NONFINITE_DEFINITION_EXPRESSION')
    mu=expr.mean();sd=expr.std(ddof=1)
    if not (sd>0).all(): raise ValueError('ZERO_VARIANCE_DEFINITION_GENE')
    return (expr-mu)/sd,mu,sd

def assign_layers(expr, raw, patient):
    """Same branch order and inclusive comparisons as original PhaseCD code."""
    z,mu,sd=z_scores(expr)
    s=pd.DataFrame(index=expr.index)
    s['patient_unit']=np.asarray(patient)
    s['memory']=z[SPEC['memory8']].mean(axis=1)
    s['terminal']=z[SPEC['terminal2']].mean(axis=1)
    s['S']=z[SPEC['memory4']].mean(axis=1)-s.terminal
    s['effector']=z[SPEC['effector4']].mean(axis=1)
    s['cytotoxic']=z[SPEC['cytotoxic4']].mean(axis=1)
    s['memory4_detected']=(raw[SPEC['memory4']]>0).sum(axis=1)
    s['TCF7_or_LEF1_detected']=(raw[['TCF7','LEF1']]>0).any(axis=1)
    thresholds=[];q={}
    for field in ('S','memory','terminal','effector','cytotoxic'):
        for percentile in (.5,.75):
            q[field,percentile]=s.groupby('patient_unit',sort=False)[field].transform(lambda x:x.quantile(percentile,interpolation='linear'))
    low=pd.Series(True,index=s.index)
    for gene in SPEC['terminal2']:
        med=expr[gene].groupby(s.patient_unit).transform(lambda x:x.quantile(.5,interpolation='linear'))
        low &= expr[gene] <= med
    a=(s.S>=q['S',.75]) & (s.memory>=q['memory',.75]) & (s.memory4_detected>=3) & s.TCF7_or_LEF1_detected & low
    b=(~a)&(s.S>=q['S',.5])&(s.memory>=q['memory',.5])&(s.memory4_detected>=2)&s.TCF7_or_LEF1_detected&(s.terminal<=q['terminal',.5])
    c=(~a)&(~b)&((s.effector>=q['effector',.75])|(s.cytotoxic>=q['cytotoxic',.75]))&((raw[SPEC['effector4']+SPEC['cytotoxic4']]>0).sum(axis=1)>=2)
    s['layer']=np.select([a,b,c],LAYERS[:3],default='U')
    for unit,d in s.groupby('patient_unit',sort=True):
        for field in ('S','memory','terminal','effector','cytotoxic'):
            for percentile in (.5,.75):thresholds.append(dict(patient_unit=unit,n_entry=len(d),field=field,q=percentile,value=float(d[field].quantile(percentile,interpolation='linear'))))
        for gene in SPEC['terminal2']:
            thresholds.append(dict(patient_unit=unit,n_entry=len(d),field='log_'+gene,q=.5,value=float(expr.loc[d.index,gene].quantile(.5,interpolation='linear'))))
    return s,mu,sd,pd.DataFrame(thresholds)

def independent_labels(expr,raw,patient):
    """Independent scalar formulas: math.fsum sample variance and explicit type7 sorting."""
    x=expr.to_numpy();r=raw.to_numpy();ix={g:i for i,g in enumerate(GENES)};n=len(x)
    mu=[math.fsum(x[:,j])/n for j in range(len(GENES))]
    sd=[math.sqrt(math.fsum((float(v)-mu[j])**2 for v in x[:,j])/(n-1)) for j in range(len(GENES))]
    z=np.array([[(float(row[j])-mu[j])/sd[j] for j in range(len(GENES))] for row in x])
    def mean_genes(row,genes):return math.fsum(row[ix[g]] for g in genes)/len(genes)
    vals=[]
    for row in z:
        terminal=mean_genes(row,SPEC['terminal2'])
        vals.append([mean_genes(row,SPEC['memory4'])-terminal,mean_genes(row,SPEC['memory8']),terminal,mean_genes(row,SPEC['effector4']),mean_genes(row,SPEC['cytotoxic4'])])
    v=np.array(vals); result=[]
    def quantile(values,p):
        values=sorted(float(a) for a in values);pos=(len(values)-1)*p;lo=math.floor(pos);hi=math.ceil(pos)
        return values[lo]+(pos-lo)*(values[hi]-values[lo])
    patient=np.asarray(patient);qs={}
    for unit in sorted(set(patient)):
        mask=patient==unit
        qs[unit]=([[quantile(v[mask,j],p) for p in (.5,.75)] for j in range(5)],[quantile(x[mask,ix[g]],.5) for g in SPEC['terminal2']])
    for i,unit in enumerate(patient):
        limits,med=qs[unit];row=v[i];det=sum(r[i,ix[g]]>0 for g in SPEC['memory4']);key=bool(r[i,ix['TCF7']]>0 or r[i,ix['LEF1']]>0)
        if row[0]>=limits[0][1] and row[1]>=limits[1][1] and det>=3 and key and all(x[i,ix[g]]<=med[k] for k,g in enumerate(SPEC['terminal2'])):label='A'
        elif row[0]>=limits[0][0] and row[1]>=limits[1][0] and det>=2 and key and row[2]<=limits[2][0]:label='B'
        elif (row[3]>=limits[3][1] or row[4]>=limits[4][1]) and sum(r[i,ix[g]]>0 for g in SPEC['effector4']+SPEC['cytotoxic4'])>=2:label='C'
        else:label='U'
        result.append(label)
    return np.array(result)
