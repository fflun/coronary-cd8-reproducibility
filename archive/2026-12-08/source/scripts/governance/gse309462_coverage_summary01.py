"""Summarize stored panel receipts; independent arithmetic and key validation only."""
from pathlib import Path
import csv,json,collections
import gse309462_panel_coverage01 as m
def main():
    rows=[]; qc=[]; allkeys=set(); fine=[]
    for number in range(1,13):
        sample=f'Sample{number}'; d=m.OUT/'patients'/sample
        r=json.loads((d/'complete.json').read_text()); cells=list(csv.DictReader((d/'cell_panel_evidence.csv').open(encoding='utf-8-sig')))
        assert len(cells)==r['n_cells']
        for x in cells:
            assert x['cell_key'] not in allkeys and x['sample']==sample; allkeys.add(x['cell_key'])
            vals={g:int(x[g]) for g in m.PANEL}
            mem=sum(vals[g]>0 for g in m.GROUPS['MEMORY'])>=2 and any(vals[g]>0 for g in m.GROUPS['MEM_ANCHOR'])
            cy=(vals['PRF1']>0 or vals['GZMB']>0) and (vals['FGFBP2']>0 or vals['GNLY']>0)
            expected={(True,True):'MIXED',(True,False):'MEMORY_ONLY',(False,True):'CYTOTOXIC_ONLY',(False,False):'STATE_UNRESOLVED'}[(mem,cy)]
            assert x['state']==expected
            assert (x['technical_evaluable']=='True')==(int(x['total_UMI'])>=500 and int(x['nFeature'])>=200 and float(x['MT_percent'])<=20)
        valid=[x for x in cells if x['technical_evaluable']=='True']
        a=[x for x in valid if x['entry']=='CD8A_ONLY_COMPATIBLE']; b=[x for x in valid if x['entry']=='CD8B_SUPPORTED']; both=b+a
        pre=[x for x in cells if x['entry'] in ('CD8B_SUPPORTED','CD8A_ONLY_COMPATIBLE')]
        z=dict(sample=sample,GSM=cells[0]['GSM'],reported_patient_unit=sample,clinical_group='symptomatic' if number<=6 else 'asymptomatic',
            published_barcodes=len(cells),technical_evaluable=len(valid),T_supported=sum(x['T_supported']=='True' for x in valid),
            CD8_before_technical_overlay=len(pre),CD8B_supported=len(b),CD8A_only_compatible=len(a),provisional_CD8_total=len(both),
            coherent_conflict_hold=sum(x['entry']=='COHERENT_LINEAGE_CONFLICT_HOLD' for x in valid),CD4_CD8A_hold=sum(x['entry']=='CD4_CD8A_AMBIGUITY_HOLD' for x in valid))
        for label,subset in [('CD8B',b),('CD8A_only',a),('combined',both)]:
            for state in ['MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED']: z[f'{label}_{state}']=sum(x['state']==state for x in subset)
        for t in [3,5]:
            z[f'combined_both_states_ge{t}']=z['combined_MEMORY_ONLY']>=t and z['combined_CYTOTOXIC_ONLY']>=t
            z[f'CD8B_both_states_ge{t}']=z['CD8B_MEMORY_ONLY']>=t and z['CD8B_CYTOTOXIC_ONLY']>=t
        assert sum(z['combined_'+s] for s in ['MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED'])==len(both)
        rows.append(z)
        for x in cells:
            fine.append((sample,x['technical_evaluable'],x['entry'],x['state']))
        qc.append(dict(sample=sample,n_cells=len(cells),n_independent_state_checks=len(cells),n_independent_QC_checks=len(cells),key_unique=True,state_closure=True,source_sha256=r['source_sha256']))
    m.writecsv(m.OUT/'patient_cd8_state_coverage.csv',rows); m.writecsv(m.OUT/'independent_QA.csv',qc)
    grouped=collections.Counter(fine)
    m.writecsv(m.OUT/'complete_entry_state_cross_tab.csv',[dict(sample=k[0],technical_evaluable=k[1],entry=k[2],state=k[3],n=v) for k,v in grouped.items()])
    summary=dict(samples=12,published_barcodes=len(allkeys),technical_evaluable=sum(r['technical_evaluable'] for r in rows),
                 CD8B_supported=sum(r['CD8B_supported'] for r in rows),CD8A_only_compatible=sum(r['CD8A_only_compatible'] for r in rows),
                 provisional_CD8_total=sum(r['provisional_CD8_total'] for r in rows),states={s:sum(r['combined_'+s] for r in rows) for s in ['MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED']},
                 coverage={f'{route}_both_ge{t}':sum(r[f'{route}_both_states_ge{t}'] for r in rows) for route in ['combined','CD8B'] for t in [3,5]},
                 symptom_statistics_run=False,HLA_effects_read=False,Tpex_screen_run=False)
    m.save('coverage_summary.json',summary)
    integrity=[]
    for r in json.loads((m.OUT/'protected_before.json').read_text()):
        actual=m.sha(m.ROOT/r['path']); assert actual==r['sha256']; integrity.append({**r,'after_sha256':actual,'unchanged':True})
    m.save('protected_post.json',integrity); print(json.dumps(summary,indent=2)); m.log(dict(stage='summary_QA_complete',**summary))
if __name__=='__main__': main()
