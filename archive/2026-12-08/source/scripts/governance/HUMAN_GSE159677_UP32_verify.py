"""Standard-library independent detection reconciliation. No scores or differences."""
import csv,json,statistics,hashlib,collections
from pathlib import Path
root=Path(__file__).resolve().parents[2];run=root/'results/HUMAN_GSE159677_UP32_READINESS_01_v1';tab=root/'results/tables';prefix='HUMAN-GSE159677-UP32-READINESS-01_v1_'
def rd(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def out(name,rows):
    with (tab/(prefix+name+'.csv')).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
mapping=rd(tab/(prefix+'alias_mapping.csv'));cells=rd(run/'fixed_CD8_program_counts.csv')
up=list(dict.fromkeys(r['mapped_symbol'] for r in mapping if r['mapped_symbol']))
panels={'memory8':'TCF7 LEF1 CCR7 SELL IL7R LTB MAL BCL2'.split(),'cytotoxic4':'PRF1 GZMB FGFBP2 GNLY'.split(),'effector_memory4':'GZMK CCL5 NKG7 GZMH'.split()}
canonical=[]
for g in up:
    names=[r['source_symbol'] for r in mapping if r['mapped_symbol']==g]
    canonical.append(dict(mapped_gene=g,source_symbols=';'.join(names),n_source_entries=len(names),primary_weight=1,in_memory8=g in panels['memory8'],in_cytotoxic4=g in panels['cytotoxic4'],in_effector_memory4=g in panels['effector_memory4']))
out('UP32_canonical_gene_freeze',canonical)
over=[]
for name,g in panels.items():
    hit=sorted(set(up)&set(g));over.append(dict(reference_program=name,n_reference=len(g),n_UP32_unique=len(up),n_overlap=len(hit),overlap_genes=';'.join(hit),fraction_of_reference=len(hit)/len(g),jaccard=len(hit)/len(set(up)|set(g))))
out('program_overlap',over)
programs={'UP32_unique':up,**panels,'UP32_nonoverlap':[g for g in up if g not in set(sum(panels.values(),[]))]}
out('program_gene_freeze',[dict(program=k,gene=g,role='primary' if k=='UP32_unique' else 'fixed_diagnostic_or_reused_context') for k,v in programs.items() for g in v])
checks=0
assert len(cells)==6450 and len({r['barcode'] for r in cells})==6450;checks+=2
old=rd(tab/'HUMAN-GSE159677-PAIRED-CD8-MEASURABILITY-01_v1_author_CD8_fixed8_detection_ledger.csv')
assert [r['barcode'] for r in old]==[r['barcode'] for r in cells];checks+=1
for a,b in zip(old,cells):
    for k in ('patient','tissue','GSM','final_low_level_celltypes','counts_total','nFeature',*panels['memory8']):assert a[k]==b[k];checks+=1
genes=list(dict.fromkeys(sum(programs.values(),[])))
nums=[{g:int(r[g]) for g in genes} for r in cells]
for r in nums:assert all(v>=0 for v in r.values());checks+=1
globaldet={g:sum(r[g]>0 for r in nums) for g in genes}
for r in rd(tab/(prefix+'resolved_gene_detection_overall.csv')):assert globaldet[r['gene']]==int(r['n_detected']);checks+=1
groupindex={}
for p in ('Patient_1','Patient_2','Patient_3'):
    for t in ('PA','AC'):
        for state in ('ALL_CD8','CD8_TEM','CD8_TEFF'):
            groupindex[p,t,state]=[i for i,r in enumerate(cells) if r['patient']==p and r['tissue']==t and (state=='ALL_CD8' or r['final_low_level_celltypes']==state)]
for r in rd(tab/(prefix+'resolved_gene_detection_by_tissue_state.csv')):
    ix=groupindex[r['patient'],r['tissue'],r['state']];n=sum(nums[i][r['gene']]>0 for i in ix)
    assert n==int(r['n_detected']) and len(ix)==int(r['n_cells']) and abs(n/len(ix)-float(r['detected_fraction']))<1e-12;checks+=1
for r in rd(tab/(prefix+'program_measurability.csv')):
    ix=groupindex[r['patient'],r['tissue'],r['state']];gg=programs[r['program']]
    det=[sum(nums[i][g]>0 for g in gg) for i in ix]
    assert statistics.median(det)==float(r['median_genes_detected_per_cell']);checks+=1
    assert sum(v==0 for v in det)==int(r['n_zero_all_genes']);checks+=1
    assert sum(any(nums[i][g]>0 for i in ix) for g in gg)==int(r['n_genes_detected_any']);checks+=1
summary=dict(status='PASS',checks=checks,independent_arithmetic='Python standard-library raw-cache reconstruction versus R Matrix summaries; shared input, not independent dataset/reviewer',source_entries=250,mapped_entries=247,unique_mapped=246,detected_any_CD8=sum(globaldet[g]>0 for g in up),zero_in_all_CD8=[g for g in up if globaldet[g]==0],n_CD8=len(cells),n_patients=3,n_tissues=6,program_score_computed=False,comparison_computed=False)
(run/'independent_detection_QA.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
print(json.dumps(summary,indent=2))
