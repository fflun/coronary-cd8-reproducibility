"""Read frozen summaries; make an isolated C2 reporting package. No cell redefinition."""
from pathlib import Path
import csv, gzip, hashlib, itertools, json, math, statistics, sys
sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path(r'C:\Users\CYZ20\Documents\单细胞测序')
OUT=ROOT/'results/tables/C2_MAINLINE_20261205_v1'
BUILD=ROOT/'reports/C2主线汇报与定义对齐_20261205_v1/build'
OUT.mkdir(parents=True,exist_ok=True)

def exact_rank_p(a,b):
    vals=a+b; n=len(vals); k=len(a)
    ranks=[1+sum(x<v for x in vals)+(sum(x==v for x in vals)-1)/2 for v in vals]
    obs=sum(ranks[:k]); center=k*(n+1)/2
    exceed=sum(abs(sum(c)-center)>=abs(obs-center)-1e-10 for c in itertools.combinations(ranks,k))
    return exceed/math.comb(n,k)

# Minimal synthetic check before opening the frozen scientific tables.
assert abs(exact_rank_p([1,2,3],[4,5,6])-.1)<1e-12
assert exact_rank_p([1,3],[2,4])==2/3
pre={'python':sys.version,'dependencies':'Python standard library only','synthetic_exact_rank_sum':'PASS',
     'real_data_read':False,'scope':'Independent small source-table recomputation of the existing two-sided exact Mann-Whitney/rank-sum comparison'}
(BUILD/'statistics_preflight.json').write_text(json.dumps(pre,indent=2),encoding='utf-8')

sources={
 'ppt':ROOT/'reports/江老师汇报_20261205_9页精简主讲版_含备用页/冠脉早期记忆样CD8_汇报精简版_20261205.pptx',
 'donors':ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_donor26_C2a_C2b_clinical_multimodal.csv',
 'markers':ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_four_definitions_and_substate_benchmark.csv',
 'rna_pure':ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_within_C2pure_and_C2b_disease_DE.csv.gz',
 'rna_old':ROOT/'results/tables/LUO_DOWNSTREAM_COMPLETION_v1/A3_within_C2_disease_pseudobulk_edgeR_all.csv.gz',
 'paper':ROOT/'references/403007220014_罗仁飞_学位论文.pdf',
 'spatial_code':ROOT/'scripts/run_cosmx_coronary_spatial_cd8_20261202.py',
 'tcr_code':ROOT/'scripts/run_dir3a_gse330825_rarefied_tcr_20261202.py',
}
hashes={k:{'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size} for k,p in sources.items()}
rows=list(csv.DictReader(sources['donors'].open(encoding='utf-8-sig')))
data={}
export=[]
for label,key in [('C2','C2pure_ADT_IL7R.1'),('C2b','C2b_ADT_IL7R.1')]:
    points=[]
    for row in rows:
        try:value=float(row[key])
        except (ValueError,TypeError):continue
        if not math.isfinite(value):continue
        points.append({'sample':row['sample_batch'],'group':row['HF_group'],'value':value})
        export.append({'population':label,'sample':row['sample_batch'],'group':row['HF_group'],'CD127_CLR':value})
    donor=[p['value'] for p in points if p['group']=='Donor']
    hf=[p['value'] for p in points if p['group']!='Donor']
    data[label]={'points':points,'n_donor':len(donor),'n_hf':len(hf),'median_donor':statistics.median(donor),
                 'median_hf':statistics.median(hf),'p_exact_two_sided':exact_rank_p(donor,hf),'adjustment':'none; exploratory'}
assert (data['C2']['n_donor'],data['C2']['n_hf'])==(5,20)
assert (data['C2b']['n_donor'],data['C2b']['n_hf'])==(4,19)
with (OUT/'C2_C2b_CD127_donor_points.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(export[0]));w.writeheader();w.writerows(export)
benchmark=list(csv.DictReader(sources['markers'].open(encoding='utf-8-sig')))
chosen={r['definition']:r for r in benchmark if r['definition'] in ['Def1_Luo_Cluster_C2_Pure','Ref_GZMK_Transitional']}
genes=['TCF7','CCR7','SELL','CD44','GZMB','PRF1']
markers={'genes':genes,'C2':[float(chosen['Def1_Luo_Cluster_C2_Pure']['RNA_'+g+'_pct']) for g in genes],
         'GZMK_reference':[float(chosen['Ref_GZMK_Transitional']['RNA_'+g+'_pct']) for g in genes]}
rna=[]
for name in ['rna_old','rna_pure']:
    with gzip.open(sources[name],'rt',encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            if row['gene']=='IL7R' and 'HF_vs_Donor' in row['comparison']:
                rna.append({'source':name,**row})
result={'scope':'Existing frozen C2=2153 (purified 15973 CD8); no reclustering, no gates or labels changed',
        'clinical':data,'markers':markers,'IL7R_RNA_versions':rna,'source_files':hashes,
        'distinction':'C2b is a subset; CosMx Any4 and carotid shared clones are not established C2 equivalents'}
(OUT/'verified_evidence.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:{x:v[x] for x in ['n_donor','n_hf','p_exact_two_sided']} for k,v in data.items()},indent=2))
