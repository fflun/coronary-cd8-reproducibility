"""Bounded read-only review: existing frozen gene sets and patient ranks only."""
from pathlib import Path
import sys,json,hashlib
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/c2_stimulus_20261208_v1'))
from method import gp,prerank,pd,np,sha
OLD=ROOT/'results/C2_STIMULUS_REFERENCE_20261208_v1/run01'
SRC=ROOT/'results/tables/C2_STIMULUS_REFERENCE_20261208_v1'
OUT=ROOT/'results/tables/C2_STIMULUS_REVIEW_20261208_v1'
REP=ROOT/'reports/C2刺激参考复核回应_20261208_v1'
OUT.mkdir(parents=True,exist_ok=True);REP.mkdir(parents=True,exist_ok=True)
assert gp.__version__=='1.3.1'
pre=json.loads((OLD/'python_preflight.json').read_text());assert pre['status']=='PASS'
names=['T07_edgeR_HF_vs_Donor.csv','T08_HF_leave_one_out_gene_ranks.csv.gz','T11_GSEA_reference_subtype_full_down_supplement.csv','T03_expressed_gene_universe.csv','T02_C2_pseudobulk_counts_all26.csv.gz','T04_TMM_logCPM_primary25.csv']
inputs=[SRC/n for n in names]+[OLD/'inputs/gene_sets_frozen.json',ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md']
before={str(p.relative_to(ROOT)):sha(p) for p in inputs}
sets=json.loads((OLD/'inputs/gene_sets_frozen.json').read_text());rank=pd.read_csv(SRC/names[0]);univ=set(rank.gene)
used={k:sorted(set(v)&univ) for k,v in sets.items()}
memory={k:v for k,v in used.items() if k.startswith('CD8_Memory_T_cell|') and k.endswith('|clean') and k.split('|')[1] in ['IL-7','IL-2','IL-15']}
assert len(memory)==6
full=prerank(rank,memory,0).set_index('Term');prev=pd.read_csv(SRC/names[2]).set_index('Term')
assert np.max(abs(full.ES.astype(float)-prev.loc[full.index,'ES']))<1e-12
loo=pd.read_csv(SRC/names[1]);rows=[]
for name in loo.columns[1:]:
 r=pd.DataFrame({'gene':loo.gene,'rank':loo[name]});z=prerank(r,memory,0)
 for _,v in z.iterrows():rows.append({'removed':name,'term':v.Term,'ES':float(v.ES),'expected_sign':-1 if '|upregulated|' in v.Term else 1})
ld=pd.DataFrame(rows);ld.to_csv(OUT/'R01_memory_six_LOO_ES.csv',index=False,encoding='utf-8-sig')
summary=[]
for k,g in ld.groupby('term'):
 old=prev.loc[k];summary.append({'term':k,'n_genes':len(memory[k]),'NES':float(old.NES),'nominal_P':float(old['NOM p-val']),'GSEA_FDR_54':float(old['FDR q-val']),'LOO_same_direction':int((np.sign(g.ES)==g.expected_sign).sum()),'LOO_n':len(g),'ES_min':g.ES.min(),'ES_max':g.ES.max(),'scope':'LOO direction only, not significance or independent cohorts'})
sd=pd.DataFrame(summary);sd.to_csv(OUT/'R02_memory_six_verified_summary.csv',index=False,encoding='utf-8-sig')
total=set(used['CD8_T_cell|IL-7|upregulated|clean']);mem=set(used['CD8_Memory_T_cell|IL-7|upregulated|clean'])
ifn=set(used['CD8_T_cell|IFN-beta|upregulated|clean'])|set(used['CD8_T_cell|IFN-gamma|upregulated|clean'])
rf=rank.set_index('gene');logcpm=pd.read_csv(SRC/names[5]).set_index('gene')
grows=[]
for gene in sorted(total|mem):
 v=rf.loc[gene];grows.append({'gene':gene,'in_total_IL7':gene in total,'in_memory_IL7':gene in mem,'overlaps_total_IFN_reference':gene in ifn,'HF_logFC':v.logFC,'rank':v['rank'],'gene_FDR':v.FDR,'mean_TMM_logCPM':logcpm.loc[gene].mean()})
gd=pd.DataFrame(grows);gd.to_csv(OUT/'R03_total_vs_memory_IL7_gene_evidence.csv',index=False,encoding='utf-8-sig')
over=[]
for a,ga in memory.items():
 for b,gb in memory.items():
  sa=set(ga);sb=set(gb);over.append({'a':a,'b':b,'n_shared':len(sa&sb),'jaccard':len(sa&sb)/len(sa|sb)})
pd.DataFrame(over).to_csv(OUT/'R04_memory_signature_overlap.csv',index=False,encoding='utf-8-sig')
# Gene filtering claim: distinguish frozen-universe absence from expression filtering.
pb=pd.read_csv(SRC/names[4]).set_index('gene');allgenes=set(pb.index)
meta=pd.read_csv(SRC/'T05_patient_design_primary25.csv');primary=meta.sample_batch.to_list()
drop=sorted((set(sets['CD8_T_cell|IL-7|upregulated|clean'])&allgenes)-univ)
dr=pd.DataFrame({'gene':drop,'total_counts_primary25':pb.loc[drop,primary].sum(axis=1).to_numpy(),'total_counts_all26':pb.loc[drop].sum(axis=1).to_numpy()}).sort_values('total_counts_primary25',ascending=False)
dr.to_csv(OUT/'R05_filtered_IL7_gene_counts.csv',index=False,encoding='utf-8-sig')
rc={'status':'PASS','audit_scope':'Existing ranked statistics, signatures and pseudobulk exports; no new expression models, no cell changes, no new cohort, no administrative changes',
 'environment_reused':str(OLD/'python_preflight.json'),'GSEApy':gp.__version__,'six_memory_signature_ES_parity':True,'all_memory_six_LOO25_same':bool((sd.LOO_same_direction==25).all()),
 'IL7_total_genes':len(total),'IL7_memory_genes':len(mem),'total_IL7_overlap_IFN':len(total&ifn),'memory_IL7_overlap_IFN':len(mem&ifn),
 'total_only':sorted(total-mem),'memory_only':sorted(mem-total),'total_only_IFN':sorted((total-mem)&ifn),
 'removed_IFN_genes_HF_positive':sorted(g for g in ((total-mem)&ifn) if rf.loc[g,'rank']>0),
 'dropped_from_expressed_universe':len(drop),'dropped_max_count_primary25':int(dr.total_counts_primary25.max()),
 'all_source_hashes_unchanged':all(sha(ROOT/k)==v for k,v in before.items()),'sources_sha256':before}
assert rc['all_source_hashes_unchanged']
(REP/'只读核验回执.json').write_text(json.dumps(rc,ensure_ascii=False,indent=2),encoding='utf8')
print(sd.to_string(index=False));print(json.dumps({k:v for k,v in rc.items() if k!='sources_sha256'},ensure_ascii=False,indent=2));print('Top excluded:\n',dr.head(5).to_string(index=False))
