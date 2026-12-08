"""Independent verification of existing KEGG outputs; no DE, GO or scoring."""
import sys,json,csv,hashlib,shutil,textwrap
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
RUN=ROOT/'results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_kegg_resume_20261022/run01'
D=RUN/'remote';T=ROOT/'results/tables/HUMAN_CD8_LUO_KEGG_RESUME_20261022';F=ROOT/'results/figures/HUMAN_CD8_LUO_KEGG_RESUME_20261022'
T.mkdir(exist_ok=True);F.mkdir(exist_ok=True)
checks=[]
def ck(v,n):
 checks.append({'check':n,'pass':bool(v)})
 if not v:raise AssertionError(n)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def bh(p):
 p=np.asarray(p);order=np.argsort(p);v=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1];out=np.empty(len(p));out[order]=np.minimum(v,1);return out
receipt=json.loads((RUN/'collect01_receipt.json').read_text())
ck(not receipt['active_related'],'no_active_scientific_process')
for x in receipt['files']:ck((D/x['name']).stat().st_size==x['bytes'] and sha(D/x['name'])==x['sha256'],'delivery_hash_'+x['name'])
pres=json.loads((RUN/'input_preservation_pre.json').read_text())
for x in pres:ck((ROOT/x['path']).stat().st_size==x['bytes'] and sha(ROOT/x['path'])==x['sha256'],'parent_unchanged_'+x['path'])
(RUN/'input_preservation_post.json').write_text(json.dumps({'status':'PASS','files':len(pres),'all_pre_post_same':True},indent=2))
main=pd.read_csv(RUN/'inputs/DE_10_vs_rest.csv');sel=pd.read_csv(RUN/'inputs/main_DE_ID_selection.csv',dtype={'ENTREZID':str});mapping=pd.read_csv(RUN/'inputs/main_ID_mapping.csv',dtype={'ENTREZID':str})
tested=set(main.loc[np.isfinite(main.p_val),'gene']);ug=set(mapping.loc[(mapping.mapping_status=='UNIQUE')&mapping.SYMBOL.isin(tested),'ENTREZID'].dropna())
rawlinks=pd.read_csv(RUN/'resources/pathway_hsa_links.tsv',sep='\t',header=None,names=['ID','gene'],dtype=str)
rawlinks['ID']=rawlinks.ID.str.replace('path:','',regex=False);rawlinks['gene']=rawlinks.gene.str.replace('hsa:','',regex=False)
rawnames=pd.read_csv(RUN/'resources/pathway_hsa_names.tsv',sep='\t',header=None,names=['ID','Description'],dtype=str)
rawlinks=rawlinks[rawlinks.ID.isin(rawnames.ID)]
pathgenes={k:set(v.gene) for k,v in rawlinks.groupby('ID')};dbgenes=set(rawlinks.gene);univ=ug&dbgenes
ck(len(tested)==4538 and len(ug)==4451,'fixed_background')
ck(sum(sel.direction=='up')==155 and sum(sel.direction=='down')==49,'fixed_selection_155_49')
expected_main=set(main.loc[(main.p_val_adj<.05)&(main.avg_log2FC.abs()>=.25),'gene']);ck(set(sel.gene)==expected_main,'no_DE_threshold_change')
sig=[];qa_rows=[]
for direction in ['up','down']:
 a=pd.read_csv(D/f'ORA_{direction}_KEGG.csv');inp=set(sel.loc[(sel.direction==direction)&~sel.direction_conflict,'ENTREZID']);mapped=inp&dbgenes
 valid={k:v&univ for k,v in pathgenes.items() if 10<=len(v&univ)<=500 and len(v&mapped)>0}
 ck(set(a.ID)==set(valid),direction+'_complete_testable_terms')
 pv=[]
 for _,r in a.iterrows():
  gs=valid[r.ID];hit=gs&mapped;k=len(hit);M=len(gs);N=len(univ);n=len(mapped)
  p=hypergeom.sf(k-1,N,M,n);pv.append(p)
  ck(set(str(r.geneID).split('/'))==hit,direction+'_'+r.ID+'_hit_closure')
  ck(int(r.Count)==k and r.GeneRatio==f'{k}/{n}' and r.BgRatio==f'{M}/{N}',direction+'_'+r.ID+'_denominators')
  qa_rows.append({'direction':direction,'ID':r.ID,'k':k,'n':n,'M':M,'N':N,'P_clusterProfiler':r.pvalue,'P_scipy':p,'abs_error':abs(p-r.pvalue)})
 ck(np.allclose(a.pvalue,pv,rtol=1e-8,atol=1e-14),direction+'_all_hypergeometric_P')
 ck(np.allclose(a['p.adjust'],bh(pv),rtol=1e-8,atol=1e-14),direction+'_independent_BH')
 sig.append(a.loc[a['p.adjust']<.05].copy())
pd.DataFrame(qa_rows).to_csv(T/'independent_numerical_QA.csv',index=False)
summary=pd.read_csv(D/'KEGG_family_summary.csv');hits=pd.read_csv(D/'KEGG_hit_genes.csv',dtype={'ENTREZID':str})
significant=pd.concat(sig,ignore_index=True)
review=[]
for _,row in significant.iterrows():
 h=hits[(hits.family==row.family)&(hits.ID==row.ID)]
 ann=h[h.annotation_related|h.previously_scored|h.lineage_related]
 review.append({'direction':row.direction,'ID':row.ID,'Description':row.Description,'p_adjust':row['p.adjust'],'Count':row.Count,'GeneRatio':row.GeneRatio,'BgRatio':row.BgRatio,'hit_symbols':';'.join(h.gene),'annotation_or_scored_or_lineage_hits':';'.join(ann.gene),'other_hits':';'.join(h.loc[~h.index.isin(ann.index),'gene']),'evidence':'ANNOTATION_CONSISTENCY' if len(ann)==len(h) else 'ADDITIONAL_TRANSCRIPTIONAL_CONTEXT','limit':'Same RNA; overlapping pathways; source/depth limitations; pathway name is not disease diagnosis or causal effect'})
pd.DataFrame(review).to_csv(T/'significant_pathway_interpretation.csv',index=False)
for p in D.glob('*.csv'):
 dest=T/p.name
 if dest.exists():ck(dest.read_bytes()==p.read_bytes(),'existing_output_identical_'+p.name)
 else:shutil.copy2(p,dest)
pd.DataFrame(checks).to_csv(T/'QC_checks.csv',index=False)
(RUN/'independent_QA.json').write_text(json.dumps({'status':'PASS','checks':len(checks),'parent_files_unchanged':len(pres),'result_rows_independently_checked':len(qa_rows),'scipy_version':__import__('scipy').__version__,'max_abs_P_error':max(x['abs_error'] for x in qa_rows),'background_genes':len(univ),'main_tested_genes':len(tested)},indent=2))
# Original task requested standalone static enrichment figure; no interactive dashboard.
fig,axes=plt.subplots(2,1,figsize=(11,10.8),gridspec_kw={'height_ratios':[1,1]})
plt.rcParams['font.family']='DejaVu Sans'
for ax,direction,color in zip(axes,['up','down'],['#326A95','#AE6B30']):
 a=pd.read_csv(D/f'ORA_{direction}_KEGG.csv').sort_values(['p.adjust','pvalue','ID']).head(10).iloc[::-1]
 labels=['\n'.join(textwrap.wrap(v,48)) for v in a.Description]
 x=-np.log10(a['p.adjust'].clip(lower=1e-300));sizes=22+9*a.Count
 ax.scatter(x,np.arange(len(a)),s=sizes,c=color,edgecolors='#333333',linewidths=.5)
 ax.set_yticks(np.arange(len(a)),labels,fontsize=9);ax.set_xlim(left=0);ax.axvline(-np.log10(.05),color='#777777',ls='--',lw=1)
 for i,(xx,c) in enumerate(zip(x,a.Count)):ax.annotate(f' {c} hits',(xx,i),xytext=(6,0),textcoords='offset points',va='center',fontsize=8)
 ax.set_xlim(0,max(2.2,max(x)*1.25));ax.set_xlabel('-log10(BH adjusted P)');ax.set_title(f'{direction.upper()} genes | top 10 terms by adjusted P',loc='left',fontsize=12)
 ax.spines[['top','right']].set_visible(False);ax.grid(axis='x',alpha=.15);ax.set_axisbelow(True)
fig.suptitle('Group 10 vs other CD8: KEGG context (GSE314596)',fontsize=15,y=.985)
fig.text(.02,.018,'Frozen input: 155 up / 49 down; ORA background = tested and KEGG-mapped genes.\nBH correction separately per direction; dashed line = 0.05. Dot size = hit count.\nKEGG snapshot: 2026-10-22 (pathway update 2026-10-21). Exploratory RNA context, not pathway activity or disease inference.',fontsize=9)
fig.subplots_adjust(left=.43,right=.97,bottom=.13,top=.93,hspace=.45)
fig.savefig(F/'01_KEGG_context.png',dpi=160);fig.savefig(F/'01_KEGG_context.pdf');plt.close(fig)
print(summary.to_string(index=False));print(significant[['direction','ID','Description','p.adjust','Count']].to_string(index=False));print('QA PASS',len(checks))
