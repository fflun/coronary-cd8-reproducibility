from common import *
import pandas as pd
sup=pd.read_csv(TAB/'T11_GSEA_reference_subtype_full_down_supplement.csv')
print('IL7 SENSITIVITY\n',sup[sup.Term.str.contains('|IL-7|',regex=False)][['Term','NES','NOM p-val','FDR q-val']].to_string(index=False))
for name in ['T09_signature_gene_coverage.csv','T19_signature_overlap_and_score_correlation.csv','T20_depth_composition_diagnostics.csv']:
 d=pd.read_csv(TAB/name)
 if 'cytokine' in d:d=d[d.cytokine=='IL-7']
 elif 'a' in d:d=d[d.a=='IL-7']
 print(name,'\n',d.to_string(index=False))
d=pd.read_csv(TAB/'T17_leave_one_patient_score_and_protein.csv')
out=[]
for key,g in d.groupby(['type','cytokine','predictor']):
 out.append(dict(zip(['type','cytokine','predictor'],key))|dict(n=len(g),positive=int((g.effect>0).sum()),negative=int((g.effect<0).sum()),p_lt05=int((g.p<.05).sum()),effect_min=float(g.effect.min()),effect_max=float(g.effect.max())))
pd.DataFrame(out).to_csv(TAB/'T24_leave_one_patient_summary.csv',index=False,encoding='utf-8-sig')
print('LOO IL7\n',pd.DataFrame(out).query('cytokine=="IL-7"').to_string(index=False))
print('IL7 ranking flipped\n',pd.read_csv(TAB/'T18_IL7_HF_GSEA_leave_one_patient_ES.csv').query('HF_rank_ES>0').to_string(index=False))
old=ROOT/'reports/C2供体去重与生信扩展检索_20261208_v1/sources'
hits=[]
def walk(x,origin):
 if isinstance(x,dict):
  for k,v in x.items():
   if isinstance(v,str) and any(w.lower() in v.lower() for w in ['hucira','24-hour','24 hours']):
    for w in ['huCIRA','hucira','24-hour','24 hours']:
     pos=v.find(w)
     if pos>=0:hits.append({'source':origin,'key':k,'snippet':v[max(0,pos-260):pos+800]})
   elif isinstance(v,(dict,list)):walk(v,origin)
 elif isinstance(x,list):
  for v in x:walk(v,origin)
for fn in ['il7_reference_search.json','pubmed_search_archive.json','expanded_search_round2.json']:
 walk(json.loads((old/fn).read_text(encoding='utf8')),fn)
dump(RUN/'sources/prior_paper_method_excerpts.json',hits)
for h in hits:print(h)
