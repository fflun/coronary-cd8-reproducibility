"""I3 all-cluster raw-evidence supplement; seal before old-membership crosswalk."""
import os,json
import pandas as pd
from HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_summaries import ROOT,RUN,OLD,B,read,out,js,sha,now
def main():
 start=now();old=read(OLD/'tables/cluster_interpretation_proposed.csv');deps=read(OLD/'tables/definition_and_independence_ledger.csv')
 raw=read(RUN/'summaries/canonical_cluster_summary.csv');data=raw[raw.layer=='data'].set_index(['cluster','gene'])
 pairs=read(RUN/'pairs/same_cell_pair_descriptions.csv')
 focus={0:['TCF7','PDCD1','IL7R','GZMK'],1:['TCF7','PDCD1','IL7R','GZMB'],2:['TCF7','PDCD1','TOX','HLA-DRA','GZMK'],3:['GZMK','HLA-DRA','TCF7','PDCD1'],4:['TCF7','PDCD1','GZMK','HLA-DRA'],5:['FOS','JUN','GZMK','TCF7'],6:['CCR7','IL7R','LEF1','SELL','TCF7','PDCD1'],7:['GZMB','PRF1','NKG7','TCF7'],8:['MKI67','TOP2A','TCF7','PDCD1','TOX'],9:['FOS','JUN','GZMK','TCF7'],10:['IFIT1','IFIT3','ISG15','TCF7','PDCD1']}
 notes={
 0:'检测到多种memory/GZMK与checkpoint组合；不能将有限同细胞检测当普遍目标状态。',
 1:'memory与细胞毒过渡背景保持；checkpoint组合不排除普通memory/activation。',
 2:'原值补充activation/HLA-II与GZMK混合背景；预定义pair存在不解决整体身份，仍unresolved。',
 3:'保留GZMK/HLA-II背景；TCF7与checkpoint有限共同检测，不作新命名。',
 4:'原值可取得不消除dataset/depth与未知unit限制；仍unresolved，不因低检测排除细胞。',
 5:'保留即刻早期/stress竞争解释；不能把checkpoint与memory检测直接解释为目标身份。',
 6:'IL7R/CCR7/LEF1/SELL/TCF7及IL7R-CCR7共同检测支持普通naive/Tcm竞争；checkpoint检测不取消该竞争。',
 7:'细胞毒/NK相关CD8背景仍是竞争解释；不重标NK污染，也不对少量pair细胞重新筛选。',
 8:'MKI67/TOP2A支持cycling覆盖；TCF7-checkpoint检测不自动恢复为目标身份或排除cycling。',
 9:'保留GZMK及activation/stress解释；检测pair不是独立特异性证明。',
 10:'IFIT1/IFIT3/ISG15支持IFN覆盖；checkpoint检测不解决下层背景身份。'}
 for ix,row in old.iterrows():
  cl=int(row.cluster);dim=row.dimension
  if dim=='canonical_gene_and_same_cell_pairs':
   details=[]
   for g in focus[cl]:
    x=data.loc[(cl,g)];details.append(f"{g}: counts-detection {int(x.n_detected)}/{int(x.n_measured)}; original data mean={x['mean']:.6g}")
   for _,p in pairs[pairs.cluster==cl].iterrows():details.append(f'{p.gene_a}-{p.gene_b}: both={int(p.n_both_detected)}/{int(p.n_pair_measured)}')
   old.at[ix,'proposed_status']='COMPETING_DESCRIPTION' if cl in (5,6,7,9) else 'MIXED_OR_CONFLICTING' if cl in (1,2,4,8,10) else 'SUPPORTING_DESCRIPTION'
   old.at[ix,'working_interpretation']=notes[cl]
   old.at[ix,'evidence']='; '.join(details)+'; detection is technical counts>0, not Tpex positivity'
  elif dim=='target_specific_identity':
   old.at[ix,'working_interpretation']='原RNA多gene与pair已可描述，但定义关联、竞争解释及独立参考缺口仍在；不进行身份升级或阳性/阴性裁决。'
   old.at[ix,'evidence']='Canonical readout now available; still no independent reference or new cluster ADT comparison; technical co-detection not sufficient for specificity'
  old.at[ix,'method']='IR1 descriptive raw-evidence supplement; existing programs/source reused; no classifier, thresholds, vote or membership filtering'
 old['version']='M1_IR1_PROPOSED_ONLY'
 deps.loc[deps.evidence_type=='same_RNA_supplementary','scope']='93 requested / 91 present original genes, original counts/data and 8 fixed pairs; existing 4 axes/7 ranks only referenced; CXCL13/TRAV1-2 absent retained NA'
 deps['version']='M1_IR1_PROPOSED_ONLY'
 out('tables','cluster_interpretation_proposed',old);out('tables','definition_and_independence_ledger',deps)
 sealed=now();digest=sha(RUN/'tables/cluster_interpretation_proposed.csv')
 js(RUN/'logs/proposal_seal.json',dict(time=sealed,proposal_sha256=digest,dependency_ledger_sha256=sha(RUN/'tables/definition_and_independence_ledger.csv'),membership_values_opened_before_seal=False,shadow_used=False,script_sha256=sha(__file__),inputs=[dict(path=str(p),sha256=sha(p)) for p in [OLD/'tables/cluster_interpretation_proposed.csv',OLD/'tables/definition_and_independence_ledger.csv',RUN/'summaries/canonical_cluster_summary.csv',RUN/'pairs/same_cell_pair_descriptions.csv']]))
 opened=now();membership=read(OLD/'isolation/legacy_membership_preservation_only.csv');anchor=read(OLD/'tables/descriptive_anchor.csv')
 cross=anchor[['barcode','cluster']].merge(membership,on='barcode',how='left',validate='one_to_one');assert len(cross)==16323 and cross.barcode.is_unique and cross.legacy_membership.notna().all()
 assert cross.legacy_membership.value_counts().to_dict()=={'neither':15723,'supporting473':473,'candidate127':127}
 cross['proposal_sha256']=digest;cross['use']='LEGACY_CROSSWALK_ONLY_NOT_NEW_MEMBERSHIP'
 out('tables','legacy_membership_crosswalk',cross)
 js(RUN/'logs/I3_interpretation_receipt.json',dict(pid=os.getpid(),start=start,end=now(),proposal_seal_utc=sealed,membership_first_open_utc=opened,proposal_unchanged=sha(RUN/'tables/cluster_interpretation_proposed.csv')==digest,membership_changed=False,identity_upgraded=False))
 print('I3 proposal sealed before legacy-only crosswalk; reviewed backgrounds unchanged.')
if __name__=='__main__':main()
