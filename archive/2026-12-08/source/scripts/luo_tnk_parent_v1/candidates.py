"""Review proposals only; explicitly does not create a CD8 entry list."""
from pathlib import Path
import pandas as pd,sys
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'results/LUO_TNK_PARENT_v1/run01'/sys.argv[1];T=ROOT/'results/tables/LUO_TNK_PARENT_v1'
q=pd.read_csv(D/'diagnostics/cluster_identity_QC_support.csv');pr=pd.read_csv(D/'diagnostics/protein_by_cluster.csv')
descriptions={
'human':{
0:('CD4记忆/活化相关','排除常规CD8入口候选','CD40LG、CD4支持；边缘CD8需单细胞复核'),
1:('CD8效应/活化相关','CD8选入候选','与H2/H7相邻；不能把活化标志直接解释成耗竭'),
2:('GZMK/EOMES相关CD8','CD8选入候选','原C1/C3共同聚集；MS4A1单基因不证明B细胞混入'),
3:('TCF7/LEF1/CCR7记忆归巢，CD4/CD8混合','待定：按细胞核对CD8','含旧C7但不是纯CD8；不能整簇恢复旧HOLD'),
4:('TCF7/LEF1/CCR7，偏CD4初始/记忆','待定：CD4为主，查CD8边缘','TCF7高不等于干细胞样CD8；naive/Tcm尚未分清'),
5:('RORC/SLC4A10/CCR6相关混合T','待定：MAIT/常规CD4/CD8边界','缺TRAV1-2；SLC4A10或KLRB1不能单独认证MAIT'),
6:('NK相关，含γδ边界','排除常规CD8入口候选','TYROBP/FCER1G/NCR1，CD3D/TRAC弱；TRDC需配TCR核对'),
7:('ZNF683/CD8A/CD8B相关CD8','CD8选入候选','CD8身份较强；驻留/细胞毒状态需多marker解释'),
8:('FGFBP2/FCGR3A细胞毒T＋NK混合','待定：拆解T/NK/γδ边界','父T与NK均有；不可凭NKG7/GNLY整簇归NK或CD8'),
9:('FOXP3/IL2RA/CTLA4调节性T相关','排除常规CD8入口候选','CD4支持；边界细胞仍需复核'),
10:('NK相关，含γδ边界','排除常规CD8入口候选','CD8B/TRAC弱；TRDC单独表达不确证γδT'),
11:('增殖程序叠加','待定：回溯基础谱系','MKI67/TOP2A不定义CD4/CD8身份'),
12:('应激/即时早期程序叠加','待定：回溯基础谱系','ATF3/细胞应激不能作为独立CD8身份'),
13:('干扰素程序叠加','待定：回溯基础谱系','IFIT1/MX1/ISG15不定义基础谱系'),
14:('来源偏集中的未定T状态','待定：来源与技术复核','主要GSE317680；缺稳定独立谱系证据'),
15:('先天样/跨谱系未定群','待定：非经典谱系与污染复核','多谱系信号；不能仅据RNA定性污染/双细胞')},
'mouse':{
0:('GZMK/EOMES相关CD8','CD8选入候选','原C1/C3共同聚集；与M2/M4连续'),
1:('CD4记忆相关','排除常规CD8入口候选','CD40LG/CD4支持，边缘细胞需复核'),
2:('CD8效应/活化相关','CD8选入候选','包含原C9主体；不因此认证Tpex'),
3:('CD4活化相关','排除常规CD8入口候选','CD40LG/CD4/ICOS，活化不单独定义耗竭'),
4:('CD8活化/细胞毒相关','CD8选入候选','与M0/M2相邻；细分需跨样本稳定证据'),
5:('TCF7/LEF1/CCR7记忆归巢，CD4/CD8混合','待定：按细胞核对CD8','旧C7主体在此，但不能整簇认证干细胞样CD8'),
6:('ZNF683/CD8A/CD8B相关CD8','CD8选入候选','原C2/C5均主要在此，原细分在此方法下不稳定'),
7:('NK相关，含γδ边界','排除常规CD8入口候选','与H6对应，弱TCR/强先天程序需综合判断'),
8:('CD4记忆归巢相关','排除常规CD8入口候选','TCF7/CCR7并非CD8专有，边界需逐细胞核对'),
9:('RORC/SLC4A10相关混合T','待定：MAIT/常规T边界','缺TRAV1-2/TCR，不能直接整簇作MAIT'),
10:('TCF7/LEF1/CCR7，偏CD4初始/记忆','待定：CD4为主，查CD8边缘','不能整簇作为干细胞样CD8，naive/Tcm仍待定'),
11:('FOXP3/IL2RA调节性T相关','排除常规CD8入口候选','基础CD4支持，不能因TCF7检出称CD8'),
12:('FGFBP2/FCGR3A细胞毒T＋NK混合','待定：拆解T/NK/γδ边界','与H8对应；不能整簇选入或排除CD8'),
13:('即时早期/活化相关混合T','待定：回溯基础谱系','GADD45G/EGR1等为叠加程序'),
14:('NK相关，含γδ边界','排除常规CD8入口候选','与H10对应，TRDC不等于已证实γδT'),
15:('CCR2/CD40LG相关CD4','排除常规CD8入口候选','细分是否必要需邻簇及样本证据'),
16:('应激程序叠加','待定：回溯基础谱系','与H12对应；不单独构成CD8亚型'),
17:('增殖程序叠加','待定：回溯基础谱系','与H11对应；需回溯CD4/CD8基础身份'),
18:('干扰素程序叠加','待定：回溯基础谱系','与H13对应；不能整簇作新的谱系'),
19:('HPGDS/PTGDR2/IL13相关CD4候选','排除常规CD8入口候选','小群，功能身份未经验证'),
20:('CD8身份、细分状态未定','CD8候选；不保留独立功能亚型结论','RNA身份支持；缺稳定多marker功能定义，来源集中'),
21:('表达/技术结构相关未定群','待定：技术与基础谱系复核','缺稳定谱系程序，不把独立小簇等同新细胞类型'),
22:('先天样/跨谱系未定群','待定：非经典谱系与污染复核','与H15对应；未运行新的污染或双细胞判定')}
}
rows=[]
for arm in ['human','mouse']:
 p=pd.read_csv(D/f'{arm}_panel_markers.csv');tops=pd.read_csv(D/f'{arm}_top40.csv')
 for _,v in q[q.arm.eq(arm)].sort_values('cluster').iterrows():
  c=int(v.cluster);desc,action,against=descriptions[arm][c];pp=pr[pr.arm.eq(arm)&pr.cluster.eq(c)].set_index('protein')
  pn='；'.join(f'{f.replace("CLR_","")}={pp.loc[f,"median"]:.2f}' for f in ['CLR_CD3D.1','CLR_CD4.1','CLR_CD8A.1'] if f in pp.index)
  supported=p[p.cluster.eq(c)&p.descriptive_positive.eq(True)].sort_values('median_delta',ascending=False)
  rows.append({'版本/新簇':('H' if arm=='human' else 'M')+str(c),'细胞数':int(v.n),'候选解释':desc,'入口建议（未实施）':action,'支持的panel marker':','.join(supported.head(12).gene),'RNA CD8A/CD8B/CD4检出率':f'{v.pct_CD8A:.1%}/{v.pct_CD8B:.1%}/{v.pct_CD4:.1%}','蛋白中位数（仅主来源）':pn,'批次数/最大批次占比':f'{int(v.batches)}/{v.max_batch_frac:.1%}','最大来源/占比':f'{v.max_source}/{v.max_source_frac:.1%}','旧KEEP/旧HOLD/新增NK':f'{int(v.old_KEEP)}/{int(v.old_HOLD)}/{int(v.added_NK)}','不支持或未决证据':against,'执行状态':'仅预览，未更改任何细胞入口'})
pd.DataFrame(rows).to_csv(T/'candidate_cluster_review.csv',index=False,encoding='utf-8-sig')
print('candidate review rows',len(rows))
