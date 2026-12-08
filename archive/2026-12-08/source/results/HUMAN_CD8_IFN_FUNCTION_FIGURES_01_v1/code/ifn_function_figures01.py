"""Render frozen IFN evidence; no DE/GSEA/normalization/statistical tests.
Input join logic reused from scripts/ifn_function_inventory01.py; plotting is new.
"""
from pathlib import Path
import sys, json, hashlib, shutil, datetime, csv, gzip, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager, colors

R=Path(__file__).resolve().parents[1]
S=R/'results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1'
W=R/'results/HUMAN_CD8_IFN_FUNCTION_FIGURES_01_v1'
for n in ['inputs','tables','figures','reports','receipts','logs','code']:(W/n).mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,x): (W/p).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def wr(p,x):(W/p).write_text(x,encoding='utf-8')
sources={}
def source(p):
 p=Path(p);sources[str(p.relative_to(R)).replace('\\','/')]={'bytes':p.stat().st_size,'sha256':sha(p)};return p
def rd(p):return pd.read_csv(source(p),keep_default_na=False,encoding='utf-8-sig')
def out(n,d):d.to_csv(W/'tables'/n,index=False,encoding='utf-8-sig')
def num(x):
 try:return float(x)
 except (ValueError,TypeError):return np.nan
def yes(x):return str(x).lower()=='true'
fontpath=Path('C:/Windows/Fonts/msyh.ttc')
font_manager.fontManager.addfont(str(fontpath));font=font_manager.FontProperties(fname=str(fontpath)).get_name()
plt.rcParams.update({'font.family':font,'font.size':11,'axes.unicode_minus':False,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
# Standalone synthetic renderer preflight. No study objects are loaded here.
f,a=plt.subplots(figsize=(4,2));a.plot([-1,0,1],[0,1,0]);a.set_title('环境预检：中文 / RNA logFC / Δ')
with warnings.catch_warnings(record=True) as ww:
 warnings.simplefilter('always');f.savefig(W/'receipts/SYNTHETIC_RENDER.png');f.savefig(W/'receipts/SYNTHETIC_RENDER.pdf')
 assert not any('Glyph' in str(x.message) for x in ww)
plt.close(f)
put('receipts/ENVIRONMENT_PREFLIGHT.json',{'status':'PASS','python':sys.version,'python_executable':sys.executable,'pandas':pd.__version__,'numpy':np.__version__,'matplotlib':matplotlib.__version__,'font':str(fontpath),'font_sha256':sha(fontpath),'installation':'existing environment; no install','workers':1,'reason':'small local tables and single-writer figure output; parallel workers add no material benefit'})
for n in ['PROJECT_CURRENT.md','STATUS.md']:
 p=W/'inputs'/('ADMIN_BEFORE_'+n)
 if not p.exists():shutil.copyfile(R/n,p)
# Protect the complete preceding delivery, not only selected rows.
old_manifest=json.loads((S/'DELIVERY_MANIFEST.json').read_text(encoding='utf-8'))
for z in old_manifest['files']:assert sha(S/z['path'])==z['sha256'],z['path']
source(S/'DELIVERY_MANIFEST.json')
names=['ALL224_MEMBERS_10_BRANCHES.csv','ALL41_AND_SIX_PROGRAMS_EXISTING.csv','LE_OBSERVABILITY_ALL_MEMBERS.csv','LE_FREQUENCY_ANNOTATED.csv','EXISTING_PATIENT_DELTA_LONG.csv','PATIENT_DELTA_DESCRIPTIVE.csv','BRANCH_INVENTORY.csv','FUNCTION_LABEL_REVIEW.csv']
ds={}
for n in names:
 ds[n]=rd(S/'tables'/n);shutil.copyfile(S/'tables'/n,W/'tables'/('SOURCE_'+n))
E=ds[names[0]];P=ds[names[1]];L=ds[names[2]];F=ds[names[3]];D=ds[names[4]];Q=ds[names[5]];B=ds[names[6]]
prefix=['GSE253903_RNA','GSE246315_RNA','GSE314596_RNA','GSE196943_RNA','GSE314596_PROTEIN']
blabel=['253903 RNA','246315 RNA','314596 RNA','196943 RNA','314596 TR_Tcm']
panels=[('MHC-II\n结构 / 装配',['HLA-DRB1','CD74'],[]),('MHC-I\n结构',['HLA-A','B2M'],[]),('加工 / 蛋白酶体',['PSMB9','PSME1','PSME2'],['REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION','KEGG_PROTEASOME']),('效应 / 细胞毒',['GZMA'],['CD8+.cytotoxic','CD8+.EM','Effector.memory']),('活化 / 驻留',['CD69'],['PID_TCR_PATHWAY','PID_AP1_PATHWAY','PID_NFAT_TFPATHWAY','CD8+.TRM','Central.memory']),('应激 / 金属稳态',['MT2A'],[])]
genes=[g for _,gs,_ in panels for g in gs];short={'REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION':'交叉呈递','KEGG_PROTEASOME':'蛋白酶体','CD8+.cytotoxic':'CD8+.\ncytotoxic','CD8+.EM':'CD8+.EM','Effector.memory':'Effector.\nmemory','PID_TCR_PATHWAY':'TCR','PID_AP1_PATHWAY':'AP1','PID_NFAT_TFPATHWAY':'NFAT','CD8+.TRM':'CD8+.TRM','Central.memory':'Central.\nmemory'}
mapping=[{'panel':title.replace('\n',' '),'kind':'gene','name':g,'role':'DISPLAY_ONLY_NOT_GENESET'} for title,gs,ps in panels for g in gs]+[{'panel':title.replace('\n',' '),'kind':'existing_pathway','name':p,'role':'CONTEXT_NOT_EQUIVALENT_TO_PANEL_FUNCTION'} for title,gs,ps in panels for p in ps]+[{'panel':'IFN交叉（配套表，不归入活化栏）','kind':'gene','name':'LY6E','role':'CONTEXT_ONLY_NOT_ACTIVATION_SPECIFIC'}]
out('DISPLAY_MAPPING.csv',pd.DataFrame(mapping))
gtable=E[E.gene.isin(genes+['LY6E'])].copy();lt=[]
for _,e in gtable.iterrows():
 family='SIX_FIXED' if e.phase=='depth' and e.modality=='RNA_BACKGROUND' else 'ORIGINAL41'
 pathway='gamma_full' if family=='SIX_FIXED' else 'HALLMARK_INTERFERON_GAMMA_RESPONSE'
 l=L[(L.branch==e.branch)&(L.family==family)&(L.pathway==pathway)&(L.gene==e.gene)].iloc[0]
 freq=F[(F.modality==e.modality)&(F.phase==e.phase)&(F.family==family)&(F.pathway==pathway)&(F.gene==e.gene)].iloc[0]
 lt.append({'gamma_LE_family':family,'gamma_LE_pathway':pathway,'gamma_LE_status':l.LE_status,'gamma_LE_evaluable':l.evaluable,'gamma_LE_in':l.in_LE,'within_modality_phase_LE_count':freq.LE_count,'within_modality_phase_evaluable_denominator':freq.evaluable_branches,'gene_q_marker': 'ORIGINAL_q_LT_0.05' if num(e.gene_q)<.05 else ('Q_NOT_COMPUTED' if not np.isfinite(num(e.gene_q)) else 'ORIGINAL_q_GE_0.05')})
gtable=pd.concat([gtable.reset_index(drop=True),pd.DataFrame(lt)],axis=1);out('FUNCTION_GENES_ALL_EFFECTS_AND_LE.csv',gtable)
selected=[p for _,_,ps in panels for p in ps]
out('FUNCTION_PATHWAYS_ALL_BRANCHES.csv',P[(P.family=='ORIGINAL41')&P.pathway.isin(selected)])
out('FUNCTION_PATIENT_DELTA_ALL_POINTS.csv',D[D.gene.isin(genes+['LY6E'])])
out('FUNCTION_PATIENT_DELTA_EXISTING_SUMMARIES.csv',Q[Q.gene.isin(genes+['LY6E'])])
ifn=P[((P.family=='ORIGINAL41')&(P.pathway=='HALLMARK_INTERFERON_GAMMA_RESPONSE'))|((P.family=='SIX_FIXED')&(P.pathway=='gamma_full'))].copy();out('IFNG_ALL_ORIGINAL_FAMILIES.csv',ifn)
cmap=colors.LinearSegmentedColormap.from_list('blue_white_orange',['#25648d','#f7f7f5','#bd641b'])
plot_cells=[]
def heat(ax,values,annotations,xlabels,limit,ylabels=False):
 arr=np.array(values,float);cm=cmap.copy();cm.set_bad('#e8e8e8')
 ax.imshow(np.ma.masked_invalid(arr),cmap=cm,vmin=-limit,vmax=limit,aspect='auto')
 ax.set_xticks(range(len(xlabels)),xlabels,fontsize=10);ax.tick_params(axis='x',length=0,pad=9)
 ax.set_yticks(range(5),blabel if ylabels else ['']*5,fontsize=11);ax.tick_params(axis='y',length=0)
 ax.set_xticks(np.arange(-.5,len(xlabels),1),minor=True);ax.set_yticks(np.arange(-.5,5,1),minor=True);ax.grid(which='minor',color='white',linewidth=2);ax.tick_params(which='minor',length=0)
 for i in range(5):
  for j in range(len(xlabels)):ax.text(j,i,annotations[i][j],ha='center',va='center',fontsize=10,color='white' if np.isfinite(arr[i,j]) and abs(arr[i,j])>limit*.72 else '#202d35')
 for sp in ax.spines.values():sp.set_visible(False)
def savefig(fig,name):
 with warnings.catch_warnings(record=True) as ww:
  warnings.simplefilter('always');fig.savefig(W/'figures'/(name+'.png'),dpi=180,facecolor='white');fig.savefig(W/'figures'/(name+'.pdf'),facecolor='white')
  missing=[str(x.message) for x in ww if 'Glyph' in str(x.message)]
  assert not missing,missing
 plt.close(fig)
for phase in ['baseline','depth']:
 fig=plt.figure(figsize=(29,14));grid=fig.add_gridspec(2,6,left=.065,right=.985,top=.77,bottom=.22,wspace=.20,hspace=.65,height_ratios=[1,1])
 fig.suptitle(('基线' if phase=='baseline' else '已完成深度调整')+'：六功能栏中的既有RNA效应与原通路结果',fontsize=23,y=.975)
 fig.text(.065,.924,'四RNA队列 + 同队列TR_Tcm蛋白定义背景｜AB−CU｜六栏仅作排版，不是新基因集或评分',fontsize=14)
 fig.text(.065,.883,'上排：gene logFC（蓝=负，橙=正）；* 原gene q<0.05；L=IFNγ leading edge；qNA=原gene q未计算',fontsize=13)
 fig.text(.065,.849,'下排：原41集合NES（独立色标）；* 原家族q<0.05；n=覆盖成员数；NOT RUN=未运行，LOW n=覆盖不足',fontsize=13)
 for k,(title,gs,ps) in enumerate(panels):
  ax=fig.add_subplot(grid[0,k]);ax.set_title(title,fontsize=15,pad=18)
  vals=[];anns=[]
  for pre in prefix:
   vv=[];aa=[]
   for g in gs:
    z=gtable[(gtable.branch==pre+'_'+phase)&(gtable.gene==g)].iloc[0];v=num(z.logFC);mark='*' if num(z.gene_q)<.05 else '';le='L' if z.gamma_LE_status=='IN_LE' else '—';qa=' qNA' if z.gene_q_marker=='Q_NOT_COMPUTED' else ''
    disp=f'{v:+.4f}' if 0<abs(v)<.005 else f'{v:+.2f}'
    vv.append(v);aa.append(f'{disp}{mark}\n{le}{qa}');plot_cells.append(dict(figure=phase,kind='gene',branch=z.branch,name=g,value=z.logFC,q=z.gene_q,LE=z.gamma_LE_status,annotation=aa[-1]))
   vals.append(vv);anns.append(aa)
  xl=[]
  for g in gs:
   rr=gtable[(gtable.phase==phase)&(gtable.gene==g)]
   r=rr[rr.modality=='RNA_BACKGROUND'].iloc[0];p=rr[rr.modality=='PROTEIN_BACKGROUND'].iloc[0]
   xl.append(f'{g}\nLE {r.within_modality_phase_LE_count}/{r.within_modality_phase_evaluable_denominator}; {p.within_modality_phase_LE_count}/{p.within_modality_phase_evaluable_denominator}')
  heat(ax,vals,anns,xl,2,ylabels=k==0)
  ax=fig.add_subplot(grid[1,k]);ax.set_title('原41程序背景',fontsize=13,pad=15)
  if ps:
   vals=[];anns=[]
   for pre in prefix:
    vv=[];aa=[]
    for p in ps:
     z=P[(P.branch==pre+'_'+phase)&(P.family=='ORIGINAL41')&(P.pathway==p)].iloc[0];v=num(z.NES);n=num(z.covered_n)
     label='NOT\nRUN' if z.status=='NOT_RUN_EXISTING_SCOPE' else (f'LOW n\nn={int(n)}' if not np.isfinite(v) else f'{v:+.2f}'+('*' if num(z.q)<.05 else '')+f'\nn={int(n)}')
     vv.append(v);aa.append(label);plot_cells.append(dict(figure=phase,kind='pathway',branch=z.branch,name=p,value=z.NES,q=z.q,LE='',annotation=label))
    vals.append(vv);anns.append(aa)
   heat(ax,vals,anns,[short[p] for p in ps],2.5,ylabels=False)
  else:
   ax.axis('off');ax.text(.5,.5,'原41无专门对应集合\n不新建或替代集合\n\n完整原41结果见配套CSV',ha='center',va='center',fontsize=12,color='#53636c',transform=ax.transAxes)
 c1=fig.add_axes([.18,.135,.25,.018]);fig.colorbar(plt.cm.ScalarMappable(norm=colors.Normalize(-2,2),cmap=cmap),cax=c1,orientation='horizontal',label='gene logFC：AB−CU（RNA），两阶段共用范围')
 c2=fig.add_axes([.58,.135,.25,.018]);fig.colorbar(plt.cm.ScalarMappable(norm=colors.Normalize(-2.5,2.5),cmap=cmap),cax=c2,orientation='horizontal',label='原41通路NES：独立效应尺度')
 note='基线LE取原41 IFNγ；四RNA原gene BH分别853/3447/1159/6064，TR_Tcm为780；原41 BH可检验集合数36/38/37/39/36。' if phase=='baseline' else 'RNA深度LE取既有六集合γ，原41未运行；RNA深度gene q未计算。TR_Tcm LE取原41，gene BH=780，原41 BH=36。'
 fig.text(.065,.070,note,fontsize=11)
 fig.text(.065,.043,'基因下LE分母依次为四RNA；TR_Tcm。TR_Tcm IFNγ深度：原36集合q=0.030921；12计划项q=0.057976，均保留。无深度患者Δ。',fontsize=11)
 fig.text(.065,.018,'来源：HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1现成表；患者为原统计单位；本图无新模型/检验。版本 HUMAN-CD8-IFN-FUNCTION-FIGURES-01 v1',fontsize=10)
 savefig(fig,'01_BASELINE_SIX_FUNCTIONS' if phase=='baseline' else '02_DEPTH_SIX_FUNCTIONS')
# All saved patient observations; IQR/median are read from existing summary, not recomputed.
fig,axes=plt.subplots(1,6,figsize=(30,12));fig.subplots_adjust(left=.065,right=.99,top=.77,bottom=.16,wspace=.55)
colors5=['#245d86','#8b6d28','#37877c','#b35e70','#68598e']
raw=D[D.gene.isin(genes)].existing_delta_log2CPM.map(num);lo=np.floor(raw.min());hi=np.ceil(raw.max());patient_marks=[]
for ax,(title,gs,_) in zip(axes,panels):
 ticks=[];labels=[];row=0
 for g in gs:
  ax.text(.0,1-row/(len(gs)*6),g,transform=ax.transAxes,fontsize=13,fontweight='bold',va='bottom')
  for i,pre in enumerate(prefix):
   b=pre+'_baseline';sub=D[(D.branch==b)&(D.gene==g)].sort_values('patient_unit');q=Q[(Q.branch==b)&(Q.gene==g)].iloc[0]
   vals=sub.existing_delta_log2CPM.map(num).to_numpy();offset=np.linspace(-.14,.14,len(vals))
   ax.scatter(vals,row+offset,s=22,color=colors5[i],alpha=.78,edgecolor='white',linewidth=.3,zorder=3)
   ax.plot([num(q.q25),num(q.q75)],[row,row],color='#25313b',lw=2.0,zorder=4);ax.plot(num(q['median']),row,marker='|',color='black',markersize=12,zorder=5)
   for (_,z),v in zip(sub.iterrows(),vals):patient_marks.append(dict(branch=b,gene=g,patient_unit=z.patient_unit,value=z.existing_delta_log2CPM))
   ticks.append(row);labels.append(f'{blabel[i]}  {q.negative}/{q.n_available}');row+=1
  row+=1
 ax.set_yticks(ticks,labels,fontsize=9);ax.set_ylim(len(gs)*6-.5,-1);ax.set_xlim(lo-.3,hi+.3);ax.axvline(0,color='#7b858b',ls='--',lw=1);ax.grid(axis='x',color='#e1e5e7',lw=.6)
 ax.set_title(title,fontsize=16,pad=20);ax.set_xlabel('原患者 Δ log2CPM（AB−CU）',fontsize=11)
fig.suptitle('患者层：六功能栏中的原始配对Δ分布',fontsize=23,y=.97)
fig.text(.065,.91,'每点=原背景内一个患者对；黑线=已有Q1–Q3，竖线=已有中位数（不是置信区间）；行末=负向患者/有值患者',fontsize=14)
fig.text(.065,.875,'五背景患者对数7 / 8 / 16 / 8 / 8；TR_Tcm与314596 RNA同队列，不能作为新增独立患者；无新统计检验',fontsize=13)
fig.text(.065,.085,'尺度：edgeR TMM log2CPM，prior.count=2；只连接既有患者Δ，不重归一化。没有深度条件患者Δ，故仅展示原始配对层。',fontsize=12)
fig.text(.065,.046,'来源：EXISTING_PATIENT_DELTA_LONG / PATIENT_DELTA_DESCRIPTIVE；基因方向异质性原样保留。HUMAN-CD8-IFN-FUNCTION-FIGURES-01 v1',fontsize=11)
savefig(fig,'03_PATIENT_DELTA_SIX_FUNCTIONS')
out('PLOT_VALUE_AUDIT.csv',pd.DataFrame(plot_cells));out('PATIENT_PLOT_VALUE_AUDIT.csv',pd.DataFrame(patient_marks))
# IFN family context: all values including original41 NOT_RUN; no chosen minimum q.
fig,axes=plt.subplots(1,2,figsize=(16,7));fig.subplots_adjust(left=.18,right=.98,top=.78,bottom=.23,wspace=.20)
for ax,phase in zip(axes,['baseline','depth']):
 vals=[];anns=[]
 for pre in prefix:
  vv=[];aa=[]
  for fam in ['ORIGINAL41','SIX_FIXED']:
   z=ifn[(ifn.branch==pre+'_'+phase)&(ifn.family==fam)].iloc[0];v=num(z.NES);vv.append(v)
   aa.append('NOT RUN' if z.status=='NOT_RUN_EXISTING_SCOPE' else f'NES {v:+.3f}\nq={num(z.q):.6f}\nBH n={int(num(z.BH_n))}')
  vals.append(vv);anns.append(aa)
 heat(ax,vals,anns,['原41家族 IFNγ','既有六集合 γ-full'],2.5,ylabels=phase=='baseline');ax.set_title(phase,fontsize=16)
fig.suptitle('IFNγ：保留原校正家族，不选择较小q',fontsize=22,y=.96)
fig.text(.18,.84,'色=NES；数字直接来自既有结果；原41可检验家族与六集合计划家族分列',fontsize=13)
cb=fig.add_axes([.43,.155,.30,.018]);fig.colorbar(plt.cm.ScalarMappable(norm=colors.Normalize(-2.5,2.5),cmap=cmap),cax=cb,orientation='horizontal');cb.tick_params(labelsize=9)
fig.text(.76,.15,'NES',fontsize=10)
fig.text(.18,.10,'RNA六集合BH n=6/分支；TR_Tcm六集合BH n=12跨两分支；两家族NES/P略异，均沿用原运行。',fontsize=11)
fig.text(.18,.055,'非独立重复；q支持差异不证明刺激特异性或深度因果。来源同主图，v1；无新增GSEA。',fontsize=11)
savefig(fig,'04_IFNG_FAMILY_CONTEXT')
# ADT catalogue-only inventory. Explicit aliases; no expression matrix or RDS reads.
p314=R/'results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/prepare01/panel_presence.csv'
p314ref=R/'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/controller_review_v1/GSE314596_TotalSeqA_Amgen.feature_ref.csv'
p253=R/'results/tables/HUMAN-GSE253902-TPEX-ORTHOGONAL-INPUT-FEASIBILITY-01_actual_ADT_panel_v1.csv'
a314=rd(p314)[['feature','isotype','nonprotein','in_CLR_denominator']];ref=rd(p314ref);a253=rd(p253)
out('ADT_GSE314596_ALL279_CATALOGUE.csv',a314);out('ADT_GSE314596_REFERENCE279.csv',ref);out('ADT_GSE253902_FROZEN283_CATALOGUE.csv',a253)
assert len(a314)==279 and a314.isotype.map(yes).sum()==9 and a314.in_CLR_denominator.map(yes).sum()==270
assert len(a253)==283 and a253.isotype_control.map(yes).sum()==9
patientpanels=[]
for patient in ['carotid_5','carotid_7','carotid_8','carotid_10','carotid_11','carotid_12']:
 pp=R/f'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/patients/{patient}/ADT_panel.csv';aa=rd(pp)
 assert set(aa.feature_id)==set(a253.feature_id);patientpanels.append(dict(patient=patient,n=len(aa),same_feature_ids=True,source=str(pp.relative_to(R))))
out('ADT_GSE253902_SIX_PANEL_IDENTITY.csv',pd.DataFrame(patientpanels))
specpath=R/'reports/tasks/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_program_specification_v1a.json'
spec=json.loads(source(specpath).read_text(encoding='utf-8-sig'))
headpath=R/'results/tables/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_cell_RNA_ADT_evidence_v1a.csv.gz'
# Header only; no expression values read. Hash identity, without deserializing counts.
source(headpath)
with gzip.open(headpath,'rt',encoding='utf-8-sig') as ff:header=next(csv.reader(ff))
put('inputs/GSE253902_EXISTING_EXPORT_HEADER_ONLY.json',{'source':str(headpath.relative_to(R)),'columns':header,'read_scope':'header only; no expression values'})
for p in ['results/HUMAN_GSE314596_ADT_RNA_01_v1/reports/01_ADT_PANEL_AND_MATCHING.md','reports/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_methods_v1a.md','results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/remote/export02/export_receipt.json','results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/prepare01/config.json']:
 source(R/p)
targets=[('MHC-II','HLA-DR','HLA-DR','HLA-DR','HLA-DR','HLA-DR family, not HLA-DRB1-specific'),('MHC-II','pan-MHC-II','HLAII','HLA-DR_DP_DQ','HLA_DR.DP.DQ','HLA-DR/DP/DQ broad target'),('MHC-II','CD74','CD74.1','CD74','CD74','surface CD74 target; not intracellular processing capacity'),('MHC-I结构','pan-HLA-I','HLA-A.B.C','HLA-ABC','HLA-A.B.C','HLA-A/B/C combined, not separate genes'),('MHC-I结构','HLA-A2','HLA-A2','HLA-A2','HLA-A2','allele-specific context, not pan HLA-A'),('MHC-I结构','B2M',None,'Beta2-microglobulin',None,'beta2-microglobulin; absent panel does not mean absent expression'),('活化/驻留','CD69','CD69.1','CD69','CD69','activation / residency context'),('活化/驻留','CD38','CD38.1','CD38','CD38','contextual activation marker, not a function assay')]
adt=[]
for panel,target,f314,f253,rid,note in targets:
 for cohort,frame,key,feat in [('GSE314596',a314,'feature',f314),('GSE253902',a253,'feature_id',f253)]:
  match=frame[frame[key]==feat] if feat else frame.iloc[:0];present=len(match)==1
  assert len(match)<=1
  if cohort=='GSE314596':
   rr=ref[ref.id==rid] if rid else ref.iloc[:0]
   original=match.iloc[0]['feature'] if present else 'NOT_IN_PANEL';ridv=rr.iloc[0]['id'] if len(rr)==1 else 'NA';rname=rr.iloc[0]['name'] if len(rr)==1 else 'NA'
   export='EXISTING_LOCAL_RAW_AND_CLR270_CD38_OLD_SCOPE' if target=='CD38' else ('PANEL_PRESENT_NO_TARGET_LOCAL_EXPORT_CONFIRMED' if present else 'NOT_IN_PANEL')
   layer='counts/source data CLR279 exists per prior receipt; project CLR270; new values not read'
   path=str(p314.relative_to(R));isotype=match.iloc[0]['isotype'] if present else 'NA'
  else:
   original=match.iloc[0]['feature_symbol'] if present else 'NOT_IN_PANEL';ridv=feat or 'NA';rname=original
   export='EXISTING_LOCAL_RAW_AND_CLR274_CD69_OLD_PROXY_SCOPE' if target=='CD69' and 'ADT_CLR_CD69' in header else ('PANEL_PRESENT_NO_TARGET_LOCAL_EXPORT_CONFIRMED' if present else 'NOT_IN_PANEL')
   layer='published Antibody Capture counts; existing CLR274 only selected targets; background model unresolved'
   path=str(p253.relative_to(R));isotype=match.iloc[0]['isotype_control'] if present else 'NA'
  adt.append(dict(cohort=cohort,function_panel=panel,target=target,present=present,original_feature=original,reference_id=ridv,reference_name=rname,isotype_control=isotype,clone='NOT_RECORDED_IN_FROZEN_CATALOGUES',measurement_layer=layer,existing_export_status=export,source=path,version='frozen local catalogue; SHA in SOURCE_MANIFEST.csv',interpretation_limit=note))
for panel,gs in [('加工/蛋白酶体',['PSMB9','PSME1','PSME2']),('效应/细胞毒',['GZMA']),('应激',['MT2A']),('IFN交叉',['LY6E'])]:
 for g in gs:
  # Search explicit names/aliases across every catalogue field (no inferred expression).
  for cohort,frame,path in [('GSE314596',ref,p314ref),('GSE253902',a253,p253)]:
   assert not frame.astype(str).apply(lambda c:c.str.contains(g,case=False,regex=False)).any().any()
   adt.append(dict(cohort=cohort,function_panel=panel,target=g,present=False,original_feature='NOT_IN_PANEL',reference_id='NA',reference_name='NA',isotype_control='NA',clone='NOT_RECORDED_IN_FROZEN_CATALOGUES',measurement_layer='No direct target identified in frozen surface ADT catalogue',existing_export_status='NOT_IN_PANEL',source=str(path.relative_to(R)),version='frozen local catalogue; SHA in SOURCE_MANIFEST.csv',interpretation_limit='No direct antibody entry; not evidence of absent biological expression; surface panel cannot measure intracellular function'))
out('ADT_FUNCTION_TARGET_AVAILABILITY.csv',pd.DataFrame(adt))
ctrl=[]
for _,z in a314[a314.isotype.map(yes)].iterrows():ctrl.append(dict(cohort='GSE314596',feature=z.feature,role='ISOTYPE_CONTROL',CLR_denominator=False))
for _,z in a253[a253.isotype_control.map(yes)].iterrows():ctrl.append(dict(cohort='GSE253902',feature=z.feature_symbol,role='ISOTYPE_CONTROL',CLR_denominator=False))
ctrl.extend([dict(cohort='GSE314596',feature='IGHG1.1',role='BIOLOGICAL_IG_TARGET_NOT_ISOTYPE',CLR_denominator=True),dict(cohort='GSE253902',feature='IgG_Fc_ADT',role='BIOLOGICAL_IG_TARGET_NOT_ISOTYPE',CLR_denominator=True)])
out('ADT_CONTROLS_AND_IG_TARGETS.csv',pd.DataFrame(ctrl))
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
out('SOURCE_MANIFEST.csv',pd.DataFrame([dict(path=p,**v) for p,v in sources.items()]))
assert all(sha(R/p)==v['sha256'] for p,v in sources.items())
put('receipts/RENDER_AND_CATALOGUE_COMPLETE.json',{'status':'COMPLETE','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'figures':4,'gene_rows':len(gtable),'patient_plot_points':len(patient_marks),'sources':len(sources),'new_scientific_tests':0,'new_expression_export':0,'new_normalization':0,'RDS_reads':0,'source_hashes_unchanged':True,'previous_delivery_all_hashes_unchanged':True,'font_warnings':0,'visual_QA':'PENDING'})
print('RENDER_AND_CATALOGUE_COMPLETE',len(gtable),len(patient_marks),len(sources))
