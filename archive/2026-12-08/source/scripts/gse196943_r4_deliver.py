from pathlib import Path
import json,hashlib,shutil,datetime
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1];B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R4';P=B/'R3'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(n,x):(D/'receipts'/n).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def table(x,n):x.to_csv(D/'tables'/n,index=False,encoding='utf-8-sig')
checks=[]
def ck(n,v):checks.append(dict(check=n,PASS=bool(v)));assert v,n
lock=json.loads((D/'receipts/ENTRY_FREEZE.json').read_text(encoding='utf-8'));complete=json.loads((D/'receipts/AB_COMPLETE.json').read_text(encoding='utf-8'));start=json.loads((D/'receipts/AB_START.json').read_text(encoding='utf-8'))
m=pd.read_csv(D/'tables/cell_adjudication.csv');s=pd.read_csv(D/'tables/frozen_AB_members.csv.gz');cover=pd.read_csv(D/'tables/patient_AB_and_pair_readiness.csv',keep_default_na=False)
ck('membership_frozen_unchanged',sha(D/'tables/cell_adjudication.csv')==lock['membership_sha256']==start['membership_sha256'])
ck('criteria_unchanged',sha(D/'reports/ANNOTATION_CRITERIA.md')==lock['criteria_sha256'])
ck('decision_before_AB',lock['time_UTC']<start['time_UTC'])
ck('triage_partition',len(m)==9380 and m.identity_decision.value_counts().to_dict()=={'INCLUDE':8571,'PENDING':670,'EXCLUDE':139})
ck('score_exact_accepted_set',len(s)==8571 and set(s.cell_key)==set(m.loc[m.entry_included,'cell_key']))
ck('10_patients',s.patient.nunique()==10 and not s.patient.isin(['H','I']).any())
ck('all_layers_partition',s.layer.value_counts().to_dict()=={'U':4137,'C':3482,'B':724,'A':228})
ck('scalar_all8571_equal',json.loads((D/'receipts/AB_SCALAR_CHECK.json').read_text(encoding='utf-8'))['all_equal'])
ck('single_score_run',complete['real_AB_runs']==1 and complete['edgeR_runs']==complete['GSEA_runs']==0)
q=pd.read_csv(D/'tables/patient_full_entry_quantiles.csv');counts=s.groupby('patient').size();ck('quantiles_all_patient_entry',all(q.n_entry==q.patient_unit.map(counts)))
for p,z in s.groupby('patient'):
 for field in ['S','memory','terminal','effector','cytotoxic']:
  for quantile in [.5,.75]:
   a=float(q[(q.patient_unit==p)&(q.field==field)&(q.q==quantile)].value.iloc[0]);ck('numpy_type7_'+p+'_'+field+'_'+str(quantile),np.isclose(a,np.quantile(z[field],quantile,method='linear'),rtol=0,atol=1e-12))
ck('patient_count_sums',cover.A.astype(int).sum()==228 and cover.B.astype(int).sum()==724 and cover.entry.sum()==8571)
ck('K_candidate_count_fail',int(cover.loc[cover.patient=='K','A_plus_B'].iloc[0])==4)
ck('no_confirmed_reference',m.reference_included.sum()==0 and complete['formal_pairs'] is None)
# No-input patients are not biological zero counts. Display correction only; no score rerun.
shutil.copy2(D/'tables/patient_AB_and_pair_readiness.csv',D/'inputs/patient_AB_table_before_HI_NA_format.csv')
for col in ['A','B','A_plus_B','C','U']:
 cover[col]=cover[col].astype(object);cover.loc[cover.patient.isin(['H','I']),col]='NA_NO_SOURCE_ENTRY'
table(cover,'patient_AB_and_pair_readiness.csv')
ledger=pd.read_csv(P/'tables/all_original_cells_R3_ledger.csv',keep_default_na=False)
new=m[['original_column_1based','identity_decision','identity_reason','reference_decision','reference_reason','entry_included']].rename(columns={c:'R4_'+c for c in ['identity_decision','identity_reason','reference_decision','reference_reason','entry_included']})
ledger=ledger.merge(new,on='original_column_1based',how='left',validate='one_to_one');ledger=ledger.merge(s[['original_column_1based','layer']].rename(columns={'layer':'R4_layer'}),on='original_column_1based',how='left',validate='one_to_one')
for c in new.columns:
 if c!='original_column_1based':ledger[c]=ledger[c].fillna('OUTSIDE_R4_SCOPE_SOURCE_LEDGER_PRESERVED')
ledger.R4_layer=ledger.R4_layer.fillna('NA_NOT_SCORED');ck('all_original_26352',len(ledger)==26352 and ledger.original_column_1based.is_unique);ck('548_prior_overlap_retained',ledger.known_Wirka_shared_expression.astype(str).str.lower().eq('true').sum()==548)
table(ledger,'all_original_cells_R4_ledger.csv')
for state in ['INCLUDE','EXCLUDE','PENDING']:table(m[m.identity_decision==state],'identity_'+state.lower()+'_members.csv')
for state in ['INCLUDE','EXCLUDE','PENDING']:table(m[m.reference_decision==state],'reference_'+state.lower()+'_members.csv')
gaps={
'A':'主要A-C1为GZMK/IL7R记忆-效应，早期归巢程序不成组；局部C3早期/身份混合8成员待决，另28身份待决。',
'B':'主要B-C3为较浅GZMK混合效应，未建立naive/Tcm背景；C1的3成员有片段记忆证据但无法锁具体状态，另7身份待决。',
'C':'主要C-C6及C7为细胞毒；C1/C3共10有TCF7/SELL与效应混合、缺可比归巢状态边界，另12身份待决。',
'D':'C5的674纳入CD8有成组早期记忆和GZMK异质性，未将整群冒称naive/Tcm；D单患者本身不是否决理由。C9细胞毒；21身份待决。',
'E':'C0/C4以细胞毒/效应混合为主；C2的25有TCF7/CCR7片段及GZMK混合，无法锁具体可比参照成员；68身份待决。',
'F':'C2主要GZMK记忆-效应；C0/C4共72早期/效应或CD8支持混合待决，151身份待决。',
'G':'两个现成状态均偏GZMK记忆-效应，不能仅IL7R/GZMK改作naive/Tcm；5身份待决。',
'J':'C0/C2/C4均效应/细胞毒混合，不符合本轮相近naive/Tcm背景；43身份待决。',
'K':'已冻结入口A+B=4，候选数量已不能达5；同时C3的1个局部无明确记忆程序、115身份待决，参照仍未闭合。',
'L':'两个既有状态共542以GZMK伴部分TCF7/归巢信号，具体naive/Tcm成员边界未确定；220身份待决，不能为配对扩大背景。'}
table(pd.DataFrame([dict(patient=p,conclusion='CURRENT_SPECIFIC_VALIDATION_NOT_READY',reason=r) for p,r in gaps.items()]),'patient_specific_gaps.csv')
fig,axs=plt.subplots(1,2,figsize=(11,4.6),layout='constrained');x=cover[~cover.patient.isin(['H','I'])].copy();a=x.A.astype(int);b=x.B.astype(int)
axs[0].bar(x.patient,a,label='A',color='#376F91');axs[0].bar(x.patient,b,bottom=a,label='B',color='#80B8B0');axs[0].set_title('Frozen full-entry A/B counts');axs[0].set_ylabel('Cells');axs[0].legend(frameon=False)
for i,v in enumerate(a+b):axs[0].text(i,int(v)+3,str(v),ha='center',fontsize=8)
base=np.zeros(len(x))
for field,label,color in [('entry','Included','#376F91'),('identity_excluded','Excluded this scope','#D4A065'),('identity_pending','Pending','#B8B8B8')]:
 vals=x[field].astype(int).to_numpy();axs[1].bar(x.patient,vals,bottom=base,label=label,color=color);base+=vals
axs[1].set_title('Identity decisions (reference separate)');axs[1].set_ylabel('Cells');axs[1].legend(frameon=False,fontsize=8)
fig.suptitle('GSE196943 R4 — counts do not establish paired readiness',fontsize=13)
fig.supxlabel('One unit = patient; source R3 corrected original counts. Frozen original A/B functions, full-entry ddof1 / patient type7.\nNo validated reference state: formal candidate/reference pairs and df remain NA; no DE/GSEA.',fontsize=8)
fig.savefig(D/'figures/identity_and_AB_counts.png',dpi=180);fig.savefig(D/'figures/identity_and_AB_counts.pdf');plt.close(fig)
protected=[]
for parent in [B,B/'R1',B/'R2',B/'R3']:
 entries=json.loads((parent/'MANIFEST.json').read_text(encoding='utf-8'))
 for item in entries:ck(str(parent.relative_to(B))+'/'+item['path'],sha(parent/item['path'])==item['sha256'])
 protected.append(dict(phase=str(parent.relative_to(B)),files=len(entries),unchanged=True))
for item in json.loads((D/'inputs/FROZEN_INPUTS.json').read_text(encoding='utf-8')):ck('input_'+item['path'],sha(R/item['path'])==item['sha256'])
save('FINAL_QA.json',dict(status='PASS',checks=len(checks),independent_external_auditor=False,protected=protected,checks_detail=checks));table(pd.DataFrame(checks),'QA_checks.csv')
lines=['|患者|最终入口|A|B|A+B|参照待决成员|','|---|---:|---:|---:|---:|---:|']
for row in x.itertuples():lines.append(f'|{row.patient}|{row.entry}|{row.A}|{row.B}|{row.A_plus_B}|{row.reference_members_pending}|')
report='''# GSE196943 R4：入口判定与原AB计数完成；不作为当前特定验证主队列

**明确结论：现有资料不足以建立本轮所需跨患者可比naive/Tcm样CD8参照，因此不再把GSE196943作为当前这项验证的主队列。** 本轮完成实际成员判定和一次原AB计数，不以“仍需进一步审阅”自动延长。不是宣称该队列无记忆细胞、无科研价值或任何用途都不能用。

## 已验证的成员与计数

身份三类：**纳入8571、不适合本轮纯入口139、待决670**，逐细胞名单与原因均已落表。纳入是有界RNA相容入口，基于作者宽CD8及既有群体多marker证据；未把单个基因阴性、患者集中或不同cluster当作否决条件。139是持续T/B或T/髓系混合程序，不等于证明doublet；670为188非经典受体联合疑点及482低谱系记忆信号。原稿中全部formal_entry NA已被实际三类判定取代。

参照单独判：明确符合0、当前定义不符合7375、局部待决2005。**0是已验收参照成员数，不是生物学记忆细胞为0；正式配对数仍为NA。** 各患者不同cluster都已检查，未强求同群；D-C5早期记忆/GZMK混合、L等患者的局部记忆信号没有因单患者或群号不同被否决，但在现有信息下不能锁定可比参照的具体成员。没有新分群、classifier、marker百分比门或为凑数扩大背景。

身份INCLUDE全集8571在看真实AB之前冻结。原函数一次运行得到**A228、B724、A+B952、C3482、U4137**；8571个成员与独立标量实现逐一一致。标准化为全部最终入口cell-weighted ddof1、患者全部入口type7分位数；未在记忆子集重标定。

'''+ '\n'.join(lines)+'''

上表A/B为全入口计数，不是已匹配记忆背景内的正式候选数。**K全入口A+B=4，在本轮固定入口内已不满足候选≥5；其余9位达到此单项数量条件，但仍没有可靠参照。** 参照≥10、至少6对、df≥5因此未获验证；不能写成已经测得“0对”或“不足6对”的完整统计结论。正式配对/df为NA，主要终止原因是成员证据不足，同时存在K的已知数量短缺。H/I无来源入口，评分记NA而非生物学零。

## 证据、限制与交付

- [逐细胞三类判定](../tables/cell_adjudication.csv)及identity/reference独立名单；[患者×局部状态证据](../tables/patient_state_evidence.csv)、[188+621原疑点的实际marker](../tables/809_prior_questioned_cells_evidence.csv)、[逐患者具体缺口](../tables/patient_specific_gaps.csv)。
- [患者A/B与配对准备表](../tables/patient_AB_and_pair_readiness.csv)、[完整评分成员](../tables/frozen_AB_members.csv.gz)、[全入口标准化参数](../tables/full_entry_standardization.csv)、[患者全入口分位数](../tables/patient_full_entry_quantiles.csv)。
- [患者记忆证据图](../figures/patient_memory_evidence.png)、[身份及AB计数图](../figures/identity_and_AB_counts.png)；点/比例/计数均为描述性，原科研Seurat5.5.1结果的本地pandas汇总，无新假设检验。
- [评分前标准](ANNOTATION_CRITERIA.md)、[实际判读说明](ADJUDICATION.md)、[入口成员冻结](../receipts/ENTRY_FREEZE.json)均早于真实AB。来源沿R3已核实人T细胞与记忆文献及既有marker代码，不声称新取得全文或独立专家验收。

纳入标签仍属RNA群体背景推断：188受体冲突者明确待决；6个稀疏B共检出成员经T/TCR背景复核保留并列明证据；48个本次整套T/CD8面板未检出者保留作者/群体背景标签且注明低细胞级证据，未擅增“至少检出一基因”的纯化门。不能把这些标签说成逐细胞TCR/蛋白直接验证，也不声称绝对无非经典T/环境RNA。若改变这些成员，标准化入口就会改变，不能沿用本轮A/B作为另一入口结果。

本轮仅使用已核验本地R3表、counts导出和现成群信息，**SSH0、重合并0、重分群0、新classifier0、真实AB1、edgeR0、GSEA0**。有效原评分合成预检复用，只新增键接合最小合成检查。所有R4成果本地留存；修正counts/RDS继续引用R3已本地核SHA副本，不重复大对象读取做预检。原全26352列账本、32歧义键、H/I与548历史同源标识保全，未恢复额外患者。

## 待验证与停止条件

未验证的是2005个参照待决成员及身份未决者的可靠归属，而非通过继续降低门槛就能解决的数值问题。**本轮终态：ENTRY_ADJUDICATION_COMPLETE / FROZEN_AB_COUNTS_COMPLETE / NOT_SUITABLE_AS_CURRENT_SPECIFIC_VALIDATION_MAIN_COHORT / STOPPED。**

建议下一步进行什么：将该队列从当前这项验证的主队列路径移出，保留明确入口、AB计数和待决清单作已授权范围内的描述性资料；统筹汇总现有已满足条件的其他队列结果。除非取得新的独立身份/参照证据并另有明确授权，不继续R5调参追结果，不自动启动新队列或正式IFN统计。
'''
(D/'reports/RESULTS.md').write_text(report,encoding='utf-8')
one='''# GSE196943 R4 一页结果

**结论：不适合作为当前naive/Tcm样CD8背景特定验证的主队列；本轮关闭，不再连续修复追配对。**

已验证：在R3修正结果上完成逐患者/状态实际判读；身份纳入8571、明确不适用139、待决670。纳入入口与判读标准在AB之前冻结。原AB函数一次计数A228/B724（合计952），C3482/U4137，8571标量复算完全一致。

参照：符合0、不符合当前定义7375、局部待决2005；“符合0”是未获得可验收参照名单，不是生物学没有记忆细胞。原5/10/6及df5不变。K的全入口A+B仅4，明确不足候选5；其他9位只通过全入口候选数条件，参照和正式配对仍NA。主要障碍是可比参照成员证据不足，不能把全CD8的C+U代替背景。

保留：全部明确部分、具体条码/患者缺口、每患者AB数量、来源和代码。未把局部疑点扩成全体不可识别。RNA群体标签并非逐细胞TCR/蛋白证实；缺项及低置信度已显式列账。

实施：仅本地描述性复核+一次原AB；SSH0、重分群0、DE/GSEA0。所有产物本地留存，原R3及其他冻结件不改。

[完整结果](RESULTS.md) · [逐患者计数](../tables/patient_AB_and_pair_readiness.csv) · [逐细胞依据](../tables/cell_adjudication.csv)

建议下一步：统筹关闭该队列当前特定验证主路径，汇总已有合格队列；只有新独立身份/参照证据与明确授权才重新评估。\n'''
(D/'reports/ONE_PAGE.md').write_text(one,encoding='utf-8');(D/'README.md').write_text('# GSE196943 R4\n\n[一页结果](reports/ONE_PAGE.md) · [完整结果](reports/RESULTS.md) · [逐患者AB](tables/patient_AB_and_pair_readiness.csv)\n\n本轮结束；不作为当前特定验证主队列。AB1；DE/GSEA0。\n',encoding='utf-8')
save('COMPLETE.json',dict(time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='ENTRY_ADJUDICATION_AB_COUNTS_COMPLETE_NOT_SUITABLE_CURRENT_SPECIFIC_VALIDATION_MAIN_COHORT_STOPPED',entry=8571,identity_exclude=139,identity_pending=670,reference_include=0,reference_exclude=7375,reference_pending=2005,A=228,B=724,AB=952,C=3482,U=4137,formal_pairs=None,formal_df=None,K_AB=4,AB_runs=1,DE_runs=0,GSEA_runs=0,SSH=0,new_clustering=0,new_merges=0,QA_checks=len(checks),all_outputs_local=True,continued_work_authorized=False))
note=f'''## 当前完成：2026-10-19 HUMAN-CD8-GSE196943-VALIDATION-01 R4\n\n- 用户“可以继续”授权已执行：复用R3现成结果逐患者/状态作身份与参照三类判定。身份纳入8571、明确本轮纯入口不适用139、待决670；参照符合0、不符合当前定义7375、待决2005，明确部分和条码/原因保留，不再全部formal_entry NA。\n- 已验证：评分前锁定8571完整受限RNA入口；原函数真实AB仅1次，A228/B724（952）、C3482/U4137，8571独立标量一致。全入口cell-weighted ddof1与患者全入口type7不变。K全入口AB4低于5；其余9只达候选数量单项，正式参照/配对/df仍NA，未宣称0对或生物学无记忆细胞。\n- 结论：成员证据不足以建立当前所需跨患者可比naive/Tcm参照，不再作为当前这项验证的主队列。本轮终态ENTRY_ADJUDICATION_COMPLETE / AB_COUNTS_COMPLETE / NOT_SUITABLE_CURRENT_SPECIFIC_VALIDATION_MAIN_COHORT / STOPPED；不自动R5调参追结果。\n- {len(checks)}核验PASS；旧阶段/R1/R2/R3冻结件保持；本轮SSH0、重合并/分群0、DE/GSEA0，所有交付本地留存。RNA标签及低细胞级证据限制见报告，未声称逐细胞TCR/蛋白验证。\n- [一页结果](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R4/reports/ONE_PAGE.md) · [逐患者AB](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R4/tables/patient_AB_and_pair_readiness.csv) · [完整结果](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R4/reports/RESULTS.md)。建议下一步统筹关闭该特定验证主路径并汇总现有合格队列；新独立身份/参照证据及明确授权到位才再评估。不自动新队列。\n\n'''
changes=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=R/name;old=p.read_bytes();(D/'administrative_before'/('before_final_'+name)).write_bytes(old);text=old.decode('utf-8-sig');p.write_text(note+text if name.startswith('PROJECT') else text+'\n'+note,encoding='utf-8');changes.append(dict(path=name,before_sha256=hashlib.sha256(old).hexdigest(),after_sha256=sha(p),kind='administrative_only'))
save('ADMINISTRATIVE_FINAL.json',changes)
for p in (R/'scripts').glob('gse196943_r4_*'):
 if p.is_file():shutil.copy2(p,D/'code'/p.name)
print(json.dumps(dict(status='DELIVERY_READY',checks=len(checks),protected=protected,AB=952,formal_pairs=None),ensure_ascii=False))
