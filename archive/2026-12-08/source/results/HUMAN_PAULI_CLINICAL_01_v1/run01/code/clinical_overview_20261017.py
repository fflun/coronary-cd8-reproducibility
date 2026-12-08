"""Create a local review index from completed result tables. No new scientific tests."""
from pathlib import Path
import csv,json,hashlib,html,os,shutil
from collections import Counter
from urllib.parse import quote,unquote,urlparse
from html.parser import HTMLParser
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/clinical_overview/CLINICAL_RESULTS_REVIEW_20261017_v1'
SOURCES={};MODULES=[];ROWS=[]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def register(s):
 p=(ROOT/s).resolve();assert p.is_file(),str(p)
 key=p.relative_to(ROOT).as_posix()
 SOURCES.setdefault(key,{'path':key,'bytes':p.stat().st_size,'sha256':digest(p)})
 return p
def read(s):
 p=register(s)
 if p.suffix=='.json':return json.loads(p.read_text(encoding='utf-8-sig'))
 return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def csvout(p,rs):
 keys=list(dict.fromkeys(k for r in rs for k in r))
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rs)
def add(mid,title,dataset,n,unit,method,note,report,source,figures=(),extras=()):
 m={'id':mid,'title':title,'dataset':dataset,'donors':n,'unit':unit,'method':method,'note':note,'report':report,'source':source,'figures':list(figures),'extras':list(extras)}
 for p in [report,source,*figures,*extras]:register(p)
 MODULES.append(m);return m
def row(m,endpoint,n,effect,p='NA',q='NA',other='NA',scope='主结果',ci='NA'):
 ROWS.append(dict(module=m['id'],dataset=m['dataset'],endpoint=endpoint,statistical_unit=m['unit'],evaluable_n=n,effect=effect,CI=ci,raw_P=p,BH_q=q,other_adjustment=other,scope=scope,source=m['source']))
def fmt(v):
 try:return f'{float(v):.6g}'
 except (ValueError,TypeError):return str(v)
def ci(r,a,b):return f"[{fmt(r[a])}, {fmt(r[b])}]"
def link(s,label=None):
 p=register(s);rel=quote(os.path.relpath(p,OUT).replace('\\','/'),safe='/._-')
 return f'<a href="{rel}">{html.escape(label or p.name)}</a>'
def href_local(s):return quote(s,safe='/._-')

def build():
 OUT.mkdir(parents=True,exist_ok=True);(OUT/'tables').mkdir(exist_ok=True)
 register('PROJECT_CURRENT.md');register('STATUS.md')
 a='results/tables/HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_'
 report='reports/HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_integrated_report_v1.md'
 figs=['results/figures/HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_figure01_patient_proportions_v1.png','results/figures/HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_figure02_prespecified_sensitivities_v1.png']
 m=add('g253903_proportion','症状与A+B比例（主）','GSE253903','12：有症状6/无症状6','患者','双侧学生化标签全枚举置换；主项未多重校正','固定2698 core、A90/B222；不能将候选RNA模式称为已确证Tpex。',report,a+'primary_result_v1.csv',figs,[a+'patient_endpoint_table_v2.csv',a+'sensitivity_v1.csv'])
 for r in read(m['source']):row(m,r['endpoint'],r['n_S']+'/'+r['n_A'],fmt(r['delta_pp'])+' pp；有−无症状',r['p_perm'],ci=ci(r,'CI_low_pp','CI_high_pp'))
 m=add('g253903_AB','症状与A、B比例（两项次要终点）','GSE253903','12：6/6','患者','同主置换；Holm m=2（不是BH）','A/B是主A+B的组成部分，不是独立验证。',report,a+'secondary_A_B_results_v1.csv')
 for r in read(m['source']):row(m,r['endpoint'],r['n_S']+'/'+r['n_A'],fmt(r['delta_pp'])+' pp；有−无',r['p_perm'],other='Holm='+r['p_Holm'],ci=ci(r,'CI_low_pp','CI_high_pp'))
 a='results/tables/HUMAN-GSE253903-PATIENT-SYMPTOM-PROGRAM-01_'
 m=add('g253903_program','症状与五个冻结程序','GSE253903','主9：有症状4/无症状5；全来源12','患者','126种标签全枚举；BH m=5','沿用旧≥5候选主范围；细胞毒/增殖患者中位数恒定，P=1不是证明功能相同。','reports/HUMAN-GSE253903-PATIENT-SYMPTOM-PROGRAM-01_executor_evidence_v1.md',a+'primary_results_v1.csv',['results/figures/HUMAN-GSE253903-PATIENT-SYMPTOM-PROGRAM-01_patient_programs_v1.png','results/figures/HUMAN-GSE253903-PATIENT-SYMPTOM-PROGRAM-01_stability_v1a.png'],[a+'patient_program_summary_v1.csv',a+'ge3_sensitivity_v1.csv',a+'leave_one_patient_out_v1.csv'])
 for r in read(m['source']):row(m,r['program'],r['n_S']+'/'+r['n_A'],fmt(r['delta'])+' score；有−无患者中位数的组均值差',r['p'],r['q_BH5'],ci=ci(r,'ci_lo','ci_hi'))
 a='results/HUMAN_GSE253903_C1_SYMPTOM_CONTRAST_01_v1/'
 m=add('g253903_C1','症状与C1候选−参照差距','GSE253903','主7：有症状3/无症状4','患者','35种标签全枚举；BH m=3','GZMA方向在预定敏感性保留；CST7/CCL4可翻向。候选内差异不等于临床组差异。','reports/HUMAN-GSE253903-C1-SYMPTOM-CONTRAST-01_completion_v1.md',a+'primary_results.json',extras=[a+'patient_deltas.json',a+'sensitivity_results.json',a+'leave_one_patient_out.json'])
 for r in read(m['source']):row(m,r['gene'],f"{r['n_symptomatic']}/{r['n_asymptomatic']}",fmt(r['difference_symptomatic_minus_asymptomatic'])+' log2CPM差距之差；有−无',r['exact_absolute_tail_P'],r['BH_q_three_endpoints'],ci=ci(r,'approx_CI95_low','approx_CI95_high'))
 for name in ['primary_results','patient_deltas','sensitivity_results','leave_one_patient_out']:
  rr=read(a+name+'.json');csvout(OUT/'tables'/('GSE253903_C1_'+name+'.csv'),rr)

 a='results/HUMAN_GSE314596_CLINICAL_01_v1/'
 rr=read(a+'tables/all_48_tests_with_BH.csv')
 definitions=[
 ('HF_proportion_pairwise','心肌病/供心：A与B占比','26：ICM12/NICM9/Donor5','双侧Wilcoxon；BH m=6','01_HF_proportions.png'),
 ('HF_program_pairwise','心肌病/供心：A+B内六程序','26：12/9/5','双侧Wilcoxon；BH m=18','02_HF_programs.png'),
 ('EF_disease21','EF关联：疾病21人主范围','21：ICM12/NICM9','Spearman；BH m=8','03_EF_disease21.png'),
 ('EF_all26','EF关联：全26人补充范围','26：疾病21＋Donor5','Spearman；BH m=8','04_EF_all26.png'),
 ('MI_ICM12','心肌梗死：ICM内MI比较','12：MI阳性8/阴性4','双侧Wilcoxon；BH m=8','05_MI_ICM12.png')]
 for key,title,n,method,fig in definitions:
  m=add('g314596_'+key,title,'GSE314596',n,'供者',method,'固定每供者全CD8分母、A+B内六程序；EF补充含Donor，不能取代疾病主范围。',a+'reports/GSE314596_CLINICAL_RESULTS.md',a+'tables/all_48_tests_with_BH.csv',[a+'figures/'+fig],[a+'tables/donor_analysis_input.csv'])
  for r in rr:
   if r['module']!=key:continue
   if r['rho']:effect='Spearman rho='+fmt(r['rho']);nval=r['n'];interval='NA（未报告）';ep=r['metric']
   else:
    effect=f"中位数差 {fmt(r['median_diff'])}；{r['group1']}−{r['group2']}；均值差 {fmt(r['mean_diff'])}"
    nval=r['n1']+'/'+r['n2'];interval='均值差补充Welch '+ci(r,'mean_diff_CI_low','mean_diff_CI_high');ep=r['metric']+'：'+r['group1']+' vs '+r['group2']
   row(m,ep,nval,effect,r['p'],r['q'],scope='补充范围' if key=='EF_all26' else '预定比较',ci=interval)
 kw=read(a+'tables/all_8_KW_raw_P.csv')
 m=add('g314596_KW','三临床组总体比较：8项KW','GSE314596','26：12/9/5','供者','Kruskal–Wallis；仅原始P','不作为后续比较门控；BH未计算，不能把H统计量当效应。',a+'reports/GSE314596_CLINICAL_RESULTS.md',a+'tables/all_8_KW_raw_P.csv')
 for r in kw:row(m,r['metric'],r['n'],'方向效应不适用于总体检验；H='+fmt(r['H']),r['p'],scope='辅助总体检验')
 a='results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1/'
 rr=read(a+'tables/all_24_indicator_effects.csv')
 for family,title,n in [('disease21_age_sex','EF回归：疾病21人＋年龄/性别','21'),('disease21_age_sex_etiology','EF回归：疾病21人＋年龄/性别/病因','21'),('all26_age_sex_diagnosis','EF回归：全26人＋年龄/性别/诊断','26')]:
  m=add('reg_'+family,title,'GSE314596',n,'供者','R普通线性回归；每层8项BH','同队列三个层级不是三次独立复现；经典OLS区间、影响点及异方差限制保留。',a+'reports/REGRESSION_RESULTS.md',a+'tables/all_24_indicator_effects.csv',[a+'figures/forest_'+family+'.png'],[a+'reports/DIAGNOSTIC_REVIEW.md',a+'tables/model_diagnostics.csv',a+'tables/observation_diagnostics.csv'])
  for r in rr:
   if r['family']==family:row(m,r['metric'],r['n'],f"指标每+{r['increment']}，EF {fmt(r['effect'])}个百分点",r['p'],r['q'],ci=ci(r,'effect_ci_low','effect_ci_high'))

 a='results/tables/HUMAN-CORONARY-HLADRB1-ICM-NICM-EXPLORATORY-01_v1_'
 m=add('coronary_HLA','旧冠脉HLA-DRB1状态差距与ICM/NICM','GSE314596旧工作样本','主14：ICM7/NICM7','工作样本（独立性条件限定）','双侧全枚举；4 HLA Bonferroni仅背景提示','历史临床链接口径，不能与新26人作者桥接结果混为同一分析或独立队列。主P不显著；排除sample10的名义阳性不能替代主结果。','reports/HUMAN-CORONARY-HLADRB1-ICM-NICM-EXPLORATORY-01_completion_v1.md',a+'statistics.csv',extras=[a+'unit_evidence.csv',a+'loo.csv'])
 for r in read(m['source']):row(m,r['view'],r['n_ICM']+'/'+r['n_NICM'],fmt(r['D_pp'])+' pp状态差距之差；ICM−NICM',r['P_exploratory'],other='四HLA Bonferroni背景='+r['P_four_HLA_Bonferroni_context'],scope='主结果' if r['view']=='PRIMARY_MATCHED14' else '预定敏感性',ci=ci(r,'CI95_low','CI95_high'))
 a='results/tables/HUMAN-CORONARY-HLAII-CLINICAL-CONTEXT-01_v1_'
 m=add('coronary_HLA_descriptive','旧冠脉HLA-II与激活背景（描述）','GSE314596旧工作样本','主14：7/7；原背景17','工作样本','描述性差距与LOO；没有P/q','四HLA基因方向不统一，DPA1匹配前后翻向；与上一HLA-DRB1模块重复来源，不算独立证据。','reports/HUMAN-CORONARY-HLAII-CLINICAL-CONTEXT-01_completion_v1.md',a+'clinical_effects.csv',extras=[a+'unit_endpoints.csv',a+'robustness.csv'])
 for r in read(m['source']):
  if r['view']=='P17_MATCHED':row(m,r['endpoint'],r['ICM_n_units']+'/'+r['NICM_n_units'],fmt(r['clinical_delta_ICM_minus_NICM'])+' '+r['measure']+'；ICM−NICM',scope='描述性主匹配；无检验')
 a='results/HUMAN_GSE309462_CD8_STATE_COMPOSITION_SYMPTOM_01_v1/run01/'
 m=add('g309462_composition','症状与CD8状态组成','GSE309462','12：有症状6/无症状6','患者代理单位','双侧标签全枚举；两项Holm（不是BH）','混合/未定仅描述；全部3999 core进入分母。未定约59–60%，深度未调整。','reports/HUMAN-GSE309462-CD8-STATE-COMPOSITION-SYMPTOM-01_executor_evidence_v1.md',a+'tables/composition_endpoints.csv',[a+'figures/01_patient_composition.png',a+'figures/02_endpoints_stability_depth.png'],[a+'tables/patient_composition.csv',a+'tables/stability_summary.csv'])
 for r in read(m['source']):row(m,r['state'],r['n_sym']+'/'+r['n_asym'],fmt(r['D_pp'])+' pp；有−无症状',r['P_raw'],other='Holm='+r['P_Holm'],scope='描述性' if r['P_raw']=='NA' else '主结果',ci=ci(r,'CI_low','CI_high'))
 a='results/HUMAN_GSE309462_HLADRB1_SYMPTOM_STATE_GAP_01_v1/run01/remote_final/'
 m=add('g309462_HLA','症状与HLA-DRB1状态差距','GSE309462','主10：有症状5/无症状5；敏感性人数逐表','患者代理单位','主双侧标签全枚举；敏感性不新增P','强细胞毒减记忆的HLA-DRB1检出差；方向保留不代表显著。','reports/HUMAN-GSE309462-HLADRB1-SYMPTOM-STATE-GAP-01_executor_evidence_v1.md',a+'comparison_results.csv',[a+'patient_state_gap.png',a+'effect_sensitivity.png'],[a+'patient_endpoints.csv',a+'leave_one_patient_out.csv'])
 for r in read(m['source']):row(m,r['branch'],r['n_sym']+'/'+r['n_asym'],fmt(r['D'])+' pp状态差距之差；有−无',r['P'],scope='主结果' if r['branch']=='primary_ge5' else '敏感性效应，无新增检验',ci=ci(r,'CI_low','CI_high'))

 pauli='results/HUMAN_PAULI_CLINICAL_01_v1/run01/'
 pauli_rows=read(pauli+'tables/all_8_tests_with_BH.csv')
 for family,title,n,method,fig in [
  ('proportions','Pauli斑块稳定性：A与B比例','17：稳定7/不稳定10','双侧Mann–Whitney U；auto实际渐近＋ties/连续性校正；BH m=2','01_AB_proportions_v2.png'),
  ('programs','Pauli斑块稳定性：A+B内六程序','9：稳定4/不稳定5；其余8人无A+B','双侧Mann–Whitney U；auto实际exact；BH m=6','02_six_programs_v2.png')]:
  m=add('pauli_'+family,title,'Pauli / GSE247238+GSE294291',n,'患者',method,'752个Plaque宽入口；A9/B41/C435/U267。无A+B的程序为NA；未套用小细胞数门槛。效应为不稳定−稳定中位数差，MWU并非专门检验中位数。',pauli+'reports/RESULTS.md',pauli+'tables/all_8_tests_with_BH.csv',[pauli+'figures/'+fig,pauli+'figures/03_patient_coverage.png'],[pauli+'tables/patient_endpoints.csv',pauli+'tables/patient_endpoints_long.csv',pauli+'reports/METHODS_AND_ADAPTATIONS.md'])
  for x in pauli_rows:
   if x['family']==family:row(m,x['endpoint'],x['n_stable']+'/'+x['n_unstable']+'（稳定/不稳定）',fmt(x['median_difference'])+' '+x['effect_unit']+'；不稳定−稳定；rank-biserial='+fmt(x['rank_biserial']),x['p'],x['q'],ci='NA（预定方案未计算）')
 assert len(pauli_rows)==8 and not any(float(x['p'])<.05 or float(x['q'])<.05 for x in pauli_rows)

 assert len(rr)==24
 clinical=[r for r in ROWS if r['module'].startswith('g314596_') and r['module']!='g314596_KW']
 assert len(clinical)==48 and sum(float(r['raw_P'])<.05 for r in clinical)==1 and not any(float(r['BH_q'])<.05 for r in clinical)
 regression=[r for r in ROWS if r['module'].startswith('reg_')]
 assert len(regression)==24 and not any(float(r['raw_P'])<.05 for r in regression)
 csvout(OUT/'tables/all_existing_effects_index.csv',ROWS)
 summaries=[]
 def finite(s):
  try:return float(s)
  except (ValueError,TypeError):return None
 for m in MODULES:
  rs=[r for r in ROWS if r['module']==m['id']];ps=[finite(r['raw_P']) for r in rs];qs=[finite(r['BH_q']) for r in rs];ps=[x for x in ps if x is not None];qs=[x for x in qs if x is not None]
  m['rows']=rs;m['raw_count']=f'{sum(x<.05 for x in ps)}/{len(ps)}' if ps else '无检验'
  m['bh_count']=f'{sum(x<.05 for x in qs)}/{len(qs)}' if qs else '未采用BH'
  summaries.append({k:m[k] for k in ['id','title','dataset','donors','unit','method','raw_count','bh_count','report','source']})
 csvout(OUT/'tables/module_summary.csv',summaries)
 for m in MODULES:
  src=ROOT/m['source'];target=OUT/'tables'/('source_'+m['id']+src.suffix)
  shutil.copyfile(src,target);assert digest(src)==digest(target)
 assessment=OUT/'INITIAL_ASSESSMENT.md';assert assessment.exists()
 display_cols=[('endpoint','端点/比较'),('evaluable_n','可评价人数'),('effect','效应方向与大小'),('CI','原报告区间'),('raw_P','原P'),('BH_q','BH q'),('other_adjustment','其他校正'),('scope','范围')]
 css='''body{font:16px/1.65 "Microsoft YaHei",system-ui,sans-serif;color:#243145;background:#f3f6fa;margin:0}main{max-width:1380px;margin:auto;padding:32px}h1{font-size:32px;line-height:1.25}h2{font-size:23px}h3{font-size:18px}a{color:#1456a0}header,section{background:white;border:1px solid #dbe3ed;border-radius:12px;padding:24px;margin:0 0 24px}nav{display:flex;gap:8px;flex-wrap:wrap}nav a,.pill{background:#eaf1f9;padding:5px 10px;border-radius:6px;text-decoration:none;font-size:14px}.warning{border-left:5px solid #b87819;background:#fff8e9;padding:12px 16px}.muted{color:#526274;font-size:14px}.scroll{overflow:auto;max-height:430px}table{border-collapse:collapse;width:100%;font-size:14px}td,th{padding:9px 12px;text-align:left;vertical-align:top;border-bottom:1px solid #e0e6ed}th{background:#eaf1f9;position:sticky;top:0}td:nth-child(3){min-width:240px}td:first-child{min-width:170px}.figures{display:grid;grid-template-columns:repeat(auto-fit,minmax(400px,1fr));gap:16px}.figures img{width:100%;height:auto;border:1px solid #dbe3ed}.links{display:flex;gap:12px;flex-wrap:wrap;margin:12px 0}input{font:inherit;padding:9px;width:min(96%,580px);border:1px solid #b5c2d3;border-radius:5px}details{margin:16px 0}summary{cursor:pointer;color:#1456a0}code{overflow-wrap:anywhere}@media(max-width:600px){main{padding:12px}header,section{padding:16px}.figures{grid-template-columns:1fr}}@media print{input,nav{display:none}.scroll{max-height:none;overflow:visible}section{break-inside:avoid}}'''
 parts=['<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>临床结果统一审阅 · 2026-10-17</title><style>'+css+'</style></head><body><main><header><p class="muted">单细胞测序项目 · 既有结果只读汇总 · 2026-10-17</p><h1>临床结果统一审阅</h1><p><strong>已完成分析尚未确立稳健的临床关联。</strong>GSE314596全26人EF–Tpex只有名义关联，BH未通过；疾病主范围、24项回归及既有症状比较的主结果均未达到各自预设统计标准。</p><p>所有数值来自现有结果表。本页没有重跑评分、模型或检验，也没有重新合并多重校正家族。症状、心肌病、EF、MI与斑块稳定性是不同问题。</p><div class="links"><a href="INITIAL_ASSESSMENT.md">初步判断</a><a href="tables/module_summary.csv">模块概览CSV</a><a href="tables/all_existing_effects_index.csv">全部效应索引CSV</a><a href="SOURCE_MANIFEST.csv">来源校验</a></div><div class="warning">Pauli已完成：752细胞，A9/B41；比例17人、程序9人可评。8项原P及BH q均未达0.05。科学计算已停止，等待统筹审阅。</div><p><input id="search" placeholder="筛选：GSE253903、回归、EF、HLA…" aria-label="筛选模块"></p><nav>']
 for m in MODULES:parts.append(f'<a href="#{m["id"]}">{html.escape(m["title"])}</a>')
 parts.append('</nav></header><section><h2>初步判断</h2>')
 for text in [
  'GSE253903主A+B比例差为−3.6547个百分点，P=0.370130，区间跨零；次A/B的Holm均0.818182。五程序BH均1。C1 GZMA差距−1.32133、P=0.142857、q=0.428571，方向线索可保留，但不能称临床证实。',
  'GSE314596：48项预设比较原P<0.05为1/48、BH q<0.05为0/48。唯一名义阳性在全26人EF–Tpex补充范围（rho=−0.475360，P=0.014118，q=0.112940）；疾病21人主范围rho=−0.395577、P=0.075902、q=0.607213。8项总体KW也均不显著。',
  '24项回归原P<0.05和BH q<0.05均0/24。Tpex每+0.01分，三层EF效应依次−7.403、−7.753、−8.313个百分点，全部区间跨零；最小P=0.057501不是已显著，也不是三个独立重复。',
  'GSE309462组成两项Holm均1；HLA-DRB1差距主P=0.293651。旧冠脉HLA-DRB1主P=0.336247；排除sample10的敏感性P=0.023310不能代替主分析，四HLA背景Bonferroni=0.093240。',
  '这些阴性/不确定结果应完整保留。小患者数、宽区间、稀疏程序、测量深度、状态定义与临床混杂限制使“没有达到统计标准”不能等同“没有生物学关系”。当前较强证据仍是患者内转录差别和有限外部复现，临床联系应作为探索性补充。']:
  parts.append('<p>'+html.escape(text)+'</p>')
 parts.append('</section>')
 for m in MODULES:
  parts.append(f'<section class="module" id="{m["id"]}"><p class="muted">{html.escape(m["dataset"])} · 已验证：既有计算完成</p><h2>{html.escape(m["title"])}</h2><p><b>人数：</b>{html.escape(m["donors"])}　<b>统计单位：</b>{html.escape(m["unit"])}</p><p>{html.escape(m["method"])}。原P&lt;0.05：<b>{m["raw_count"]}</b>；BH q&lt;0.05：<b>{m["bh_count"]}</b>。分母仅为本模块实际有P/q的行；敏感性与主结果在下表分开标记。</p><p>{html.escape(m["note"])}</p><div class="links">'+link(m['report'],'原报告')+link(m['source'],'完整原统计表')+f'<a href="tables/source_{m["id"]}{Path(m["source"]).suffix}">本目录原样副本</a></div>')
  parts.append('<div class="scroll"><table><thead><tr>'+''.join('<th>'+title+'</th>' for _,title in display_cols)+'</tr></thead><tbody>')
  for r in m['rows']:parts.append('<tr>'+''.join('<td>'+html.escape(fmt(r[k]) if k in ['raw_P','BH_q'] else str(r[k]))+'</td>' for k,_ in display_cols)+'</tr>')
  parts.append('</tbody></table></div>')
  if m['extras']:parts.append('<details><summary>逐患者数据、敏感性与诊断文件</summary><div class="links">'+''.join(link(p) for p in m['extras'])+'</div></details>')
  if m['figures']:
   parts.append('<details open><summary>原始图件（点击查看完整分辨率）</summary><div class="figures">')
   for p in m['figures']:
    rel=quote(os.path.relpath(ROOT/p,OUT).replace('\\','/'),safe='/._-');parts.append(f'<figure><a href="{rel}"><img loading="lazy" src="{rel}" alt="{html.escape(m["title"])}原图"></a><figcaption class="muted">原任务图件；样本单位、方法及具体图件版本见原报告。</figcaption></figure>')
   parts.append('</div></details>')
  parts.append('<p class="muted">原统计路径：<code>'+html.escape(m['source'])+'</code></p></section>')
 parts.append('<section><h2>后续状态与待数据事项</h2><ul><li>Pauli稳定性：已完成并等待统筹审阅；8项原P及BH均未达0.05。'+link('results/HUMAN_PAULI_CLINICAL_01_v1/README.md','执行状态')+' · '+link('results/HUMAN_PAULI_CLINICAL_01_v1/run01/reports/METHODS_AND_ADAPTATIONS.md','实际沿用与适配')+'</li><li>GSE246315糖尿病：12人8/4标签资料可用；糖尿病关联未分析。已经完成的固定程序外部复现不是糖尿病结果。'+link('reports/planning/HUMAN_CLINICAL_RESOURCE_NEXTSTEP_20261017_v1/README.md','资源核查（含历史规划，状态以本页更新为准）')+'</li><li>Fan2024：按本轮统筹交接，基础TCR已完成、匹配RNA仍待作者回信；本轮未打开邮箱，邮件最新状态属待验证，不计为已完成临床分析。GSE314596的TCR/ATAC也未开展本次临床计算。</li></ul><p class="muted">本页只聚合已找到且有直接结果支持的模块；同队列重复使用的患者不能相加为独立样本量。Holm、Bonferroni与BH分别保留。没有BH的模块用NA/未采用标记，不补算q。</p></section></main><script>document.getElementById("search").addEventListener("input",function(){const q=this.value.toLowerCase();document.querySelectorAll("section.module").forEach(x=>x.hidden=!x.textContent.toLowerCase().includes(q));});</script></body></html>')
 (OUT/'INDEX.html').write_text(''.join(parts),encoding='utf-8')
 class Links(HTMLParser):
  def __init__(self):super().__init__();self.links=[];self.ids=set()
  def handle_starttag(self,tag,attrs):
   d=dict(attrs)
   if 'id'in d:self.ids.add(d['id'])
   for a in ['href','src']:
    if a in d:self.links.append(d[a])
 parser=Links();parser.feed((OUT/'INDEX.html').read_text(encoding='utf-8'))
 checks=[]
 # source manifest will be written before resolving its own link
 csvout(OUT/'SOURCE_MANIFEST.csv',list(SOURCES.values()))
 for l in parser.links:
  if l.startswith('#'):ok=l[1:] in parser.ids
  elif urlparse(l).scheme:ok=False
  else:ok=(OUT/unquote(l)).resolve().is_file()
  checks.append({'target':l,'exists_or_anchor_valid':ok})
 assert all(c['exists_or_anchor_valid'] for c in checks)
 csvout(OUT/'LINK_CHECKS.csv',checks)
 protected=[]
 for r in SOURCES.values():
  post=digest(ROOT/r['path']);protected.append({**r,'after_sha256':post,'unchanged':post==r['sha256']})
 assert all(r['unchanged'] for r in protected)
 csvout(OUT/'SOURCE_INTEGRITY_PRE_POST.csv',protected)
 receipt={'utc':datetime.now(timezone.utc).isoformat(),'scope':'read existing reports and tables; assemble local index only','modules':len(MODULES),'existing_effect_rows':len(ROWS),'links_checked':len(checks),'missing_links':0,'protected_sources':len(protected),'unchanged':True,'new_scientific_models':0,'new_scientific_tests':0,'new_expression_read':False,'browser_render_review':'not claimed; HTML links and anchors checked against local filesystem','Pauli':'completed: 752 cells, 17 proportion patients, 9 program patients; 8 tests, none P or BH q below .05; stopped'}
 (OUT/'READ_ONLY_RECEIPT.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
 print(json.dumps(receipt,ensure_ascii=False))

if __name__=='__main__':build()
