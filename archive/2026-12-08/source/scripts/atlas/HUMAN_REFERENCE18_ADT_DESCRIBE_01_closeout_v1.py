"""Narrative, visual receipt and final hash seal from completed descriptive tables only."""
from pathlib import Path
import csv,json,hashlib,datetime,statistics,collections,math
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/HUMAN_REFERENCE18_ADT_DESCRIBE_01_v1/run01'
def read(n):
 with (R/n).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def dump(n,x):
 p=R/n;assert not p.exists();p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def write(n,data):
 p=R/n;assert not p.exists()
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
if __name__=='__main__':
 e=read('tables/cell_marker_view_deltas.csv');d={(r['cell_label'],r['marker'],r['view']):r for r in e};target=read('tables/target_index.csv');byid={r['cell_label']:r for r in target}
 assert len(d)==len(e)==608
 pre=json.loads((R/'logs/input_pre.json').read_text(encoding='utf-8'))
 for x in pre['inputs']:assert sha(Path(x['path']))==x['sha256'] and Path(x['path']).stat().st_size==x['bytes']
 assert sha(Path(pre['authorization_freeze_path']))==pre['authorization_freeze_sha256']
 assert sha(Path(pre['script_path']))==pre['script_sha256']
 refs=read('tables/reference_index.csv');assert len(refs)==1952 and all(r['legacy_membership']=='neither' for r in refs)
 rt={r['trace_id']:r for r in read('tables/comparison_reference_trace.csv')}
 assert len(rt)==32
 rindex={r['barcode']:r for r in refs};tindex={r['barcode']:r for r in target}
 for tr in rt.values():
  keys=tr['reference_barcodes'].split(';');assert len(keys)==len(set(keys))==int(tr['reference_n'])
  assert not set(keys)&set(tindex)
  assert all(rindex[b]['source_unit']==tr['source_unit'] and rindex[b]['dataset']==tindex[tr['target_barcode']]['dataset'] for b in keys)
  assert all((rindex[b]['frozen_cluster']==tr['target_cluster'] if tr['view']=='SAME_FROZEN_CLUSTER' else rindex[b]['old_'+tr['view']+'_eligible']=='True') for b in keys)
 # Recompute deterministic spotchecks from saved exact source-value trace, not existing deltas.
 raw=read('tables/existing_values_trace.csv');rv={(r['barcode'],r['requested_marker'],r['layer_kind']):float(r['value']) for r in raw}
 assert len(rv)==len(raw)==74480
 spot=[]
 for c,m,v in [('C03','PDCD1','A'),('C04','TNFRSF9','N'),('C06','SLAMF6','SAME_FROZEN_CLUSTER'),('C08','TIGIT','A'),('C09','IL7R','M'),('C10','PDCD1','N'),('C14','PDCD1','SAME_FROZEN_CLUSTER'),('C15','CD45RO','M')]:
  row=d[(c,m,v)];keys=rt[row['trace_id']]['reference_barcodes'].split(';');a=sorted(rv[(b,m,'data')] for b in keys);n=len(a);med=a[n//2] if n%2 else (a[n//2-1]+a[n//2])/2
  delta=rv[(row['barcode'],m,'data')]-med;assert math.isclose(med,float(row['reference_median_CLR']),abs_tol=1e-12,rel_tol=0) and math.isclose(delta,float(row['delta_CLR']),abs_tol=1e-12,rel_tol=0)
  spot.append({'cell':c,'marker':m,'view':v,'n':n,'median':med,'delta':delta,'passed':True})
 # Figure point and matrix bindings use unmodified CLR values, no omitted target points.
 points=read('tables/figure02_point_trace.csv');assert len(points)==1960*4
 assert all(float(r['original_CLR'])==rv[(r['barcode'],r['marker'],'data')] for r in points)
 assert len([r for r in points if r['cell_label']!='BACKGROUND'])==32
 matrix=read('tables/figure01_CLR_matrix.csv');assert len(matrix)==8
 assert all(float(x[m])==rv[(byid[x['cell_label']]['barcode'],m,'data')] for x in matrix for m in x if m not in ['cell_label','source_unit'])
 text={
 'C03':('参照或单位依赖','PDCD1、CD45RO及SLAMF6相对N略高或更高，但相对M/A与同群中位数更低；没有一致增强的checkpoint-memory组合。KLRD1及NCAM1有现成观测，KLRD1高于这些参照中位数，仅提示保留谱系边界解释，不能据此重注释NK。','PDCD1 CD45RO SLAMF6 KLRD1 NCAM1'),
 'C04':('参照或单位依赖','CD45RA、CD27/CD28保留，CD45RO低于M/A及同群背景，普通naive/memory共有解释仍强。TNFRSF9及SLAMF6高于各视图中位数属于有限activation/checkpoint背景，但PDCD1低于M/A与同群，不能合成为特异Tpex表型。','CD45RA CD45RO CD27 CD28 TNFRSF9 SLAMF6 PDCD1'),
 'C06':('普通状态共有而不能区分','CD45RO高于四视图中位数；PDCD1高于N但低于M/A及同群，SLAMF6对同群差很小。组合与现有memory/activation背景共有，无法提供独立身份区分；CCR7/SELL的观测零不能作为排除身份依据。','CD45RO PDCD1 SLAMF6 CCR7 SELL'),
 'C08':('有限表型支持','TIGIT与TNFRSF9较各视图中位数更高，提供有限checkpoint/activation相关表型背景；PDCD1低于M/A和同群中位数，CD45RO低于A和同群。CD45RA和CD27/28并存，仍有普通memory/activation竞争解释；该有限支持不是Tpex特异性或身份认证。','TIGIT TNFRSF9 PDCD1 CD45RO CD45RA CD27 CD28'),
 'C09':('参照或单位依赖','CD45RO高于N/M/A中位数但略低于同群，PDCD1只相对N更高，SLAMF6对M/A差接近零且对同群更低。没有跨参照一致的额外组合，不能将普通memory共有读出解释为身份确证。','CD45RO PDCD1 SLAMF6 IL7R'),
 'C10':('参照或单位依赖','N只有1个参照，所有N结论是CASE_REFERENCE。TIGIT高于各视图中位数，LAG3相对M/A/同群更高而对单个N略低；PDCD1低于M/A/同群且SLAMF6低于四视图。这些并不形成一致前体蛋白组合。','TIGIT LAG3 PDCD1 SLAMF6 CD45RO'),
 'C14':('有限表型支持','CD45RO与PDCD1均高于四视图中位数，为同unit memory/checkpoint组合提供有限描述支持；但SLAMF6低于四视图，IL7R/CD28也低于主要背景，其他checkpoint观测零不能解释为绝对阴性。它与C03/C06/C09同在sample43，不是额外独立单位，不能据此升级Tpex。','CD45RO PDCD1 SLAMF6 IL7R CD28'),
 'C15':('普通状态共有而不能区分','CD45RO、SLAMF6及LAG3高于四视图中位数，但PDCD1低于全部视图；CD45RA观测零，memory相关共有解释仍可成立。不同蛋白方向不连贯，不能从零参照中位数上的正差判定特异激活或Tpex。','CD45RO SLAMF6 LAG3 PDCD1 CD45RA')}
 notes=[];views=['N','M','A','SAME_FROZEN_CLUSTER']
 for c in sorted(byid):
  grade,narrative,markers=text[c];evidence=[]
  for m in markers.split():
   r=d[(c,m,'N')];evidence.append(m+' CLR='+f'{float(r["cell_CLR"]):.3f}'+'; delta(N/M/A/S)='+ '/'.join(f'{float(d[(c,m,v)]["delta_CLR"]):+.3f}' for v in views))
  notes.append(dict(cell_label=c,barcode=byid[c]['barcode'],source_unit=byid[c]['source_unit'],frozen_cluster=byid[c]['cluster'],descriptive_grade=grade,narrative_zh=narrative,evidence_values=' | '.join(evidence),table_key_basis='cell_marker_view_deltas.csv: cell_label+marker+view',identity_ceiling='REFERENCE_DEPENDENT_WORKING_LABEL_ONLY; NOT_CONFIRMED_TPEX'))
 write('tables/cell_combination_interpretation.csv',notes)
 overall=read('tables/equal_unit_summary.csv')
 selected=[r for r in overall if r['marker'] in ['PDCD1','SLAMF6','CD45RO','CCR7']]
 report=['# HUMAN-REFERENCE18-ADT-DESCRIBE-01 执行证据','', 'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW','', '## 结果与范围','', '现成八细胞×19蛋白×四视图的608条CLR描述差已完成。参照为同source单位1952个唯一neither背景，排除全部18工作标签及原127/473；没有重匹配或蛋白筛参照。所有608条可评价，C10对N的19条标为CASE_REFERENCE（n=1）。', '五个working units并非已确认donor；sample43四细胞先在unit内取delta中位数，再作五unit等权描述。观察对象由技术覆盖选出，不代表全部18，也不构成新candidate。','', '## 八细胞逐个组合解释','', '以下S表示SAME_FROZEN_CLUSTER；差值均为原CLR减相应同单位参照中位数。数字保留三位仅供阅读，完整精度、有效n及精确barcode见表。结论等级仅为规定描述上限，不是身份gate。','']
 for row in notes:report+=['### '+row['cell_label']+' / '+row['source_unit']+' / cluster'+row['frozen_cluster'],'',row['descriptive_grade']+'。'+row['narrative_zh'],'',row['evidence_values'],'']
 report+=['## 五单位等权描述（不做推断）','','PDCD1相对N在4个unit的unit-median delta为正、1个为负；相对M及A均为0正/5负。sample43的C14虽有较高PDCD1，其余同单位目标并非同向增强。不能以N对照下较高PDCD1作为排除普通activation/memory的证明。','', '| marker | view | unit n | median(unit delta) | min | max | 正/负/零单位 |','|---|---|---:|---:|---:|---:|---|']
 for r in selected:report.append(f'| {r["marker"]} | {r["view"]} | {r["unit_n"]} | {float(r["median_of_unit_medians"]):+.3f} | {float(r["min"]):+.3f} | {float(r["max"]):+.3f} | {r["positive_units"]}/{r["negative_units"]}/{r["zero_units"]} |')
 # Check narrated direction claim exactly, not inferred from cell counts.
 pd={r['view']:r for r in overall if r['marker']=='PDCD1'};assert pd['N']['positive_units']=='4' and pd['N']['negative_units']=='1' and all(pd[v]['positive_units']=='0' and pd[v]['negative_units']=='5' for v in ['M','A'])
 report+=['','## 限制及真实技术上下文','', 'N=旧naive/Tcm代理，M=旧GZMK/transition代理，A=旧activation/stress/unresolved代理；M/A交叠，不是多个独立验证。原背景出自旧candidate专用查询，存在选择偏倚，不代表source全CD8随机样本。所有19项和四视图已完整输出，没有只保留有利蛋白。','counts_context.csv保留152条目标原counts；existing_values_trace.csv共74480条原目标及背景双层值，可按barcode+marker+layer与source_csv_row追到上游。counts不生成第二套效应。19项里观测0不等于抗体阴性，微小非零差不意味着生物学意义。','当前data层是对象记录CLR margin2，不是原论文描述的dsb；本输入没有背景校准回执，不能报告阳性率或排除身份。TCF1/TCF7/TOX不在本面板；仅这些蛋白无法证实抗原经历、自我更新、分化功能或特异Tpex身份。','本轮没有C18补读或260新feature，未修改Human16323/11/127/473或18参考标签，未开展疾病、Mouse/C1。两张图只展示原CLR和固定四项同unit背景，非zscore/排名/概率。','', '## 执行与QC','', '主进程PID28944实际exit0，工具回执fb777f，4.4492526秒；OS记录进程PeakWorkingSetSize=343212032 bytes，低于2GiB预算。单进程内部1线程，无子进程/RDS/SSH。预检先完成偶/奇median、n1、空参照NA、交叠不倍增及PNG导出，再读实际科学值。', '19冻结输入hash/bytes pre/post及封包再次一致；authorization freeze和主脚本hash亦核对。608条numpy median独立数值核对通过，另8组原值spotcheck覆盖每个目标及C10 n1。图01每个值和图02所有7840个点均与原CLR逐值一致，32个目标点完整；没有下采样或按值排序。','已实际看图两张PNG，轴、单位分母、八细胞标记及图注清楚。图01连续数值附在格内，图02样本内多目标用不同形状+直接ID，避免只靠颜色。未制作PDF或正式色觉模拟，不声称通过未执行检查。','最终科学解释交统筹者验收；有限表型支持不等于Tpex身份通过。','', '## 交付索引','', 'tables/cell_marker_view_deltas.csv为608条主结果；comparison_reference_trace.csv为32个参照集合；existing_values_trace.csv为原值及原文件行号；role_overlap.csv/background_cluster_composition.csv描述旧角色与构成；unit_descriptive_deltas.csv/equal_unit_summary.csv为unit嵌套摘要；cell_combination_interpretation.csv为逐细胞解释。','figures/01_eight_cell_CLR.png及02_same_unit_background.png为正式两图；logs保存输入/预检/实际退出/资源/QC；output_manifest.json列全部文件与hash。','', '建议下一步指令：请统筹者验收本受限描述性蛋白证据包；不升级身份、不自动补读或进入其他分析。']
 (R/'executor_evidence_report_zh.md').write_text('\n'.join(report),encoding='utf-8')
 dump('logs/actual_worker_exit.json',{'pid':28944,'exit_code':0,'tool_chunk':'fb777f','wall_time_seconds':4.4492526,'captured_combined_output':'PREFLIGHT_PASS\nNUMERIC_COMPLETE_608\nWORKER_COMPLETE_PENDING_VISUAL_NARRATIVE\n','stderr':'No error in tool-captured combined output; not separately redirected','RDS_reads':0,'SSH_calls':0})
 dump('logs/final_QC.json',{'status':'PASS_FOR_EXECUTOR_DELIVERY','all19_frozen_inputs_unchanged':True,'authorization_and_main_script_hash_unchanged':True,'target_n':8,'reference_n':1952,'deltas':608,'comparison_reference_sets':32,'case_reference_rows':19,'NA_delta_rows':0,'raw_value_rows':74480,'spotchecks':spot,'figure2_points_checked':len(points),'figure2_target_points':32,'memberships_unchanged':True,'notes':'Checks are engineering/descriptive consistency, not biological replication or identity gates'})
 dump('figures/visual_QA.json',{'status':'PASS','format_actually_viewed':'PNG','figures':[{'path':'01_eight_cell_CLR.png','sha256':sha(R/'figures/01_eight_cell_CLR.png'),'scope':'8x19 raw CLR, source units/cluster labels, all numeric annotations and nesting visible'},{'path':'02_same_unit_background.png','sha256':sha(R/'figures/02_same_unit_background.png'),'scope':'4 markers x5units, 32 target points, fixed per-marker scales, n and IDs visible'}],'redundant_encodings':'Numeric heatmap cells; target shape and direct ID in scatter','limitations':'No PDF export or formal color-vision simulation; no claim of either'})
 dump('final_phase_status.json',{'status':'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW','science_completed_for_authorized_descriptive_scope':True,'actual_worker_exit':0,'source_RDS_reads':0,'SSH':0,'new_extraction':0,'identity_upgraded':False,'STATUS_modified':False,'next_stage_authorized':False,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
 files=[{'path':p.relative_to(R).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(R.rglob('*')) if p.is_file()]
 required=[dict(required_artifact=x['path'],path=x['path'],sha256=x['sha256'],validation_basis='logs/final_QC.json; figures/visual_QA.json; actual_worker_exit; frozen input pre/post') for x in files if not x['path'].endswith('toy_export.png')]
 dump('required_artifact_manifest.json',required)
 files.append({'path':'required_artifact_manifest.json','bytes':(R/'required_artifact_manifest.json').stat().st_size,'sha256':sha(R/'required_artifact_manifest.json')})
 scripts=[Path(pre['script_path']),Path(__file__).resolve()]
 dump('output_manifest.json',{'files':files,'scripts':[dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size) for p in scripts],'self_excluded':True})
 print(json.dumps({'files':len(files),'required_artifacts':len(required),'manifest_sha256':sha(R/'output_manifest.json'),'report_sha256':sha(R/'executor_evidence_report_zh.md'),'status':'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW'}))
