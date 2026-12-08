"""Seal the actual blocked state. Local documentation only; no network or analysis."""
from pathlib import Path
import json,hashlib,shutil,datetime,html
import pandas as pd
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,x):(W/p).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def md(p,s):(W/p).write_text(s,encoding='utf-8')
stamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
attempt=json.loads((W/'recovery01_prepare/attempt1.json').read_text())
assert attempt['exit_code']==255 and attempt['stage']=='DNS_OR_TRANSPORT'
assert not (W/'adt/FIVE_ADT_EXACT_UNION.csv').exists() and not (W/'receipts/REMOTE_LAUNCH.json').exists()
protected=json.loads((W/'inputs/PROTECTED_HASHES.json').read_text())
checks=[dict(path=p,expected_sha256=h,observed_sha256=sha(R/p),unchanged=sha(R/p)==h) for p,h in protected.items()]
assert all(x['unchanged'] for x in checks)
pd.DataFrame(checks).to_csv(W/'receipts/PROTECTED_HASH_CHECK.csv',index=False,encoding='utf-8-sig')
sources=pd.concat([pd.read_csv(W/'inputs/SOURCE_MANIFEST.csv'),pd.read_csv(W/'tables/LOCAL_RNA_SOURCE_MANIFEST.csv')],ignore_index=True)
extra=['results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/code/fullbackground_validation01.R','results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/code/protein_background01_analysis.R']
sources=pd.concat([sources,pd.DataFrame([dict(path=p,bytes=(R/p).stat().st_size,sha256=sha(R/p)) for p in extra])],ignore_index=True).drop_duplicates('path')
assert all(sha(R/x.path)==x.sha256 for x in sources.itertuples())
sources.to_csv(W/'inputs/FINAL_READ_SOURCE_MANIFEST.csv',index=False,encoding='utf-8-sig')
for n in ['five_adt01_remote.py','five_adt01_recovery01.py','five_adt01_local_rna.py','five_adt01_describe.py','five_adt01_blocked_handoff.py']:
    shutil.copyfile(R/'scripts'/n,W/'code'/n)
pd.DataFrame([
 dict(component='export',source='results/HUMAN_CD8_STATE_DEPTH_01_v1/code/state_depth01_fas_export.R',adaptation='one FAS.1 target -> fixed five-column long export; all 270 denominator retained; source and identity checks unchanged',execution='NOT EXECUTED'),
 dict(component='descriptive summary',source='results/HUMAN_CD8_STATE_DEPTH_01_v1/code/state_depth01_finalize.py patient-arm/paired/background blocks',adaptation='group by ADT_feature; same linear quantile/median AB-CU; explicit missing/valid counts, raw and CLR summaries',execution='SYNTHETIC ONLY'),
 dict(component='plots',source='same local CD95 paired plotting pattern',adaptation='five separate four-panel PNG/PDF; patient paired and delta axes; no tests',execution='SYNTHETIC ONE-PROTEIN INTERFACE ONLY'),
 dict(component='RNA comparison',source='existing matching fullbackground and TR_Tcm tables',adaptation='select seven RNA correspondences for five ADT panels; retain original effect/P/q/delta and scopes; missing CD38 explicitly NA',execution='LOCAL REUSE COMPLETE'),
 dict(component='transport',source='scripts/five_adt01_remote.py and frozen SSH options from scripts/atlas/HUMAN_GSE253903_feasibility_transport.py',adaptation='explicit recovery authorization; single attempt, separate log/stop file; no network/security setting changes',execution='ONE ATTEMPT DNS FAILED')
]).to_csv(W/'tables/METHOD_REUSE_AND_CHANGES.csv',index=False,encoding='utf-8-sig')
report=f'''# 五蛋白任务：连接阻断，局部准备完成

状态：**PARTIAL_BLOCKED_NOT_COMPLETE**。本次用户明确要求“让他继续再试一遍”；本机工具恢复连接不等于服务器域名已经可解析。

本次仅尝试一次，目标 `t130627@biotrainee.cn:8061`，开始 {attempt['start']}，结束 {attempt['end']}。SSH退出码255；错误 `Could not resolve hostname biotrainee.cn`。失败阶段为DNS解析，未建立TCP/SSH会话，未发送远端命令，未启动远端预检或五蛋白导出。不是权限审核拒绝，也没有未知的远端运行结果。

上轮两次尝试同在DNS阶段失败，均无远端执行；本次核对本地日志及无launch/COMPLETE回执后重试。没有修改DNS、代理、证书、网络、安全设置或使用替代IP。现已停止所有连接和传输尝试。旧STOP和原始stdout/stderr完整保留，本次另存RECOVERY01_CONNECTION_STOP.json。

## 已验证

- 冻结1745条成员记录、1697唯一细胞、48个跨背景交集；RNA P16为16患者AB903/CU399，TR_Tcm为8患者AB98/CU345。逐细胞键、患者、arm与既有RNA名单一致；48个患者×arm计数核对通过。
- 五蛋白导出适配代码已准备：HLA-DR、HLA-A.B.C、CD74.1、CD38.1、CD69.1；原270非同型抗体分母，CLR=log1p(raw/exp(mean(log1p(raw270))))，沿用原CD95代码。未运行真实导出。
- 本地描述代码合成测试通过：已知差值、type7 IQR、零值、缺失值不填零、无效配对保留及重复键拒绝。仅合成示例PNG/PDF；PNG已实际查看。真实图表未生成，真实图件视觉验收尚未发生。
- 仅复用现成RNA：14个对应效应位置中12个有原输出；168个患者差值位置中144个有原值。缺失24个位置全为CD38在两个背景的既有输出缺失，不等同“不表达”。原P/q及BH范围照录，无新检验。
- {len(protected)}个受保护旧结果文件SHA全部不变；{len(sources)}个实际读取来源SHA复核通过。无新包安装，无新门控、检验、模型、评分、队列、上传、邮件或模型设置变化。

## 待验证

服务器实际环境的包加载与合成预检尚未执行；真实五蛋白导出、原始ADT源SHA前后比对、raw/CLR数值、120个患者×蛋白配对、10个背景×蛋白汇总及五套PNG/PDF均待完成。没有任何真实五蛋白方向或显著性结论。

## 续行计划与停止条件

需用户先检查电脑网络、DNS或服务器域名可达性，并明确授权恢复。不得直接重新运行旧两次预算脚本或循环重试。恢复后先查同一远端目录的既有状态；确认未启动后完成独立合成环境预检，再导出唯一1697细胞×5蛋白，核验源SHA、身份和270分母；仅在回执与退出码通过后运行描述脚本，核查五PNG/PDF并完成报告。既有授权的科学范围不变。任何连接再次失败按新授权预算停下；输入身份/源SHA冲突立即停止。

RNA比较只回答同一细胞范围的跨模态描述是否相容。HLA-DR/DRB1及pan-HLA-I/HLA-A/B/C不是一对一，HLA-A/B/C分别呈现；表面CD74不等于总胞内CD74或功能性抗原呈递。低Hallmark不能推出低IFNγ产生或因果抑制；两个背景不是独立外验。当前不推断功能。
'''
md('reports/EXECUTION_STATUS.md',report)
md('README.md','''# HUMAN-CD8-FIVE-ADT-DESCRIPTIVE-01

PARTIAL_BLOCKED_NOT_COMPLETE。入口：[执行与阻断记录](reports/EXECUTION_STATUS.md)。

已完成本地冻结名单/RNA对应核查及合成脚本测试；服务器DNS失败，真实ADT导出、汇总、五研究图未执行。

脚本位于项目scripts/，code/保存本次快照。运行以项目根目录中的scripts为入口；code副本仅供溯源，不直接从副本启动。

- `python scripts/five_adt01_local_rna.py`：仅本地既有结果选择及身份核验。
- `python scripts/five_adt01_describe.py synthetic`：仅合成测试，输出在receipts/SYNTHETIC_FIGURES。
- `python scripts/five_adt01_describe.py run`：当前必因缺少成功导出回执阻断；仅成功导出并验证后使用。
- 服务器连接：本次一次恢复预算已耗尽，不得自行再运行任何transport入口。

方法源自本项目已运行的CD95实现；最小差异见tables/METHOD_REUSE_AND_CHANGES.csv及code/EXPORT_MINIMAL_CHANGES.patch。没有声称直接运行任何新论文作者代码。

表格：INCLUSION_CHECK、RNA_EXISTING_MATCHED_EFFECTS、RNA_EXISTING_MATCHED_PATIENT_DELTAS。患者RNA差值沿用TMM log2CPM prior.count=2，不能当作ADT中位CLR差值。

引文状态：父任务先前提供的Fernandez2019/Traeuble2025用于背景方法说明；本次不新增文献结论。“CD74 2024”精确书目信息尚待父任务补充，不伪造引用，不阻碍当前纯描述代码准备。
''')
links=[('执行状态与确切错误','reports/EXECUTION_STATUS.md'),('方法复用与改动','tables/METHOD_REUSE_AND_CHANGES.csv'),('冻结纳入核验','tables/INCLUSION_CHECK.csv'),('既有RNA效应','tables/RNA_EXISTING_MATCHED_EFFECTS.csv'),('既有RNA患者差值','tables/RNA_EXISTING_MATCHED_PATIENT_DELTAS.csv'),('本次SSH原始错误','recovery01_prepare/attempt1.stderr'),('本次连接日志','recovery01_prepare/attempt1.json'),('合成测试回执','receipts/SUMMARY_SYNTHETIC_TEST.json'),('旧结果哈希复核','receipts/PROTECTED_HASH_CHECK.csv'),('README','README.md')]
md('INDEX.html','<!doctype html><html lang="zh"><meta charset="utf-8"><title>五蛋白任务：DNS阻断</title><style>body{max-width:920px;margin:48px auto;font:17px/1.7 sans-serif;color:#223}h1{font-size:28px}.status{padding:16px;background:#fff0dc}li{margin:8px}</style><h1>GSE314596 五蛋白描述性任务</h1><p class="status">PARTIAL_BLOCKED_NOT_COMPLETE：用户授权的一次重试仍在DNS阶段失败。远端预检、ADT导出、真实汇总和研究图均未执行。</p><p>本地已核对1745成员 / 1697唯一细胞 / 48交集；整理既有RNA对应与合成测试。旧236文件SHA不变。</p><ul>'+''.join(f'<li><a href="{html.escape(p)}">{html.escape(t)}</a></li>' for t,p in links)+'</ul><p>需要用户检查服务器域名解析并明确授权恢复。当前没有真实五蛋白结果；合成图不是研究证据。</p></html>')
for _,p in links:assert (W/p).is_file()
rec=dict(status='PARTIAL_BLOCKED_NOT_COMPLETE',time=stamp,local_preflight='PASS',remote_preflight='NOT_EXECUTED',real_ADT_export='NOT_EXECUTED',real_ADT_description='NOT_EXECUTED',real_figures='NOT_GENERATED',new_RNA_analysis=False,recovery_attempts=1,remote_execution=False,uncertain_outcome=False,blocked_action='SSH staging and independent preflight',target=attempt['target'],reason='DNS: Could not resolve hostname biotrainee.cn',exit_code=255,protected_unchanged=len(protected),read_sources_unchanged=len(sources),required_next_action='User checks network/DNS/server and explicitly authorizes recovery; no automatic retries')
put('receipts/PARTIAL_DELIVERY_STATUS.json',rec)
note='''## 当前阻断：2026-10-19 五蛋白描述任务恢复一次仍DNS失败

用户明确授权再试一次后，仅重试t130627@biotrainee.cn:8061一次，23:45:39 UTC返回Could not resolve hostname，exit255；未建立会话、远端预检/导出均未执行，无不确定运行。停止连接，需用户检查网络/DNS/服务器并明确授权恢复；未修改网络/安全设置。

已验证：1745成员/1697唯一/48交集及48患者×arm与既有RNA精确匹配；12既有RNA效应/144患者差值照录，CD38缺失明确NA；本地五蛋白描述代码合成测试PASS；236受保护旧文件SHA不变。待验证：真实五ADT值、患者汇总、五PNG/PDF；计划仅原授权范围续行，无自动新分析。

[执行与阻断记录](results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1/reports/EXECUTION_STATUS.md) · [局部交付入口](results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1/INDEX.html)。PARTIAL_BLOCKED_NOT_COMPLETE。

'''
admin=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
    p=R/name;before=p.read_bytes();snap=W/'inputs'/('ADMIN_PRE_BLOCK_HANDOFF_'+name)
    assert not snap.exists(),'Already sealed; inspect instead of duplicating state entries'
    snap.write_bytes(before)
    old=before.decode('utf-8-sig');new=note+old if name=='PROJECT_CURRENT.md' else old+'\n\n'+note
    p.write_text(new,encoding='utf-8');admin.append(dict(path=name,before_sha256=hashlib.sha256(before).hexdigest(),after_sha256=sha(p),classification='Administrative status update only; science inputs unchanged',task_start_snapshot='inputs/ADMIN_BEFORE_'+name,immediate_before_snapshot=snap.relative_to(W).as_posix()))
put('receipts/ADMIN_STATUS_CHANGE.json',admin)
manifest=[dict(path=p.relative_to(W).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(W.rglob('*')) if p.is_file() and p.name!='PARTIAL_DELIVERY_MANIFEST.json']
put('PARTIAL_DELIVERY_MANIFEST.json',dict(status='PARTIAL_BLOCKED_NOT_COMPLETE',time=stamp,files=manifest))
print(json.dumps(dict(status=rec['status'],files=len(manifest),protected=len(protected),read_sources=len(sources),manifest_sha256=sha(W/'PARTIAL_DELIVERY_MANIFEST.json'))))
