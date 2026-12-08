"""Local query lock and transport-HOLD evidence only. Never connects or reads RDS."""
from pathlib import Path
import csv, json, hashlib, datetime, os
from collections import Counter

ROOT=Path(__file__).resolve().parents[2]
os.chdir(ROOT)
OUT=Path('results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01')
REPORT=Path('reports/HUMAN-ADT-EXACT127-INPUT-01_executor_evidence_v1.md')
FREEZE=Path('results/tables/HUMAN-ADT-EXACT127-INPUT-01_task_freeze_v1.json')
ROLE=Path('results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reference_role_repaired.csv')
PAIR=Path('results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/frozen_matching_trace.csv')
QC=[]
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def check(ok,name):
    QC.append(dict(check=name,passed=bool(ok)))
    if not ok: raise RuntimeError(name)
def fp(p):
    p=Path(p);assert p.suffix.lower()!='.rds'
    return dict(path=p.as_posix(),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:
        rr=csv.DictReader(f);rows=list(rr)
        assert rr.fieldnames and len(set(rr.fieldnames))==len(rr.fieldnames)
        assert all(None not in r and None not in r.values() for r in rows)
        return rr.fieldnames,rows
def unique(rows):
    z={r['barcode']:r for r in rows};check(len(z)==len(rows) and all(z),'unique nonempty barcodes');return z
def boolean(s):
    if s=='TRUE':return True
    if s=='FALSE':return False
    if s in ('','NA'):return None
    raise ValueError('invalid boolean')
def flag(x):return 'TRUE' if x else 'FALSE'
def save(path,rows,fields=None):
    with (OUT/path).open('x',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
def js(path,x):
    with (OUT/path).open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def main():
    check(not OUT.exists() and not REPORT.exists(),'exclusive new local output')
    check(fp(FREEZE)['sha256']=='bfd284011edf9afcf55a372230dd3362fff80dc6d9586b03cdd60db62b55b675','freeze hash')
    freeze=json.loads(FREEZE.read_text(encoding='utf-8-sig'))
    pre=[]
    for a in freeze['inputs']:
        x=fp(a['path']);check(a==x,'input '+a['path']);pre.append(x)
    check(len(pre)==38,'38 frozen inputs')
    for name in ['inputs','tables','logs']:(OUT/name).mkdir(parents=True,exist_ok=False)
    js('inputs/input_pre.json',pre);js('inputs/task_freeze_binding.json',fp(FREEZE))
    rh,rows=read(ROLE);r=unique(rows);ph,pairs=read(PAIR);p=unique(pairs)
    target=unique(read('results/tables/atlas_CD8_target01_cell_proposed_status.csv')[1])
    check(len(r)==16323 and set(r)==set(target),'16323 role target closure')
    candidate={b for b,x in r.items() if boolean(x['candidate_full127']) is True}
    supporting={b for b,x in r.items() if boolean(x['supporting473']) is True}
    primary={b for b,x in r.items() if boolean(x['primary']) is True}
    check(candidate=={b for b,x in target.items() if x['proposed_status']=='target_compatible_provisional_candidate'},'candidate exact target equality')
    check(supporting=={b for b,x in target.items() if x['proposed_status']=='dataset_dominant_unresolved'},'supporting exact target equality')
    check(len(candidate)==127 and len(supporting)==473 and len(primary)==126 and primary<=candidate and not candidate&supporting,'127/473/126 boundaries')
    check(candidate-primary=={'atlas_GSE314596_GTCATTTTCATTACTC-1_2'},'unique unmatched retained')
    check(len(p)==630 and not set(p)&(candidate|supporting),'630 reference no candidate/supporting')
    for b,x in p.items():
        cb=x['pairing_candidate_barcode'];check(cb in primary and b in r,'pair endpoints')
        check(all(x[k]==r[b][k]==r[cb][k] for k in ['dataset','unit_id','cluster']),'pair same dataset unit cluster')
    check(len({r[b]['stratum_id'] for b in primary})==60,'60 strata')
    sets={n:{b for b,x in r.items() if boolean(x['eligible']) is True and boolean(x[n]) is True} for n in ['N','M','A']}
    for n,count in [('N',500),('M',2343),('A',8284)]:
        check(len(sets[n])==count and not sets[n]&(candidate|supporting),'fixed '+n+' reference')
    check(len(sets['M']&sets['A'])==74,'74 M A overlap')
    union=candidate|set(p)|sets['N']|sets['M']|sets['A']
    check(len(union)==11265,'11265 query union')
    expected={'GSE314596':8735,'GSE198750':2067,'GSE184073':215,'GSE131778':218,'GSE317680':30}
    check(dict(Counter(r[b]['dataset'] for b in union))==expected,'five dataset query counts')
    query=[];prefix='atlas_GSE314596_'
    for b in sorted(union):
        x=r[b];is_source=x['dataset']=='GSE314596'
        if is_source:check(b.startswith(prefix),'single prefix source route')
        z={k:x[k] for k in ['barcode','dataset','unit_id','unit_level','sample_batch','cluster','stratum_id']}
        z.update(candidate_full127=flag(b in candidate),primary126=flag(b in primary),unmatched1=flag(b in candidate-primary),fixed_reference630=flag(b in p),reference_N=flag(b in sets['N']),reference_M=flag(b in sets['M']),reference_A=flag(b in sets['A']),eligible_raw=x['eligible'],N_raw=x['N'],M_raw=x['M'],A_raw=x['A'],pairing_candidate_barcode=p[b]['pairing_candidate_barcode'] if b in p else 'NA',source_query_barcode=b[len(prefix):] if is_source else 'NA',route_status='AUTHORIZED_EXACT_PREFIX_ROUTE_NOT_LIVE_VERIFIED' if is_source else 'NO_ADT_ROUTE_IN_AUTHORIZED_SOURCE',mapping_status='NOT_EVALUATED_TRANSPORT_HOLD' if is_source else 'NO_ADT_ROUTE_IN_AUTHORIZED_SOURCE')
        query.append(z)
    keys=[x['source_query_barcode'] for x in query if x['dataset']=='GSE314596']
    check(len(keys)==len(set(keys))==8735,'source transformation one to one')
    save('tables/query_membership_prelock.csv',query)
    save('tables/frozen_pair_trace_prelock.csv',pairs,ph)
    groups=[]
    for ds in sorted(expected):
        for name,ss in [('query_union',union),('candidate127',candidate),('primary126',primary),('unmatched1',candidate-primary),('fixed_reference630',set(p))]+list(sets.items()):
            cell={b for b in ss if r[b]['dataset']==ds}
            groups.append(dict(dataset=ds,population=name,n_query=len(cell),working_units=len({r[b]['unit_id'] for b in cell}),exact_source_hits='NA',protein_values_available='NA',status='NOT_EVALUATED_TRANSPORT_HOLD' if ds=='GSE314596' else 'NO_ADT_ROUTE_IN_AUTHORIZED_SOURCE'))
    save('tables/query_population_counts.csv',groups)
    js('logs/transport_attempt01_receipt.json',dict(recorded_at=now(),evidence_origin='actual exec_command tool output chunk 0192f8; captured after attempt, not a reconstructed server receipt',attempts=1,client='OpenSSH ssh',target='t130627@biotrainee.cn',port=8061,options=['BatchMode=yes','ConnectTimeout=12','ConnectionAttempts=1','StrictHostKeyChecking=yes','UpdateHostKeys=no'],requested_remote_actions=['hostname/date/uptime/free','check output absence and process list','stat/md5sum/sha256sum unique authorized RDS'],exit_code=1,stdout='',stderr='Connection closed by 180.157.101.184 port 8061\n',wall_time_seconds=0.2068351,remote_command_receipt=False,remote_state='UNKNOWN',RDS_read_started=False,extraction_started=False,retries=0))
    save('tables/source_object_integrity.csv',[dict(path=freeze['authorized_RDS']['path'],historical_expected_bytes=619846545,historical_expected_md5='c50a5dab489cba5480310782128843c5',current_bytes='NA',current_mtime='NA',current_md5='NA',current_sha256='NA',current_post_sha256='NA',status='NOT_VERIFIED_TRANSPORT_HOLD',source_absence_claim=False)])
    pending=['source_cell_inventory','exact_cell_crosswalk','panel_and_layer_inventory','protein_counts_long','protein_data_long','normalization_and_QC_provenance','coverage_by_population_unit_marker','comparison_availability','source_live_pre_post','protein_value_probes']
    save('tables/delivery_status.csv',[dict(requirement=n,status='NOT_EXECUTED_TRANSPORT_HOLD',reason='No remote execution receipt; not a valid scientific NA result or source absence') for n in pending])
    post=[]
    for a in pre:
        x=fp(a['path']);check(x==a,'post '+a['path']);post.append(dict(path=a['path'],pre_bytes=a['bytes'],post_bytes=x['bytes'],pre_sha256=a['sha256'],post_sha256=x['sha256'],unchanged=x==a))
    save('tables/input_pre_post.csv',post);save('tables/technical_QC.csv',QC)
    js('logs/sealed_execution_log.json',dict(status='HOLD / INPUT_UNAVAILABLE',reason='SSH_TRANSPORT_CLOSED_REMOTE_STATE_UNKNOWN',recorded_at=now(),local_pid=os.getpid(),local_workers=1,remote_RDS_readers_started=0,RDS_reads=0,protein_extractions=0,protein_comparisons=0,SSH_attempts=1,frozen_inputs_unchanged=38,query_locked=11265,query_source_route=8735,STATUS_modified=False,scientific_gate='NOT_EVALUATED'))
    report='''# HUMAN-ADT-EXACT127-INPUT-01 — Executor transport HOLD

## Execution status

`HOLD / INPUT_UNAVAILABLE`。具体为SSH传输接入关闭，`REMOTE_STATE_UNKNOWN`，不是RDS不存在或科学FAIL。任务未完成。

## Inputs / what was done

完整读取13892bytes冻结任务书（SHA256 0f47efce2a92d8b3967fb8d7f611bdccf8c79617ce762ef443cca6945efb87fb）及9508bytes freeze（bfd284011edf9afcf55a372230dd3362fff80dc6d9586b03cdd60db62b55b675）。38项输入bytes/SHA256执行前后完全一致，STATUS及全部旧结果只读。

首次检查本地无Python/R/SSH相关进程，新输出目录不存在。复用既有t130627@biotrainee.cn:8061入口，仅发起一次只读远端预检。实际返回exit1、stdout空、stderr为Connection closed by 180.157.101.184 port 8061；没有远端命令回执，不能确认hostname、进程、负载、目录或RDS当前size/hash。保存原tool响应及读取目的，不将历史619846545bytes/MD5冒充本次live结果。没有盲重连、stage、launch或readRDS。

## Key results / QC

完成本地query预锁11265条唯一barcode：candidate127、固定B1 reference630、N500/M2343/A8284，M∩A74。保留多角色，不将角色相加为独立细胞。GSE3145968735、GSE1987502067、GSE184073215、GSE131778218、GSE31768030。8735条只去除一个开头atlas_GSE314596_且完整保留后缀，变换一对一；尚未验证source命中，不能写NOT_MAPPED或蛋白阴性。

16323/127/473/126/1/630/60及11cluster冻结基础未改；所有参照均排除127/473，原每条pair同dataset/unit/cluster核对。唯一unmatched atlas_GSE314596_GTCATTTTCATTACTC-1_2保留在query，未加入primary。所有未知N/M/A字段以raw列原样保留，query角色仅依据eligible与TRUE的冻结规则。

数据质量技能用于粒度、键唯一性和未知/未评价语义；采用冻结CSV与脚本合同，没有引入新方法。其余cohort明确NO_ADT_ROUTE_IN_AUTHORIZED_SOURCE，而非实测阴性。

## 未完成 / problems found

唯一源当前身份、源cell/层/feature/单位一致性、精确127/630命中数、19marker counts/data、真实零与缺层、normalization出处、same-unit实际覆盖及有限比较方案均NOT_EXECUTED。不能用旧121/600技术汇总代替本次实际映射。无新蛋白值、图、比较、归一化、评分、匹配或身份判断；不读取其他RDS补齐。

## Outputs

统一根目录results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/。
tables/query_membership_prelock.csv、frozen_pair_trace_prelock.csv、query_population_counts.csv、source_object_integrity.csv（live栏NA）、delivery_status.csv、input_pre_post.csv、technical_QC.csv；inputs/input_pre.json与task_freeze_binding.json；logs/transport_attempt01_receipt.json、sealed_execution_log.json、output_manifest.json。
脚本scripts/atlas/HUMAN_ADT_EXACT127_INPUT_01_local_preflight_v1.py仅本地预锁与阻断封存，不包含SSH或RDS入口。完整产物bytes/hash由manifest绑定，不自引用；此包仅HOLD evidence，不是完整ADT输入包。

## Changes from plan / needs Controller decision

未修改科学规则或范围。因真实传输阻断停止远端步骤，保留本地预锁；没有将连接关闭解释为服务器无RDS。需统筹者确认接入恢复窗口和保存当前run01的续行许可。无需重选查询、改变marker或扩来源。

建议下一步指令：请统筹者核实SSH接入窗口并明确保留run01的续行方式，恢复后先核唯一源live版本，再按原任务提取；不重定义query或扩大分析。
'''
    with REPORT.open('x',encoding='utf-8') as f:f.write(report)
    files=[fp(p) for p in sorted(OUT.rglob('*')) if p.is_file()]+[fp(Path(__file__).relative_to(ROOT)),fp(REPORT)]
    check(len(files)==len({x['path'] for x in files}),'manifest unique required artifacts')
    js('logs/output_manifest.json',dict(task=freeze['task_id'],package_type='TRANSPORT_HOLD_LOCAL_QUERY_PRELOCK_ONLY',scientific_extraction_complete=False,required_artifacts=files,manifest_self_reference=False))
    assert all(fp(a['path'])==a for a in files)
    print('HOLD preserved. 11265 query keys; 38 inputs unchanged;',len(files),'manifest artifacts.')
if __name__=='__main__':main()
