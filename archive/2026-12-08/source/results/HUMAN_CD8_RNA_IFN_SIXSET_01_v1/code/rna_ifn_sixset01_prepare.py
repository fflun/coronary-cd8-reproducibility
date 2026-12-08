"""Freeze the explicitly approved within-cohort six-test execution; no inference."""
from pathlib import Path
import json,hashlib,shutil,csv,datetime,difflib
R=Path(__file__).resolve().parents[1]
P=R/'results/HUMAN_CD8_IFN_COMPOSITION_AND_SENSITIVITY_PREP_01_v1'
W=R/'results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,o):p.write_text(json.dumps(o,ensure_ascii=False,indent=2),encoding='utf-8')
assert not W.exists(),'Existing run: inspect receipts, never restart blindly'
for d in ['inputs/frozen_ranks','code/reference','tables','reports','receipts','logs']:(W/d).mkdir(parents=True,exist_ok=True)
for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copyfile(R/n,W/'inputs'/('ADMIN_BEFORE_'+n))
draft=json.loads((P/'inputs/SIX_SET_REVIEW_ONLY.json').read_text(encoding='utf-8'))
cfg=dict(draft)
cfg.update(status='REVIEWED_FOR_EXECUTION',approved=True,selected_family='WITHIN_COHORT6',new_GSEA_authorized=True)
assert cfg['parameters']==draft['parameters'] and cfg['new_DE_allowed'] is False
assert cfg['parameters']==dict(seed=25390341,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,rank='logFC descending then symbol',workers=1)
cfg['BH_planned_n_per_cohort']=6
cfg['expected_rank_n']=[853,3447,1159,6064]
cfg['scope']='four RNA cohorts auxiliary A and B only; no DE, depth/state model, protein rerun, mapping, or receptor inference'
cfg['authorized_at_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat()
put(W/'inputs/RUN_CONFIG.json',cfg)
shutil.copyfile(P/'inputs/SIX_SET_REVIEW_ONLY.json',W/'inputs/ORIGINAL_REVIEW_ONLY.json')
catalog=json.loads((P/'inputs/ANALYSIS_CATALOG.json').read_text(encoding='utf-8'))
catalog=[c for c in catalog if c['analysis_id'] in cfg['analysis_ids']]
assert [c['analysis_id'] for c in catalog]==cfg['analysis_ids']
put(W/'inputs/ANALYSIS_CATALOG.json',catalog)
shutil.copyfile(P/'tables/SOURCE_MANIFEST.csv',W/'tables/SOURCE_MANIFEST.csv')
with (P/'tables/SOURCE_MANIFEST.csv').open(encoding='utf-8-sig',newline='') as f:manifest=list(csv.DictReader(f))
known={x['path']:x['sha256_before'] for x in manifest}
for path,h in known.items():assert sha(R/path)==h,path
rankrows=[]
for c,n in zip(catalog,cfg['expected_rank_n']):
    p=R/c['rank_path'];assert sha(p)==known[c['rank_path']]
    with p.open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
    assert len(rows)==n and len({x[c['symbol_column']] for x in rows})==n
    dst=W/'inputs/frozen_ranks'/(c['analysis_id']+'.csv');shutil.copyfile(p,dst)
    rankrows.append(dict(analysis_id=c['analysis_id'],n=n,source=c['rank_path'],snapshot=dst.relative_to(W).as_posix(),sha256=sha(p)))
put(W/'inputs/RANK_HASHES.json',rankrows)
sets=json.loads((R/cfg['sets_source']).read_text(encoding='utf-8'))
assert list(map(len,sets.values()))==[200,97,73,127,24,196]
assert sha(R/cfg['sets_source'])=='fbf40df53d3d6be708a6e1a35c45cdfe6fa7e80fe16162fff5a061b48d46f9ec'
g=set(sets['gamma_full']);a=set(sets['alpha_full']);g196=set(sets['gamma_without_Cai_CD8_cytotoxic'])
assert g-g196=={'B2M','CCL5','GZMA','KLRK1'} and len(g196&a)==72 and len(g196-a)==124
shutil.copyfile(R/cfg['sets_source'],W/'inputs/FROZEN_SIX_SETS.json')
for n in ['cai_runGSEA_adapted.R','ifn_sensitivity.R','ATTRIBUTION.md']:
    shutil.copyfile(P/'code/reference'/n,W/'code/reference'/n)
orig=(P/'code/ifn_sixset_adapter_REVIEW_ONLY.R').read_text(encoding='utf-8')
adapt=orig.replace("  dir.create(destination)\n  ans<-do.call(rbind,lapply(seq_len(nrow(cat)),function(i)run_sets(ranks[[i]],sets,cat$analysis_id[i])))", """  stopifnot(identical(cfg$selected_family,'WITHIN_COHORT6'),cfg$BH_planned_n_per_cohort==6,
            identical(as.integer(lengths(ranks)),as.integer(cfg$expected_rank_n)))
  dir.create(destination)
  ans<-do.call(rbind,lapply(seq_len(nrow(cat)),function(i) {
    id<-cat$analysis_id[i]
    jsonlite::write_json(list(status='STARTED',analysis_id=id,time=as.character(Sys.time()),pid=Sys.getpid(),
      input_genes=length(ranks[[i]]),planned_sets=6,config_sha256=digest::digest(file=reviewed_config,algo='sha256')),
      file.path(destination,paste0(id,'_STARTED.json')),auto_unbox=TRUE,pretty=TRUE)
    cat('GSEA START ',id,' ',as.character(Sys.time()),'\\n',sep='');flush.console()
    d<-run_sets(ranks[[i]],sets,id)
    stopifnot(nrow(d)==6)
    write.csv(d,file.path(destination,paste0(id,'_raw_six.csv')),row.names=FALSE,na='NA')
    jsonlite::write_json(list(status='COMPLETE',analysis_id=id,time=as.character(Sys.time()),
      planned_sets=6,tested_sets=sum(d$eligible)),file.path(destination,paste0(id,'_COMPLETE.json')),auto_unbox=TRUE,pretty=TRUE)
    cat('GSEA COMPLETE ',id,'\\n',sep='');flush.console()
    d
  }))""")
assert adapt!=orig
adapt="sha_file <- function(p) { con<-file(p,'rb'); on.exit(close(con)); digest::digest(readBin(con,'raw',n=file.info(p)$size),algo='sha256',serialize=FALSE) }\n"+adapt
adapt=adapt.replace("digest::digest(file=reviewed_config,algo='sha256')","sha_file(reviewed_config)").replace("digest::digest(file=path,algo='sha256')","sha_file(path)")
(W/'code/ifn_sixset_execution_adapter.R').write_text(adapt,encoding='utf-8')
(W/'code/ADAPTER_CHANGES.patch').write_text(''.join(difflib.unified_diff(orig.splitlines(True),adapt.splitlines(True),fromfile='review_adapter',tofile='execution_adapter')),encoding='utf-8')
shutil.copyfile(P/'code/ifn_sixset_adapter_REVIEW_ONLY.R',W/'code/reference/original_review_adapter.R')
protected=dict(known)
for p in P.rglob('*'):
    if p.is_file():protected[p.relative_to(R).as_posix()]=sha(p)
put(W/'inputs/PROTECTED_HASHES.json',protected)
(W/'inputs/AUTHORIZATION.md').write_text('''# 2026-10-19 用户明确批准，经父任务转达

草案审阅通过。选择WITHIN_COHORT6：每队列6个计划集合，四个单独家族；不可检验项P/q为NA且计入n=6，不覆盖旧q。批准四队列RNA辅助问题A/B，完整排序853/3447/1159/6064；seed25390341、nperm10000、min5、max500、std、gseaParam1、logFC降序/同值按符号、SerialParam、线程1，串行执行固定6集合。

γ196删除B2M/CCL5/GZMA/KLRK1，记录72共享+124γ其余。MARCHF1/WARS1及253903 SOD2不新映射。主问题描述结果、历史41q、蛋白12项不改；状态/深度仍仅准备，受体下游不推进。完整报告不显著/反方向结果，不声称跨队列全局校正。未更改模型、思考或快速模式设置。
''',encoding='utf-8')
put(W/'receipts/PREPARE.json',dict(status='PASS',time=cfg['authorized_at_utc'],config_sha256=sha(W/'inputs/RUN_CONFIG.json'),protected_files=len(protected),rank_n=cfg['expected_rank_n'],BH_n=6,real_GSEA=0))
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print(json.dumps(dict(status='PREPARED',output=str(W),protected_files=len(protected),config_sha256=sha(W/'inputs/RUN_CONFIG.json')),ensure_ascii=False))
