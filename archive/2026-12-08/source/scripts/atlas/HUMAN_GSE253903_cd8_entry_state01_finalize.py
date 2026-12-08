"""Seal existing M0/Phase A evidence. No RDS, network or new biology calculation."""
import hashlib
import json
from pathlib import Path
from datetime import datetime, timezone
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/run01'
PREFIX = 'HUMAN-GSE253903-CD8-ENTRY-STATE-01'
TABLE = ROOT / 'results/tables'

def sha(p):
    with Path(p).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8'))

def dump(p, x):
    with Path(p).open('x', encoding='utf-8') as f:
        json.dump(x, f, ensure_ascii=False, indent=2, allow_nan=False)

def relative(p):
    return p.relative_to(ROOT).as_posix()

def main():
    stage0, stagea = RUN/'remote/M0', RUN/'remote/phase_a'
    m0, a = read(stage0/'receipt.json'), read(stagea/'receipt.json')
    summ = read(RUN/'delivery01/summary.json')
    assert read(stage0/'exit.json')['exit'] == read(stagea/'exit.json')['exit'] == 0
    assert a['phase_b_started'] is False and a['source_sha256_pre'] == a['source_sha256_post']
    correspondence = []
    for phase, manifest in [('M0','ssh03_collect_M0_download_manifest.json'), ('phase_a','ssh06_collectPhaseA_download_manifest.json')]:
        if phase == 'phase_a':
            manifest = 'ssh06_collect_phaseA_download_manifest.json'
        for rec in read(RUN/manifest):
            path = RUN/'remote'/phase/rec['path']
            assert path.stat().st_size == rec['bytes'] and sha(path) == rec['sha256'], str(path)
            correspondence.append(dict(phase=phase, path=relative(path), bytes=rec['bytes'], sha256=rec['sha256'], local_remote_match=True))
    dump(RUN/'delivery01/transport_integrity_recheck.json', correspondence)
    lock = read(RUN/'task_freeze.start_snapshot.json')
    for rec in [lock['taskbook']] + lock['inputs']:
        assert sha(ROOT/rec['path']) == rec['sha256']
    for p in [stage0/'qc_checks.csv', stagea/'qc_checks.csv', RUN/'delivery01/local_delivery_QA.csv']:
        assert pd.read_csv(p)['pass'].all(), str(p)
    evidence = pd.read_csv(stagea/'entry_cell_evidence.csv.gz')
    P = evidence[evidence.provisional_CD8]
    # Inspectable summaries of extracted evidence only, without changing proposals.
    detail = []
    roles = {'P_NK_flag':P[P.NK_associated_flag], 'P35':P[~P.T_enriched_cluster], 'P88':P[P.t_genes_detected.eq(1)], 'P_gamma_single':P[P.single_gamma_gene_detected]}
    for name,q in roles.items():
        detail.append(dict(role=name,n=len(q),T_markers_min=int(q.t_genes_detected.min()),T_markers_max=int(q.t_genes_detected.max()),alpha_beta_constant_detected=int(q.n_alpha_beta_constant_detected.ge(1).sum()),CD8A_detected=int(q.observed_count_CD8A.gt(0).sum()),CD8B_detected=int(q.observed_count_CD8B.gt(0).sum()),median_nFeature=float(q.nFeature.median()),median_nCount=float(q.nCount.median()),median_NN_T_fraction=float(q.nn_T_evidence_fraction.median()),same_source_neighbor_absent=int(q.nn_same_source_n.eq(0).sum()),zero_P_neighbor=int(q.nn_P_fraction.eq(0).sum()),proposed=q.proposed_entry_action.value_counts().to_dict()))
    dump(RUN/'delivery01/review_findings.json', detail)
    q = P[P.t_genes_detected.eq(1)].groupby('gsm')[['nFeature','nCount']].median().join(P.groupby('gsm')[['nFeature','nCount']].median(),rsuffix='_P')
    q.to_csv(TABLE/f'{PREFIX}_P88_same_source_depth_context.csv',index=True)
    now = datetime.now(timezone.utc).isoformat()
    receipt = dict(status='PHASE_A_COMPLETE / ENTRY_PROPOSALS_AWAITING_CONTROLLER / PHASE_B_NOT_STARTED',captured_at_utc=now,M0=m0,Phase_A=a,taskbook=lock['taskbook'],local_inputs_unchanged=11,local_remote_files_verified=len(correspondence),source_object=dict(path='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/coarse/GSE253903_feasibility_coarse_working_v1.rds',bytes=m0['source_bytes'],sha256_pre=a['source_sha256_pre'],sha256_post=a['source_sha256_post']),exact_lists={},commands={},process_receipts={})
    for name in ['P_4179_ordered_cell_keys.txt','P_4179_sorted_cell_keys.txt','O_ordered_cell_keys.txt']:
        p = stagea/name
        receipt['exact_lists'][name] = dict(bytes=p.stat().st_size,sha256=sha(p),n_lines=len(p.read_text().splitlines()))
    for phase,p,sp in [('M0',stage0,'ssh03_collect_M0.json'),('Phase_A',stagea,'ssh06_collect_phaseA.json')]:
        receipt['commands'][phase] = read(p/'start.json')['command']
        state=read(RUN/sp)
        assert state['alive'] is False and state['exit']['exit'] == 0
        receipt['process_receipts'][phase] = dict(pid=state['pid'],alive_at_collection=state['alive'],exit=state['exit'])
    dump(TABLE/f'{PREFIX}_environment_input_receipt.json',receipt)
    # Actual visual inspection was performed on all 3 PNGs using view_image.
    visual = dict(status='PNG_VISUAL_INSPECTION_COMPLETE',inspection_date='2026-09-20',checks=['3 PNGs actually viewed; labels/axes/legends readable; no visible clipping','counts and denominators checked against source tables','overlapping scatter marks and overlapping heatmap roles explicitly qualified'],limitations=['PDF exported from identical figure objects; not separately rendered and inspected','No color-vision simulation claimed'],files=[])
    for p in sorted((ROOT/'results/figures').glob(PREFIX+'*.png')):
        visual['files'].append(dict(path=relative(p),bytes=p.stat().st_size,sha256=sha(p)))
    assert len(visual['files']) == 3
    dump(RUN/'delivery01/visual_QA.json',visual)
    log=['# M0 + Phase A evidence compilation; not a Controller entry acceptance',f'Compiled at {now}','# Actual transport log', (RUN/'execution.jsonl').read_text()]
    for label,d in [('M0',stage0),('Phase A',stagea)]:
        log += [f'# {label} actual command',json.dumps(read(d/'start.json')),f'# {label} stdout',(d/'run.stdout').read_text(),f'# {label} stderr',(d/'run.stderr').read_text(),f'# {label} exit',json.dumps(read(d/'exit.json'))]
    log += ['# Local delivery actual summary',json.dumps(summ,ensure_ascii=False),'# Post input verification: 11/11 unchanged',f'# Returned remote files verified: {len(correspondence)}', '# Source RDS not rewritten; no Phase B; no final entry frozen']
    logpath = ROOT/'logs'/f'{PREFIX}_PhaseA.log'
    with logpath.open('x',encoding='utf-8') as f:f.write('\n'.join(log)+'\n')
    with Path(str(logpath)+'.sealed').open('xb') as f:f.write(logpath.read_bytes())
    assert sha(logpath) == sha(Path(str(logpath)+'.sealed'))
    # Compact safe sources payload: no cell identifiers, absolute paths or credentials.
    source_payload = {'schemaVersion':1,'items':[
      {'id':'gse253903-entry-proposals','title':'原4,179个初步CD8的入口建议','queries':[{'id':'entry-actions','source':{'label':'GSE253903 Phase A逐细胞证据','files':['HUMAN-GSE253903-CD8-ENTRY-STATE-01_entry_cell_evidence.csv.gz'],'filters':['集合：原provisional_CD8为TRUE的4,179个细胞'],'caveats':['KEEP和HOLD均为未验收的入口建议，不是最终谱系注释。','另526个入口外细胞全部保持HOLD，未自动回收。']},'columns':['action','cells'],'rows':[{'action':k,'cells':v} for k,v in summ['proposed_P'].items()],'preview':{'kind':'aggregate','note':'按原P集合汇总建议状态；不是已冻结入口。'}}]},
      {'id':'gse253903-boundary-evidence','title':'γδ、NK与群外边界审查','queries':[{'id':'boundary-summary','source':{'label':'Phase A边界与完整性表','files':['HUMAN-GSE253903-CD8-ENTRY-STATE-01_boundary_marker_by_sample.csv','HUMAN-GSE253903-CD8-ENTRY-STATE-01_P_35_outside_cluster_evidence.csv','HUMAN-GSE253903-CD8-ENTRY-STATE-01_qc_checks.csv'],'caveats':['边界旗标有重叠，不能将各行相加。','未配对VDJ/ADT，RNA单基因或共检出不能确证谱系。']},'columns':['evidence','cells'],'rows':[{'evidence':'单核心γδ基因flag','cells':1108},{'evidence':'其中该单基因至少2 UMI','cells':309},{'evidence':'新增γδ受体共检出待复核','cells':42},{'evidence':'原NK关联flag','cells':129},{'evidence':'原非T富集群内的P细胞','cells':35}],'preview':{'kind':'aggregate','note':'全部数值来自已抽取原始计数和既有来源标签。'}}]}
    ]}
    dump(RUN/'delivery01/sources_receipt_input.json',source_payload)
    # Exclude old freeze v1 and self-referential output manifest. Preserve all run evidence.
    paths=set(p for p in RUN.rglob('*') if p.is_file() and '__pycache__' not in p.parts)
    paths.update(p for p in TABLE.glob(PREFIX+'_*') if p.is_file() and 'task_freeze' not in p.name and 'output_manifest' not in p.name)
    paths.update((ROOT/'results/figures').glob(PREFIX+'*'))
    paths.update((ROOT/'scripts/atlas').glob('HUMAN_GSE253903_cd8_entry_state01*'))
    paths.update([ROOT/'reports'/f'{PREFIX}_PhaseA_executor_evidence.md',logpath,Path(str(logpath)+'.sealed')])
    rows=[dict(path=relative(p),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(paths) if p.is_file()]
    manifest=dict(status=receipt['status'],created_at_utc=now,artifacts=rows,n_artifacts=len(rows),excluded_from_frozen_science=['current administrative navigation PROJECT_CURRENT.md and STATUS.md; initial snapshots preserved'],frozen_taskbook_sha256=lock['taskbook']['sha256'],source_RDS_sha256=a['source_sha256_post'])
    dst=TABLE/f'{PREFIX}_output_manifest.json'
    dump(dst,manifest)
    for r in read(dst)['artifacts']:
        p=ROOT/r['path'];assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],r['path']
    print(json.dumps(dict(status=receipt['status'],artifacts_verified=len(rows),remote_files_verified=len(correspondence),output_manifest_sha256=sha(dst),log_sha256=sha(logpath),P=summ['proposed_P'],O=summ['O']),ensure_ascii=False,indent=2))

if __name__=='__main__':main()
