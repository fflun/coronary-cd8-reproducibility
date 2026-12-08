"""Final bounded package/interpretation validation; original analysis is not rerun."""
import csv,gzip,json,hashlib,datetime,sys
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1'
OLD=RUN.parent/'resume01'
CHECKS=[]
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def js(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def df(p):return pd.read_csv(p,float_precision='round_trip',low_memory=False)
def ck(n,v,d=None):
    CHECKS.append(dict(check=n,passed=bool(v),detail=d))
    if not v:print('FAIL',n,d)
def main():
    m=js(RUN/'manifest.json'); records=m['artifacts']; names=[r['relative_path'] for r in records]
    ck('unique_manifest',len(records)==m['artifact_count']==270 and len(set(names))==270)
    for r in records:
        p=ROOT/r['relative_path']
        ck('artifact:'+r['relative_path'],p.is_file() and p.stat().st_size==r['bytes'] and sha(p)==r['sha256'])
        if r['data_rows'] is not None:
            op=gzip.open if p.name.endswith('.gz') else open
            with op(p,'rt',encoding='utf-8-sig',newline='') as f:
                reader=csv.reader(f);header=next(reader);count=0;good=True
                for row in reader:count+=1;good &= len(row)==len(header)
            ck('shape:'+r['relative_path'],good and count==r['data_rows'] and len(header)==r['columns'])
    actual={p.relative_to(ROOT).as_posix() for p in RUN.rglob('*') if p.is_file() and p.name!='manifest.json'}
    listed={n for n in names if n.startswith(RUN.relative_to(ROOT).as_posix()+'/')}
    ck('all_run_files_covered',actual==listed and len(actual)==252)
    groups=df(RUN/'tables/semantic_output_groups.csv')
    ck('13_semantic_groups',len(groups)==13 and groups.group.is_unique)
    ck('semantic_paths',all((RUN/x).is_file() for paths in groups.paths for x in paths.split(';')))
    stage=js(RUN/'final_phase_status.json')
    ck('bounded_terminal',stage['STOP'] and stage['additional_readRDS_actual']==1 and not stage['third_read_authorized'] and not stage['target_identity_upgraded'] and not stage['candidate_membership_changed'])
    pre=js(RUN/'input_pre.json')['inputs'];post=js(RUN/'logs/final_input_preservation.json')['inputs']
    pmap={r['path']:r for r in post}
    ck('189_input_preservation',len(pre)==len(post)==189)
    for r in pre:
        path=ROOT/r['relative_path'];z=pmap[r['relative_path']]
        ck('final_preservation:'+r['relative_path'],sha(path)==r['sha256']==z['sha256'] and path.stat().st_size==r['bytes']==z['bytes'] and z['unchanged'])
    oldmem=df(OLD/'isolation/legacy_membership_preservation_only.csv').set_index('barcode').legacy_membership
    cross=df(RUN/'tables/legacy_membership_crosswalk.csv').set_index('barcode')
    anchor=df(OLD/'tables/descriptive_anchor.csv').set_index('barcode')
    ck('exact_127_473',cross.legacy_membership.sort_index().equals(oldmem.sort_index()) and cross.legacy_membership.value_counts().to_dict()=={'neither':15723,'supporting473':473,'candidate127':127})
    ck('all_clusters_unchanged',cross.cluster.sort_index().equals(anchor.cluster.sort_index()))
    seal=js(RUN/'logs/proposal_seal.json');rc=js(RUN/'logs/I3_interpretation_receipt.json')
    ck('seal_before_legacy',seal['time']<rc['membership_first_open_utc'] and sha(RUN/'tables/cluster_interpretation_proposed.csv')==seal['proposal_sha256'] and cross.proposal_sha256.eq(seal['proposal_sha256']).all())
    proposal=df(RUN/'tables/cluster_interpretation_proposed.csv');before=df(OLD/'tables/cluster_interpretation_proposed.csv')
    ck('reviewed_labels_unchanged',proposal[['proposal_id','cluster','n_cells','reviewed_broad','reviewed_state','dimension']].equals(before[['proposal_id','cluster','n_cells','reviewed_broad','reviewed_state','dimension']]))
    ck('11_cluster_proposal_only',len(proposal)==55 and proposal.cluster.nunique()==11 and proposal.version.eq('M1_IR1_PROPOSED_ONLY').all())
    ck('identity_not_upgraded',proposal[proposal.dimension=='target_specific_identity'].proposed_status.eq('NOT_EVALUABLE').all())
    deps=df(RUN/'tables/definition_and_independence_ledger.csv');ck('dependency_ledger',len(deps)==220)
    summary=df(RUN/'summaries/canonical_cluster_summary.csv');pairs=df(RUN/'pairs/same_cell_pair_descriptions.csv')
    ck('figure01_data_exact',df(RUN/'tables/figure01_data.csv').equals(summary[summary.layer=='data'].reset_index(drop=True)))
    ck('figure02_data_exact',df(RUN/'tables/figure02_data.csv').equals(pairs))
    ck('two_figures_only',len(list((RUN/'figures').glob('*.png')))==2)
    q=df(RUN/'tables/delivery_QA.csv');ck('executor_QA_closed',len(q)==4829 and q.passed.all())
    # Check the report's complete fixed-cluster table directly against verified pairs.
    report=(RUN/'executor_evidence.md').read_text(encoding='utf-8')
    rows=[s.split('|')[1:-1] for s in report.splitlines() if s.startswith('| ') and s.split('|')[1].strip().isdigit()]
    ck('report_cluster_rows',len(rows)==11)
    for cells in rows:
        c,n,a,b=[int(x.strip().replace(',','')) for x in cells[:4]]
        x=pairs[(pairs.cluster==c)&(pairs.gene_a=='TCF7')&(pairs.gene_b=='PDCD1')].iloc[0]
        y=pairs[(pairs.cluster==c)&(pairs.gene_a=='IL7R')&(pairs.gene_b=='CCR7')].iloc[0]
        ck('report_counts:'+str(c),n==x.n_total and a==x.n_both_detected and b==y.n_both_detected)
    ck('report_boundary_statements',all(s in report for s in ['不是Tpex身份认证','NO_ELIGIBLE_HISTORICAL_MARKER','未知unit不补donor','没有重新计算','不启动新任务或第三次读取']))
    first=js(ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_controller_checks_v1.json')
    ck('earlier_independent_arithmetic_pass',first['failed']==0 and first['passed']==578)
    result=dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1',checked_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),check_count=len(CHECKS),passed=sum(c['passed'] for c in CHECKS),failed=sum(not c['passed'] for c in CHECKS),manifest_sha256=sha(RUN/'manifest.json'),report_sha256=sha(RUN/'executor_evidence.md'),execution_STATUS_sha256=sha(ROOT/'STATUS.md'),visual_review='Controller viewed both PNGs and plotting code; axes/labels/NA/denominators readable; no obvious clipping; no color-vision simulation',scope='Independent package hashes/shapes/semantic coverage/proposal/membership/figure binding/report table; no main analysis or RDS/SSH',checks=CHECKS,script_sha256=sha(__file__))
    target=ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_controller_final_checks_v1.json'
    with target.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
    print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False))
    if result['failed']:sys.exit(1)
if __name__=='__main__':main()
