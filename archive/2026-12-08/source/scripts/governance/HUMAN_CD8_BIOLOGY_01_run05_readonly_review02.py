"""Focused second review: role semantics, saved F1 effects, definition provenance. No RDS/SSH."""
from pathlib import Path
import csv,json,hashlib,statistics,math,collections
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01';TAB=RUN/'tables'
OUT=ROOT/'reports/reviews/HUMAN-CD8-BIOLOGY-01_READONLY-REVIEW-02_checks.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def readcsv(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def num(v):return None if v in ('','NA',None) else float(v)
def b(v):return v=='TRUE'
def eq(a,c):return a is None and c is None or a is not None and c is not None and math.isclose(a,c,abs_tol=1e-12,rel_tol=1e-12)
def mean(a):return statistics.mean(a) if a else None
def main():
    statuspre=sha(ROOT/'STATUS.md')
    frozen=json.loads((ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01_run05_retry01_controller_acceptance_freeze_v1.json').read_text(encoding='utf-8'))
    for r in frozen['artifacts']:
        p=ROOT/r['path'];assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],p
    role=readcsv(TAB/'reference_role_prelock.csv');scores={r['barcode']:r for r in readcsv(TAB/'new_axis_cell_scores.csv')}
    ef=readcsv(TAB/'all_unit_effects.csv');byunit=collections.defaultdict(list)
    for r in role:byunit[(r['dataset'],r['unit_id'])].append(r)
    units=[('GSE314596',n) for n in ('sample10','sample11','sample20','sample22')]+[('GSE198750','GSE198750_GSM5956291'),('GSE184073','SAP_POOL_4DONORS')]
    axes=('definition_depleted_HALLMARK_APOPTOSIS','definition_depleted_HALLMARK_GLYCOLYSIS','definition_depleted_HALLMARK_OXIDATIVE_PHOSPHORYLATION','tissue_retention_associated')
    allrows={(r['dataset'],r['unit_id'],r['contrast'],r['feature'],r['view']):r for r in ef}
    checks=[]
    for unit in units:
        assert unit in byunit
        cells=byunit[unit];target=[r for r in cells if b(r['primary'])]
        for con in ('N','M','A'):
            reference=[r for r in cells if b(r['eligible']) and b(r[con])]
            assert not {r['barcode'] for r in target}&{r['barcode'] for r in reference}
            assert all(not b(r['candidate_full127']) and not b(r['supporting473']) for r in reference)
            for axis in axes:
                def diff(t,q):
                    x=[num(scores[r['barcode']][axis]) for r in t];y=[num(scores[r['barcode']][axis]) for r in q]
                    x=[v for v in x if v is not None];y=[v for v in y if v is not None]
                    return mean(x)-mean(y) if x and y else None
                direct=diff(target,reference)
                clusters=[diff([r for r in target if r['cluster']==cl],[r for r in reference if r['cluster']==cl]) for cl in map(str,range(11))]
                clusters=[v for v in clusters if v is not None];same=statistics.median(clusters) if clusters else None
                for view,value in [('primary',direct),('same_cluster',same)]:
                    r=allrows[(*unit,con,axis,view)];assert eq(num(r['effect']),value),(unit,con,axis,view)
                    checks.append({'unit':unit,'contrast':con,'axis':axis,'view':view,'verified':True})
    defs=readcsv(ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs/results/tables/atlas_CD8_B1_function01_program_definitions.csv');S={r['marker'] for r in defs}
    dep=readcsv(TAB/'program_source_and_definition_depletion.csv')
    for r in dep:
        if r['axis'].startswith('definition_depleted_'):assert b(r['in_primary_set'])==(r['gene'] not in S)
    reuse_manifest=json.loads((ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/local_pre.json').read_text(encoding='utf-8'))
    overlaps={k:sum(int(r['n_overlap']) for r in readcsv(TAB/'reference_view_intersections.csv') if r['views']==k) for k in ('A&M','A&N','M&N')}
    ds=[r for r in role if r['dataset']=='GSE314596'];missing=[r for r in ds if num(r['scrublet_score']) is None]
    findings={'saved_F1_checks':len(checks),'F1_units':units,'F1_scope':'72 direct same-unit and 72 fixed same-cluster effects, including unmatched/no-reference NA','definition_union_size':len(S),'depleted_sets_membership_verified':True,'reference_overlaps':overlaps,'retention_wrong_source_rows':[r for r in dep if r['axis']=='tissue_retention_associated' and 'h.all.' in r['source']],'scrublet_missing_score':len(missing),'scrublet_missing_score_with_false_high_flag':sum(r['scrublet_high_gt_0_2']=='FALSE' for r in missing),'scrublet_missing_score_with_missing_high_flag':sum(r['scrublet_high_gt_0_2'] in ('NA','') for r in missing),'prior_frozen_artifacts_current_verified':len(frozen['artifacts']),'prior_numeric_checks_reused':720,'STATUS_pre_sha256':statuspre,'STATUS_post_sha256':sha(ROOT/'STATUS.md'),'no_RDS_SSH_analysis_or_source_mutation':True}
    assert findings['STATUS_pre_sha256']==findings['STATUS_post_sha256']
    with OUT.open('x',encoding='utf-8') as f:json.dump(findings,f,ensure_ascii=False,indent=2)
    print(json.dumps(findings,ensure_ascii=False))
if __name__=='__main__':main()
