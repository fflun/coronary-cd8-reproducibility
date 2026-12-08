"""Read-only numerical/key audit of EXISTING RNA results and ADT metadata.

No RNA rescoring, new thresholds, protein matrix values, membership changes or
formal output writes. Prints JSON to stdout; --output creates a NEW audit file.
"""
import argparse
import csv
import json
import math
import shlex
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def rows(path):
    with (ROOT / path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def indexed(path):
    rr = rows(path)
    dd = {r['cell_key']: r for r in rr}
    assert len(rr) == len(dd), path
    return dd


def b(v):
    return {'true': True, 'false': False}.get(str(v).lower())


def num(v):
    try:
        n = float(v)
        return n if math.isfinite(n) else None
    except (ValueError, TypeError):
        return None


def quantile7(v, p):
    v = sorted(x for x in v if x is not None)
    if not v:
        return None
    h = (len(v) - 1) * p
    i = int(h)
    return v[i] + (h-i) * (v[min(i+1, len(v)-1)] - v[i])


def refs(r):
    yes = lambda f: b(r[f + '_high']) is True
    no = lambda f: b(r[f + '_high']) is False
    if b(r['joint_flag']) is True:
        return []
    out = []
    if yes('naive_Tcm') and no('checkpoint_context'):
        out.append('N')
    if (yes('memory_support') or yes('GZMK_associated')) and all(no(x) for x in ('checkpoint_context', 'activation_context', 'IEG_stress')):
        out.append('M')
    if yes('activation_context') and any(yes(x) for x in ('memory_preservation', 'memory_support', 'GZMK_associated')):
        out.append('A')
    return out


def main():
    member = indexed('results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv')
    flags = indexed('results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv')
    scores = indexed('results/MA_S1_v1/run01/tables/cell_program_scores.csv')
    copy = indexed('results/MA_R2_v1/run01/tables/S1_flags_readonly.csv')
    cw = indexed('results/MA_L1_v1/run02/MA_L1_v1_barcode_crosswalk.csv')
    cov = indexed('results/MA_ID_ADT_01_v1/run01/tables/cell_coverage.csv')
    keep = {k for k, r in member.items() if r['CD8_status'] == 'KEEP'}
    result = {'scope': 'existing RNA table recalculation and ADT metadata only', 'checks': {}}
    ck = result['checks']
    ck['CD8_S1_scores_R2_ADT_keysets_equal'] = keep == set(flags) == set(scores) == set(copy) == set(cov)
    ck['S1_R2_literal_serialization_equal'] = flags == copy
    state_fields = set(next(iter(flags.values())))
    bool_fields = {f for f in state_fields if all(r[f].lower() in ('true','false','na','') for r in flags.values())}
    ck['S1_R2_full_state_semantically_equal'] = all(set(copy[k]) == state_fields and all((b(r[f]) == b(copy[k][f]) and copy[k][f].lower() in ('true','false','na','')) if f in bool_fields else r[f] == copy[k][f] for f in state_fields) for k, r in flags.items())
    result['serialization_note'] = 'R TRUE/FALSE versus Python True/False; semantic comparison retains NA as unknown.'
    ck['CW_namespaced_keys_unique'] = len({r['join_key'] for r in cw.values()}) == len(cw)
    expected_cw = {k for k, r in member.items() if (r['accession'] == 'GSE251907' and r['source_barcode'].startswith(('G3_', 'G4_'))) or r['accession'] == 'GSE182950'}
    ck['CW_complete_vs_authorized_checkpoint_sources'] = expected_cw == set(cw)
    ck['CW_all_checkpoint_fields_exact'] = all(all(r[f] == member[k][f] for f in member[k] if f in r) for k, r in cw.items())
    ck['CW_raw_namespace_exact'] = all(r['raw_barcode'] == (r['source_barcode'][3:] if r['library'] in ('G3', 'G4') else r['source_barcode']) and r['join_key'] == '|'.join((r['dataset'], r['library'], r['raw_barcode'])) for r in cw.values())
    ck['S1_membership_metadata_exact'] = all(r['cohort'] == member[k]['dataset'] and r['registered_unit'] == member[k]['biological_unit'] and scores[k]['source_barcode'] == member[k]['source_barcode'] for k, r in flags.items())
    mismatches = []
    nulls = Counter()
    borderline = Counter()
    for k, r in member.items():
        fields = ['b_strong_ir1','myeloid_coherent_cell_ir1','stromal_strong_ir1','strong_t_evidence_ir1','borderline_t_evidence_ir1','reliable_T_context_ir2','reliable_CD8_context_ir2','cd4_flag_ir1','treg_strong_ir1','gdt_flag_ir1','nk_coherent_cell_ir1']
        for f in fields:
            if b(r[f]) is None:
                nulls[f] += 1
        t = lambda f: b(r[f]) is True
        non_t = any(t(f) for f in fields[:3])
        if t('strong_t_evidence_ir1') and t('reliable_T_context_ir2') and not non_t:
            ts = 'KEEP'
        elif (t('strong_t_evidence_ir1') or t('borderline_t_evidence_ir1')) and (non_t or not t('reliable_T_context_ir2')):
            ts = 'HOLD'
        else:
            ts = 'DROP'
        competing = non_t or any(t(f) for f in fields[7:])
        cs = 'DROP'
        if ts == 'HOLD' or (ts == 'KEEP' and (competing or not t('reliable_CD8_context_ir2'))):
            cs = 'HOLD'
        elif ts == 'KEEP':
            if int(r['cd8_detect_n']) >= 1:
                cs = 'KEEP'
            elif int(r['t_lineage_detect_n']) >= 3:
                cs = 'HOLD'
        if (ts, cs) != (r['T_status'], r['CD8_status']):
            mismatches.append(k)
        if t('borderline_t_evidence_ir1') and not t('strong_t_evidence_ir1') and t('reliable_T_context_ir2') and not non_t:
            borderline[r['dataset'] + '|' + r['T_status']] += 1
    ck['IR2_decision_reproduction_mismatches'] = len(mismatches)
    result['IR2_required_boolean_unknowns'] = dict(nulls)
    result['borderline_T_reliable_context_not_strong'] = dict(borderline)
    result['membership'] = {'all': len(member), 'T_KEEP': sum(r['T_status']=='KEEP' for r in member.values()), 'CD8_KEEP': len(keep), 'clusters': sorted({r['cluster'] for r in flags.values()}), 'Wang70_flags': sum(b(r['Wang70']) is True for r in flags.values())}
    result['upstream_by_cohort'] = {co: dict(Counter(r['T_status'] + '|' + r['CD8_status'] for r in member.values() if r['dataset']==co)) for co in sorted({r['dataset'] for r in member.values()})}
    for name in ('targeted_70_keys', 'targeted_9_keys'):
        kk = indexed('results/A1_TR1_IR2_v2_run03/tables/' + name + '.csv')
        result[name] = dict(Counter(member[k]['T_status']+'|'+member[k]['CD8_status'] for k in kk))
    programs = [k[:-5] for k in next(iter(flags.values())) if k.endswith('_high') and k != 'boundary_high']
    high_errors = Counter()
    threshold_errors = []
    for co in sorted({r['cohort'] for r in flags.values()}):
        keys = [k for k in flags if flags[k]['cohort'] == co]
        for p in programs:
            q = quantile7([num(scores[k][p+'_score']) for k in keys], .75)
            old = [r for r in rows('results/MA_S1_v1/run01/tables/cohort_thresholds.csv') if r['cohort']==co and r['program']==p and float(r['Q'])==.75][0]
            oq = num(old['threshold'])
            if (q is None) != (oq is None) or (q is not None and abs(q-oq)>1e-12):
                threshold_errors.append([co,p,q,oq])
            for k in keys:
                s = num(scores[k][p+'_score'])
                d = num(scores[k][p+'_detect_n'])
                got = None if s is None or q is None else s>0 and s>=q and d is not None and d>=2
                if got != b(flags[k][p+'_high']):
                    high_errors[p] += 1
    ck['Q75_saved_score_threshold_errors'] = threshold_errors
    ck['Q75_high_flag_errors'] = dict(high_errors)
    anchors = {'memory_anchor': ['Tcf7','Lef1'], 'memory_additional_anchor': ['Slamf6','Id3','Bcl6','Myb'], 'context_anchor': ['Pdcd1','Tox']}
    wanted = set(sum(anchors.values(), []))
    raw = defaultdict(dict)
    for r in rows('results/MA_S1_v1/run01/tables/cell_marker_evidence.csv'):
        if r['gene'] in wanted:
            assert r['gene'] not in raw[r['cell_key']]
            raw[r['cell_key']][r['gene']] = num(r['raw_count']) if b(r['measured']) is True else None
    ae = []
    for k, r in flags.items():
        for name, genes in anchors.items():
            values = [raw[k].get(g) for g in genes]
            got = True if any(v is not None and v>0 for v in values) else None if any(v is None for v in values) else False
            if got != b(r[name]):
                ae.append([k,name])
    ck['raw_marker_anchor_mismatches'] = len(ae)
    criteria = [('memory_preservation_high', True),('memory_anchor', True),('memory_additional_anchor', True),('checkpoint_context_high', True),('context_anchor', True),('terminal_exhaustion_high', False),('cytotoxic_high', False)]
    live = set(flags)
    waterfall = []
    for field, value in criteria:
        live = {k for k in live if b(flags[k][field]) is value}
        waterfall.append({'criterion': field + '=' + str(value), 'remaining':len(live), 'by_cohort':dict(Counter(flags[k]['cohort'] for k in live))})
    joint = {k for k, r in flags.items() if b(r['joint_flag']) is True}
    ck['joint_intersection_exact'] = live == joint
    result['joint_waterfall_order_dependent_not_new_thresholds'] = waterfall
    result['joint_classes'] = dict(Counter(flags[k]['joint_class'] for k in joint))
    result['joint_units'] = dict(Counter(flags[k]['registered_unit'] for k in joint))
    result['joint_tissues'] = dict(Counter(flags[k]['cohort']+'|'+flags[k]['tissue'] for k in joint))
    mapped = set(cw) & keep
    ck['ADT_saved_mapping_exact'] = all((cov[k]['mapping_status']=='EXACT_LINKED_ADT') == (k in mapped) for k in flags)
    ck['ADT_saved_views_exact'] = all(b(cov[k]['J']) == b(r['joint_flag']) and all(b(cov[k][label]) == (label in refs(r)) for label in ('N','M','A')) for k,r in flags.items())
    ck['ADT_saved_unit_tissue_cluster_exact'] = all(cov[k]['unit']==r['registered_unit'] and all(cov[k][f]==r[f] for f in ('cohort','tissue','cluster')) for k,r in flags.items())
    result['ADT_mapped_by_cohort'] = dict(Counter(flags[k]['cohort'] for k in mapped))
    result['ADT_mapping_n'] = len(mapped)
    result['ADT_joint_mapping_n'] = len(joint & mapped)
    result['joint_ADT_details'] = []
    for k in sorted(joint & mapped):
        r = flags[k]
        bg = [x for x in mapped if all(flags[x][f] == r[f] for f in ('cohort','registered_unit','tissue')) and x not in joint]
        sets = {label:{x for x in bg if label in refs(flags[x])} for label in ('N','M','A')}
        result['joint_ADT_details'].append({'cell_key':k,'cluster':r['cluster'],'unit':r['registered_unit'],'tissue':r['tissue'],'library':cw[k]['library'],'raw_column':cw[k]['raw_column_1based'],'same_pool_CD8':len(bg)+1,'refs':{label:len(v) for label,v in sets.items()},'N_M_overlap':len(sets['N'] & sets['M'])})
    # Synthetic tests ensure missing is not false and reference overlaps intentional.
    fixture = {p+'_high':'FALSE' for p in programs}
    fixture.update(joint_flag='FALSE', naive_Tcm_high='TRUE', memory_support_high='TRUE')
    ck['synthetic_reference_overlap_allowed'] = refs(fixture) == ['N','M']
    fixture['checkpoint_context_high'] = 'NA'
    ck['synthetic_NA_not_negative'] = refs(fixture) == []
    fixture['joint_flag'] = 'TRUE'
    ck['synthetic_joint_excluded_from_refs'] = refs(fixture) == []
    inv = rows('results/tables/MA-L1_feature_inventory_v1.csv')
    result['panel_non_HTO'] = {lib:[{'id':r['feature_id'],'name':r['feature_name']} for r in inv if r['library']==lib and r['feature_type']=='Antibody Capture' and not r['feature_id'].startswith('Hashtag')] for lib in ('G3','G4','F7')}
    result['raw_namespace_checkpoint_overlap'] = len({r['raw_barcode'] for r in cw.values() if r['library']=='G3'} & {r['raw_barcode'] for r in cw.values() if r['library']=='G4'})
    return result


def remote_metadata():
    # No credentials read; existing SSH authentication only. Six metadata files,
    # no matrix path is passed to the remote reader and no remote writes occur.
    payload = {'files':[r for r in rows('results/tables/MA-L1_input_manifest_v1.csv') if r['role']=='METADATA_READ'], 'cw':rows('results/MA_L1_v1/run02/MA_L1_v1_barcode_crosswalk.csv'), 'panel':rows('results/tables/MA-L1_feature_inventory_v1.csv')}
    code = '''import csv,gzip,json,sys,socket
p=json.load(sys.stdin)
out={'host':socket.gethostname(),'scope':'features/barcodes only; matrix values not read','libraries':{}}
for lib in ['G3','G4','F7']:
 paths={r['path'].split('/')[-1]:r['path'] for r in p['files'] if r['library']==lib}
 with gzip.open(paths['barcodes.tsv.gz'],'rt') as f: bar=[x.strip() for x in f]
 with gzip.open(paths['features.tsv.gz'],'rt') as f: feat=[x.rstrip().split('\t') for x in f]
 index={b:i+1 for i,b in enumerate(bar)}
 cw=[r for r in p['cw'] if r['library']==lib]
 missing=[r['cell_key'] for r in cw if r['raw_barcode'] not in index]
 colerr=[r['cell_key'] for r in cw if index.get(r['raw_barcode']) != int(r['raw_column_1based'])]
 actual=[(i+1,*r) for i,r in enumerate(feat) if len(r)>2 and r[2]=='Antibody Capture']
 expected=[(int(r['row_index_1based']),r['feature_id'],r['feature_name'],r['feature_type']) for r in p['panel'] if r['library']==lib]
 out['libraries'][lib]={'raw_barcode_n':len(bar),'unique_barcode_n':len(index),'checkpoint_cells':len(cw),'missing_keys':missing,'column_mismatches':colerr,'full_ADT_inventory_exact':set(actual)==set(expected),'nonHTO_features':len([r for r in actual if not r[1].startswith('Hashtag')])}
print(json.dumps(out))
'''
    run = subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','-p','8061','t130627@biotrainee.cn','python3 -c '+shlex.quote(code)],input=json.dumps(payload),text=True,capture_output=True,timeout=50)
    if run.returncode:
        return {'status':'NOT_VERIFIED_REMOTE_READ_FAILED','returncode':run.returncode,'error':run.stderr[:500]}
    return json.loads(run.stdout)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    parser.add_argument('--remote-metadata', action='store_true')
    args = parser.parse_args()
    result = main()
    if args.remote_metadata:
        result['independent_remote_metadata'] = remote_metadata()
    text = json.dumps(result, ensure_ascii=False, indent=2)
    if args.output:
        # Exclusive create: cannot overwrite a frozen result or a previous audit.
        with args.output.open('x', encoding='utf-8') as f:
            f.write(text + '\n')
    print(text)
