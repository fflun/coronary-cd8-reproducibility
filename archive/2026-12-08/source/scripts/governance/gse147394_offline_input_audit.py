"""Structural counts/labels/feature-availability audit. No DE or scoring."""
import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from gse147394_input_design_audit import ROOT, TASK, OUT, SOURCES, sha, write_json, log, now


def main():
    tables = ROOT / 'results' / 'tables'
    inputs = [
        SOURCES / 'GSE147394_datamatrix_rawcounts_dataset1.txt.gz',
        SOURCES / 'GSE147394_family.soft.gz', SOURCES / 'PMC7610790.xml',
        tables / 'HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_full_gene_feature_inventory_v1.csv',
        tables / 'HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_selection_evidence_feature_inventory_v1.csv',
        tables / 'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_all_gene_effects_v1.csv',
        tables / 'HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_U_primary_all_gene_effects_v1.csv',
        tables / 'HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_U_primary_patient_paired_logCPM_delta_v1.csv',
        ROOT / 'reports/tasks/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_method_lock_v1.md',
        ROOT / 'PROJECT_CURRENT.md', ROOT / 'STATUS.md',
    ]
    before = {str(p.relative_to(ROOT)): sha(p) for p in inputs}
    def read(p):
        with p.open(encoding='utf-8-sig', newline='') as f:
            return list(csv.DictReader(f))
    def save(name, rows):
        p = tables / (TASK + '_' + name + '_v1.csv')
        assert rows
        with p.open('w', encoding='utf-8-sig', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        return p
    soft = gzip.decompress(inputs[1].read_bytes()).decode('utf-8')
    samples = {}; current = None
    for line in soft.splitlines():
        if line.startswith('^SAMPLE = '):
            current = line.split(' = ',1)[1]; samples[current] = {}
        elif current and line.startswith('!Sample_') and ' = ' in line:
            k,v = line.split(' = ',1); samples[current].setdefault(k,[]).append(v)
    titles = {v['!Sample_title'][0]: (k,v) for k,v in samples.items()}
    assert len(titles) == len(samples) == 18
    with gzip.open(inputs[0], 'rt', encoding='utf-8-sig', newline='') as f:
        reader = csv.reader(f, delimiter='\t'); header = next(reader)
        assert header[0] == 'gene_id' and len(header) == 19
        assert len(set(header[1:])) == 18 and set(header[1:]) == set(titles)
        totals = [0]*18; detected = [0]*18; exact = set(); stable = {}; allzero = 0
        for row in reader:
            assert len(row) == 19, 'Row width conflict'
            gene = row[0]; assert gene not in exact; exact.add(gene)
            sid = re.sub(r'\.[0-9]+(?=_|$)', '', gene)
            assert sid not in stable, 'Duplicate canonical ID: stop'
            assert re.fullmatch(r'ENSG[0-9]+(?:_PAR_Y)?', sid)
            values = [int(v) for v in row[1:]]
            assert all(v >= 0 and str(v) == s for v,s in zip(values,row[1:])), 'Not raw nonnegative integers'
            stable[sid] = {'source_gene_id':gene, 'positive_libraries':sum(v>0 for v in values)}
            allzero += not any(values)
            for j,v in enumerate(values): totals[j] += v; detected[j] += v>0
    par_bases = {s.removesuffix('_PAR_Y') for s in stable if s.endswith('_PAR_Y')}
    save('par_y_id_audit',[dict(base_id=s,ordinary_row=stable.get(s,{}).get('source_gene_id','NA'),
        par_y_row=stable[s+'_PAR_Y']['source_gene_id'],action='PRESERVE_SOURCE_ROWS; EXCLUDE_BASE_FROM_COMPETITIVE_FEATURES; NO_SUM') for s in sorted(par_bases)])
    library = []
    for j,title in enumerate(header[1:]):
        gsm,meta = titles[title]; donor,group = title.split('_',1)
        char = meta['!Sample_characteristics_ch1']
        donor_raw = next(x for x in char if x.startswith('donor:'))
        assert donor_raw == 'donor: healthy donor '+donor[2:]
        label = next(x for x in char if x.startswith('cell type:'))
        library.append(dict(library=title,GSM=gsm,donor_id=donor,author_label=group,
            donor_raw=donor_raw,cell_type_raw=label,independent_unit='donor',
            modality='FACS-sorted bulk RNA',source='healthy donor PBMC',
            n_total_counts=totals[j],n_detected_features=detected[j],
            protein_matrix='NOT_IN_THIS_INPUT',
            label_note='TCM raw field lacks terminal minus; paper supports PD1-/TIGIT- depleted comparator' if group=='TCM' else 'author experimental sorting label'))
    save('library_count_label_audit', library)
    inventory = read(inputs[3]); byid = defaultdict(set); bysymbol=defaultdict(set)
    for r in inventory:
        byid[r['feature_id'].split('.')[0]].add(r['submitted_symbol'])
        bysymbol[r['submitted_symbol']].add(r['feature_id'].split('.')[0])
    definitions = {r['gene'] for r in read(inputs[4])}
    added = {'PTPRC','FAS','CD3D','CD3E','CD3G','CD8A','CD8B'}
    excluded = definitions | added
    de = read(inputs[5])
    primary = {r['feature_id'] for r in de if r['primary_family'].upper()=='TRUE'}
    reported = {r['feature_id'] for r in de if r['report_flag'].upper()=='TRUE'}
    assert len(primary)==853 and len(reported)==19
    auditrows=[]
    for r in de:
        sid=r['feature_id'].split('.')[0]; symbol=r['submitted_symbol']
        if not (r['feature_id'] in primary or symbol in excluded): continue
        match=stable.get(sid); ambiguity=len(byid[sid])!=1 or len(bysymbol[symbol])!=1
        auditrows.append(dict(feature_id=sid,submitted_symbol=symbol,
            original_853=r['feature_id'] in primary,original_19=r['feature_id'] in reported,
            excluded_definition_or_sorting=symbol in excluded,
            exclusion_reason='prior selection/program definition' if symbol in definitions else ('sorting/lineage identity' if symbol in added else ''),
            exact_stable_id_present=match is not None,
            reference_source_gene_id=match['source_gene_id'] if match else 'NA',
            n_reference_libraries_nonzero=match['positive_libraries'] if match else 'NA',
            project_symbol_ambiguous=ambiguity,
            par_y_base_ambiguity=sid in par_bases,
            eligible_feature_universe=(r['feature_id'] in primary and symbol not in excluded and match is not None and not ambiguity and sid not in par_bases),
            availability_not_effect=True))
    save('gene_coverage_and_exclusions',auditrows)
    universe=[r for r in auditrows if r['eligible_feature_universe']]
    save('nondefinition_feature_universe',[{k:r[k] for k in ('feature_id','submitted_symbol','reference_source_gene_id')} for r in universe])
    summary=dict(status='SMALL_INPUT_VERIFIED / DESIGN_ONLY',n_gene_rows=len(stable),n_libraries=18,
        n_donors=5,n_allzero_rows=allzero,integer_nonnegative=True,duplicate_canonical_ids=0,
        par_y_bases=len(par_bases),naive_strip_suffix_collision_bases=len(par_bases),
        title_soft_closure='18/18',group_libraries=dict(Counter(r['author_label'] for r in library)),
        paired_TPEX_TCM=5,paired_TPEX_TSCM=5,paired_TEM=3,
        original_853_present=sum(r['exact_stable_id_present'] for r in auditrows if r['original_853']),
        original_19_present=sum(r['exact_stable_id_present'] for r in auditrows if r['original_19']),
        original_19_detected_any=sum(r['n_reference_libraries_nonzero'] not in ('NA',0) for r in auditrows if r['original_19']),
        exclusion_symbols=sorted(excluded),eligible_nondefinition_universe=len(universe),
        n_eligible_nonzero_any=sum(r['n_reference_libraries_nonzero']>0 for r in universe),
        de_run=False,mapping_run=False,scoring_run=False,candidate_reselection=False,
        protein_validation=False,utc=now())
    write_json(OUT/'input_audit_summary.json',summary)
    integrity=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,pre_sha256=before[str(p.relative_to(ROOT))],
        post_sha256=sha(p),unchanged=before[str(p.relative_to(ROOT))]==sha(p)) for p in inputs]
    assert all(r['unchanged'] for r in integrity)
    save('input_integrity',integrity)
    log(event='offline_input_audit_complete',summary=summary,input_pre_post_unchanged=len(integrity),
        ordinary_engineering_note='Article stdout GBK fixed with UTF-8; patch rejected atomically; initial naive ID stripping stopped on 45 PAR_Y collisions. Correct normalization preserves PAR_Y; ambiguous bases excluded without summation. No model run.')
    print(json.dumps(summary,ensure_ascii=False,indent=2))


if __name__ == '__main__':
    main()
