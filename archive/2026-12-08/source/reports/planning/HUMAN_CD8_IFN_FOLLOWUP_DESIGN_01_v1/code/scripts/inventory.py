"""Read existing CSV/JSON/GMT only; no models, scores, P values or real-data GSEA.
Project adaptation of PUBLICATION_EVIDENCE_REVIEW.../read_only_assembly_script.py:
source hashing and CSV joins retained as a pattern; explicit contrast/rank scope added.
"""
from pathlib import Path
import csv, json, hashlib, gzip, sys
from datetime import datetime, timezone

HERE = Path(__file__).resolve().parents[2]
ROOT = HERE.parents[2]
SOURCES = {}
G = 'HALLMARK_INTERFERON_GAMMA_RESPONSE'
A = 'HALLMARK_INTERFERON_ALPHA_RESPONSE'
PB = 'results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1'
MV = 'results/HUMAN_CD8_MYC_VALIDATION_01_v1'
AB = 'results/HUMAN_GSE314596_A_VS_B_RNA_01_v1'
D1 = 'results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1'
D2 = 'results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1'
D3 = 'results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01'
P1 = 'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis'
P2 = 'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01'

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def register(rel):
    p = ROOT / rel
    assert p.is_file(), rel
    SOURCES.setdefault(rel, dict(path=rel, bytes=p.stat().st_size, sha256_before=sha(p)))
    return p

def read(rel):
    return list(csv.DictReader(register(rel).open(encoding='utf-8-sig', newline='')))

def write(name, rows):
    if not rows:
        raise ValueError('Empty output: ' + name)
    with (HERE/name).open('w', encoding='utf-8-sig', newline='') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def gmt(rel):
    return {x[0]:x[2:] for line in register(rel).read_text('utf-8-sig').splitlines() if (x:=line.split('\t'))}

def main():
    sets = json.loads(register(PB+'/inputs/gene_sets41.json').read_text('utf-8-sig'))
    hall = gmt(D1+'/resources/h.all.v7.5.1.symbols.gmt')
    assert set(sets[G]) == set(hall[G]) and len(hall[G]) == 200
    assert A not in sets and len(hall[A]) == 97
    # Never replace the frozen 41. These are proposed descriptive/sensitivity sets.
    gs, al = set(sets[G]), set(hall[A])
    splits = {'gamma_full':sorted(gs), 'alpha_full':sorted(al),
              'shared_gamma_alpha':sorted(gs&al), 'gamma_not_alpha':sorted(gs-al),
              'alpha_not_gamma':sorted(al-gs),
              'gamma_without_Cai_CD8_cytotoxic':sorted(gs-set(sets['CD8+.cytotoxic']))}
    (HERE/'PROPOSED_SENSITIVITY_SETS.json').write_text(json.dumps(splits,indent=2)+'\n',encoding='utf-8')
    specs=[]
    def add(id,cohort,contrast,background,pairs,scope,rank,symbol,program,q,le,delta,model,counts):
        specs.append(dict(analysis_id=id,cohort=cohort,contrast=contrast,background=background,patient_pairs=pairs,
          rank_scope=scope,rank_path=rank,symbol_column=symbol,program_path=program,q_column=q,leading_edge_column=le,
          delta_path=delta,model_path=model,counts_path=counts))
    add('GSE253903_ABref_C1','GSE253903','AB_minus_reference','C1 mixed memory/Tcm/activation',7,'full_discovery_tested_nondefinition_853',
        D1+'/checks/ssh10_analysis_receipt/remote/analysis/tables/rank_input.csv','submitted_symbol',
        D1+'/checks/ssh10_analysis_receipt/remote/analysis/tables/fgsea41_complete_results.csv','FDR','leadingEdge',
        P1+'/primary/patient_paired_logCPM_delta.csv','',P1+'/tables/primary_raw_pseudobulk_14_libraries.csv.gz')
    add('GSE246315_ABref_P8','GSE246315','AB_minus_reference','author IL7R-naive',8,'restricted_discovery853_827_evaluable',
        D2+'/remote/analysis/P8/rank_input.csv','source_symbol',D2+'/remote/analysis/P8/all41.csv','padj_all','leadingEdge',
        P2+'/remote_final/analysis/P8/patient_deltas.csv','',P2+'/input/all_counts.csv.gz')
    add('GSE314596_ABref_P16','GSE314596','AB_minus_reference','cluster6 naive/Tcm-like',16,'restricted_discovery853_763_evaluable',
        D3+'/remote/programs/P16/rank_input.csv','source_symbol',D3+'/remote/programs/P16/all41.csv','padj_all','leadingEdge',
        D3+'/remote/de/P16/patient_deltas.csv','',D3+'/remote/pseudobulk/P16_full_counts.csv.gz')
    for branch,n in [('TR_Tcm',8),('TR_Tcm_depth',8),('TR_naive',6),('TR_CCR7',13)]:
        add('GSE314596_'+branch,'GSE314596','AB_minus_nonAB_protein_gate',branch,n,'full_branch_tested_nondefinition',
          PB+'/tables/'+branch+'_full_rank.csv','feature_id',PB+'/tables/'+branch+'_all41.csv','q_BH_all','leading_edge',
          PB+'/tables/'+branch+'_patient_deltas.csv',PB+'/'+branch+'_model.rds',PB+'/'+branch.replace('_depth','')+'_pseudobulk.rds')
    add('GSE314596_AminusB','GSE314596','A_minus_B','cluster6 naive/Tcm-like',16,'full_branch_tested_nondefinition',
      AB+'/tables/GSEA_full_rank.csv','feature_id',AB+'/tables/all41_programs.csv','q_BH_all','leading_edge',
      AB+'/tables/patient_deltas_all_tested.csv',AB+'/model_artifact.rds',AB+'/tables/all33538_pseudobulk_counts.csv.gz')
    add('GSE246315_AminusB','GSE246315','A_minus_B','author IL7R-naive',11,'full_unique_symbol_nondefinition_1564_of1565',
      MV+'/tables/GSE246315_fixed41_rank.csv','gene',MV+'/tables/GSE246315_fixed41_programs.csv','q_BH','leading_edge',
      MV+'/tables/GSE246315_patient_deltas.csv',MV+'/GSE246315_model_artifact.rds',MV+'/inputs/GSE246315_pseudobulk.csv.gz')
    add('GSE314596_AminusB_depth','GSE314596','A_minus_B','cluster6 naive/Tcm-like depth adjusted',16,'full_branch_tested_nondefinition',
      MV+'/tables/depth_fixed41_rank.csv','gene',MV+'/tables/depth_fixed41_programs.csv','q_BH','leading_edge',
      AB+'/tables/patient_deltas_all_tested.csv',MV+'/depth_model_artifact.rds',AB+'/tables/all33538_pseudobulk_counts.csv.gz')
    for s in specs:
        if s['analysis_id']=='GSE246315_AminusB':
            s['feature_mapping_path']=MV+'/tables/GSE246315_all_tested_gene_effects.csv'
            read(s['feature_mapping_path'])
    (HERE/'ANALYSIS_CATALOG.json').write_text(json.dumps(specs,indent=2)+'\n',encoding='utf-8')
    inventory=[]; results=[]; members=[]; coverage=[]; delta_schema=[]
    for s in specs:
        for kind in ['rank','program','delta','model','counts']:
            rel=s[kind+'_path']; p=ROOT/rel if rel else None
            available=bool(rel and p.is_file())
            inventory.append({**{k:s[k] for k in ['analysis_id','cohort','contrast','background','patient_pairs','rank_scope']},
              'input_type':kind,'path':rel,'available_local':available,'bytes':p.stat().st_size if available else '',
              'inspection':'existence_only_not_deserialized' if kind in ['model','counts'] else 'CSV_read_and_hashed' if available else 'not_located',
              'limitation':('No local saved model located in reviewed task outputs; do not claim unavailable remotely' if not rel else
                'Unadjusted descriptive logCPM differences, including depth branch' if kind=='delta' else '')})
        r=read(s['rank_path']); lookup={x[s['symbol_column']]:x for x in r}; assert len(lookup)==len(r)
        programs=read(s['program_path']); by={x['pathway']:x for x in programs}; g=by[G]
        # Header names are deliberately checked rather than silently substituting q.
        assert s['q_column'] in g and s['leading_edge_column'] in g, s
        leads=set(g[s['leading_edge_column']].split(';'))
        for pathway in [G,A]:
            row=by.get(pathway)
            results.append(dict(analysis_id=s['analysis_id'],contrast=s['contrast'],background=s['background'],patient_pairs=s['patient_pairs'],
              rank_scope=s['rank_scope'],rank_n=len(r),pathway=pathway,status='EXISTING_RESULT' if row else 'NOT_IN_FROZEN41_NOT_TESTED',
              NES=row.get('NES','') if row else '',P=row.get('pval','') if row else '',
              q_original_family=row.get(s['q_column'],'') if row else '',q_field=s['q_column'],
              covered_n=row.get('size','') if row else len(al&lookup.keys()),leading_edge=row.get(s['leading_edge_column'],'') if row else '',source=s['program_path']))
        for name,genes in splits.items():
            hit=set(genes)&lookup.keys()
            coverage.append(dict(analysis_id=s['analysis_id'],contrast=s['contrast'],rank_scope=s['rank_scope'],rank_n=len(r),
              proposed_set=name,defined_n=len(genes),covered_n=len(hit),covered_members=';'.join(sorted(hit)),
              status='INSUFFICIENT_LT5' if len(hit)<5 else 'LOW_COVERAGE_5_9' if len(hit)<10 else 'GE10_NOT_MECHANISM_PROOF',
              new_GSEA_run=False))
        # Full union including uncovered members avoids selective leading-edge reporting.
        for gene in sorted(gs|al):
            rr=lookup.get(gene)
            members.append(dict(analysis_id=s['analysis_id'],contrast=s['contrast'],gene=gene,in_gamma=gene in gs,in_alpha=gene in al,
              membership='shared' if gene in gs&al else 'gamma_not_alpha' if gene in gs else 'alpha_not_gamma',
              in_rank=rr is not None,logFC_existing=rr['logFC'] if rr else '',gamma_leading_edge_existing=gene in leads,
              existing41_memberships=';'.join(k for k,v in sets.items() if gene in v),rank_scope=s['rank_scope'],source=s['rank_path']))
        dd=read(s['delta_path'])
        delta_schema.append(dict(analysis_id=s['analysis_id'],contrast=s['contrast'],path=s['delta_path'],rows=len(dd),
            columns=';'.join(dd[0]),note='Raw paired logCPM descriptive differences; depth branches reuse unadjusted values'))
    write('INPUT_INVENTORY.csv',inventory)
    write('EXISTING_IFN_RESULTS.csv',results)
    write('IFN_MEMBER_INVENTORY.csv',members)
    write('PROPOSED_SET_COVERAGE.csv',coverage)
    write('PATIENT_DELTA_SCHEMA.csv',delta_schema)
    ledger={x['feature_id']:x for x in read(PB+'/tables/TR_Tcm_all33538_ledger.csv')}
    nodes=[]
    for gene in ['IFNG','IFNGR1','IFNGR2','IFNAR1','IFNAR2','JAK1','JAK2','TYK2','STAT1','STAT2','IRF1','IRF9','IRF7','STAT3']:
        x=ledger.get(gene,{})
        nodes.append(dict(gene=gene,present_in_raw_feature_ledger=bool(x),filter_pass=x.get('filter_pass',''),definition25=x.get('definition25',''),
          tested=x.get('tested',''),status='EXISTING_LEDGER_ONLY_NOT_ACTIVITY_OR_PROTEIN',source=PB+'/tables/TR_Tcm_all33538_ledger.csv'))
    write('RECEPTOR_NODE_AVAILABILITY.csv',nodes)
    raw_paths=[PB+'/inputs/raw_RNA_counts.rds']
    raw_paths += [str(p.relative_to(ROOT)).replace('\\','/') for p in sorted((ROOT/'results/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01_v1/run01/patients').glob('*/entry_full_raw_counts.npz'))]
    write('RAW_COUNTS_LOCATIONS.csv',[dict(path=r,available_local=(ROOT/r).is_file(),bytes=(ROOT/r).stat().st_size,
      inspection='EXISTENCE_ONLY_NO_DESERIALIZATION_NO_NEW_HASH',note='Frozen cached full RNA counts; original identity receipt must be reused before future formal read') for r in raw_paths])
    # A pre-existing alpha result uses another Hallmark release and algorithm/family.
    other='results/tables/HUMAN-GSE253903-RESTRICTED-PATHWAY-ANALYSIS-01_Hallmark_complete_enrichment_v1.csv'
    write('GSE253903_OLDER_HALLMARK_IFN_SEPARATE.csv',[x for x in read(other) if x['term'] in [G,A]])
    for s in SOURCES.values():
        s['sha256_after']=sha(ROOT/s['path']);s['unchanged']=s['sha256_before']==s['sha256_after'];assert s['unchanged']
    write('SOURCE_MANIFEST.csv',list(SOURCES.values()))
    (HERE/'INVENTORY_RECEIPT.json').write_text(json.dumps(dict(status='PASS',time_utc=datetime.now(timezone.utc).isoformat(),
      python=sys.version,real_data_models_run=0,real_data_GSEA_run=0,large_objects_deserialized=0,
      existing_table_read_count=len(SOURCES),source_files_unchanged=True,analyses=len(specs),
      frozen41_has_alpha=False,gamma_same_as_cached_v751=True),indent=2)+'\n',encoding='utf-8')
    print(json.dumps(dict(analyses=len(specs),read_sources=len(SOURCES),status='READ_ONLY_INVENTORY_PASS')))

if __name__=='__main__': main()
