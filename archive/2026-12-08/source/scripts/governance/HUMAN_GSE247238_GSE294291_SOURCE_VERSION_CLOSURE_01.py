"""Metadata/source-code audit only. Never runs author analysis or reads expression."""
from pathlib import Path
import argparse, base64, csv, datetime, hashlib, importlib.util, json, re, sys

ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE247238-GSE294291-SOURCE-VERSION-CLOSURE-01'
RUN=ROOT/'results/HUMAN_GSE247238_GSE294291_SOURCE_VERSION_CLOSURE_01_v1'
PRIOR=ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1'
RUN.mkdir(exist_ok=True)
spec=importlib.util.spec_from_file_location('prior_audit',ROOT/'scripts/governance/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01.py')
prev=importlib.util.module_from_spec(spec); spec.loader.exec_module(prev)
prev.LOG=RUN/'execution.jsonl'
event=prev.event; digest=prev.digest; jwrite=prev.jwrite; csvwrite=prev.csvwrite

def init():
    import pandas, requests
    assert pandas.DataFrame({'patient':['CAR1','CAR1'],'tissue':['H','D']}).duplicated(['patient','tissue']).sum()==0
    files=[ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md',ROOT/'AGENTS.md',
           ROOT/'reports/HUMAN-GSE247238-GSE294291-PAIRED-CD8-FEASIBILITY-01_review_v1.md',
           ROOT/'results/tables/HUMAN-GSE247238-GSE294291-PAIRED-CD8-FEASIBILITY-01_output_manifest_v1.csv']
    files+=list(PRIOR.glob('*.csv'))+[PRIOR/'verification_summary.json',PRIOR/'environment_receipt.json']
    rows=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=digest(p)) for p in files]
    out=RUN/'input_protection.json'
    if out.exists(): assert json.loads(out.read_text(encoding='utf-8'))==rows
    else: jwrite(out,rows)
    event('METADATA_PREFLIGHT_PASS',python=sys.version,pandas=pandas.__version__,requests=requests.__version__,protected=len(rows),expression_read=False)

def fetch_code():
    tree=json.loads((PRIOR/'sources/author_github_tree.json').read_text())
    wanted=['README.md','scrna_analysis/alignment_code/run_cellranger_count.sh',
            'scrna_analysis/alignment_code/run_cellranger_mkref.sh','scrna_analysis/ath_4_doublet_detection.Rmd',
            'scrna_analysis/reproducing_main_figures/ath_rep_11_sc_bulk_celltype_proportions.ipynb',
            'scrna_analysis/reproducing_main_figures/ath_rep_9_manual_annotation.ipynb']
    for path in wanted:
        row=next(t for t in tree['tree'] if t['path']==path)
        dest=RUN/'sources/author_code'/Path(path).name
        blob=prev.fetch(row['url'],Path(str(dest)+'.blob.json'))
        data=base64.b64decode(json.loads(blob.read_text())['content'])
        assert len(data)==row['size'] and hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==row['sha']
        if dest.exists(): assert dest.read_bytes()==data
        else: dest.write_bytes(data)
        if path.endswith('.ipynb'):
            nb=json.loads(data)
            source='\n\n'.join(f'## cell {i}\n'+''.join(c['source']) for i,c in enumerate(nb['cells']))
            Path(str(dest)+'.source.txt').write_text(source,encoding='utf-8')
            outputs=[]
            for i,c in enumerate(nb['cells']):
                for o in c.get('outputs',[]):
                    s=o.get('text',o.get('data',{}).get('text/plain',[]))
                    if s: outputs.append(f'## cell {i}\n'+''.join(s))
            Path(str(dest)+'.outputs.txt').write_text('\n\n'.join(outputs),encoding='utf-8')
        event('CODE_SAVED_NOT_EXECUTED',path=path,git_blob_sha=row['sha'],sha256=digest(dest))

def ena():
    from urllib.parse import urlencode
    fields=['study_accession','sample_accession','experiment_accession','run_accession','secondary_sample_accession','sample_alias','sample_title','experiment_alias','experiment_title','library_name','library_strategy','instrument_model','fastq_ftp']
    for study in ['PRJNA1036676','PRJNA1248935']:
        url='https://www.ebi.ac.uk/ena/portal/api/filereport?'+urlencode(dict(accession=study,result='read_run',fields=','.join(fields),format='tsv'))
        p=prev.fetch(url,RUN/'sources'/f'{study}_ena_run_metadata.tsv')
        import pandas as pd
        d=pd.read_csv(p,sep='\t'); assert len(d)>0 and set(fields)<=set(d)
        event('ENA_METADATA_ONLY',study=study,rows=len(d),runs=d.run_accession.nunique(),experiments=d.experiment_accession.nunique(),samples=d.sample_accession.nunique(),fastq_downloaded=False)

def small_source_probe():
    # One ambiguous specimen: determine whether public experiment/sample XML supplies the missing tissue key.
    for accession in ['SRX22405449','SAMN38149147']:
        prev.fetch(f'https://www.ebi.ac.uk/ena/browser/api/xml/{accession}', RUN/'sources'/f'{accession}.xml')
    prev.fetch('https://www.nature.com/articles/s41467-025-67679-4',RUN/'sources/article.html')

def submitted_metadata():
    url='https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRX22405449&result=read_run&fields=run_accession,submitted_ftp,submitted_md5,submitted_bytes,submitted_format'
    prev.fetch(url,RUN/'sources/SRX22405449_submitted_file_metadata.tsv')

def reconcile():
    import pandas as pd
    tables=ROOT/'results/tables'
    prefix='HUMAN-GSE247238-GSE294291-PAIRED-CD8-FEASIBILITY-01_'
    geo=pd.read_csv(tables/(prefix+'geo_library_register_v1.csv'))
    ena=pd.concat([pd.read_csv(p,sep='\t') for p in sorted((RUN/'sources').glob('*_ena_run_metadata.tsv'))],ignore_index=True)
    assert len(ena)==118 and ena.run_accession.is_unique
    geo['experiment_accession']=geo.relations.str.extract(r'(SRX\d+)')
    geo['geo_biosample']=geo.relations.str.extract(r'(SAMN\d+)')
    joined=ena.merge(geo,on='experiment_accession',how='outer',validate='many_to_one',indicator=True)
    assert joined._merge.eq('both').all()
    assert joined.sample_alias.eq(joined.gsm).all() and joined.sample_title.eq(joined.title).all()
    assert joined[['sample_accession','secondary_sample_accession']].eq(joined.geo_biosample,axis=0).any(axis=1).all()
    runcols=['gse','patient','gsm','title','tissue_piece_code','geo_biosample','experiment_accession','run_accession','sample_accession','secondary_sample_accession','library_name','library_strategy','instrument_model']
    runs=joined[runcols].sort_values(['patient','gsm','run_accession'])
    runs['tissue_condition_from_GEO_ENA']='NOT_EXPLICIT'
    runs['unit_role']='TECHNICAL_RUN_WITHIN_GSM_NOT_INDEPENDENT_PATIENT'
    runs.to_csv(RUN/'geo_ena_run_crosswalk.csv',index=False,encoding='utf-8-sig')
    lib=runs.groupby(['gse','patient','gsm','title','tissue_piece_code','geo_biosample','experiment_accession'],as_index=False).agg(n_runs=('run_accession','nunique'),run_accessions=('run_accession',lambda x:';'.join(x)),instrument_model=('instrument_model',lambda x:';'.join(sorted(set(x)))))
    assert len(lib)==33 and lib.gsm.is_unique
    lib['patient_link']='EXPLICIT_CAR_LABEL_CONCORDANT_GEO_ENA'
    lib['GSM_to_Control_Plaque']='UNCONFIRMED_FROM_REPOSITORY_METADATA'
    lib['technical_run_subtype']='NOT_ASSUMED_LANE_VS_RESEQUENCING'
    lib.to_csv(RUN/'gsm_library_crosswalk.csv',index=False,encoding='utf-8-sig')
    obs=pd.read_csv(PRIOR/'author_obs.csv'); assert len(obs)==14641 and obs._index.is_unique
    assert obs.original_sample.eq(obs.patient+'_'+obs.condition).all()
    for key in ['patient','condition','batch','preparation_kit','seq_facility']:
        assert obs.groupby('original_sample')[key].nunique(dropna=False).eq(1).all()
    tissue=pd.read_csv(tables/(prefix+'patient_tissue_coverage_v1.csv'))
    bridge=pd.read_csv(tables/(prefix+'patient_tissue_GSM_bridge_v1.csv'))
    tissue=tissue.merge(bridge[['original_sample','gsm_supported_candidate','mapping_status','exact_cell_level_GSM_link_certified']],on='original_sample',validate='one_to_one')
    tissue=tissue.merge(lib[['gsm','experiment_accession','n_runs','run_accessions']],left_on='gsm_supported_candidate',right_on='gsm',how='left',validate='many_to_one')
    # These run fields inherit only the barcode-supported candidate bridge, not certification.
    tissue['run_bridge_status']=tissue.gsm_supported_candidate.notna().map({True:'CONDITIONAL_ON_UNCERTIFIED_BARCODE_SAMPLE_LINK',False:'NA_UNRESOLVED'})
    tissue['author_metadata_patient_tissue_status']='ACCEPTED_FOR_VERSION_BOUND_REUSE_NOT_RAW_PROVENANCE_CERTIFICATION'
    tissue['sample_join_key']='original_sample;cell_key=original_sample+original_author_cell_id'
    tissue.to_csv(RUN/'author_tissue_source_decision.csv',index=False,encoding='utf-8-sig')
    paired=pd.read_csv(tables/(prefix+'patient_paired_coverage_v1.csv'))
    rows=[]
    for r in paired.to_dict('records'):
        p=r['patient']; t=tissue[tissue.patient.eq(p)]
        both=bool(r['paired_tissues'])
        r['barcode_supported_both_sides']=bool(both and t.gsm_supported_candidate.notna().all())
        r['same_recorded_batch']=bool(both and t.batch.nunique()==1)
        r['author_CD8_both_ge20']=bool(both and r['pair_min_CD8']>=20)
        r['author_CD8_both_ge50']=bool(both and r['pair_min_CD8']>=50)
        r['all_author_metadata_route']='ELIGIBLE_FOR_ENTRY_REVIEW' if both else 'UNPAIRED_ENTRY_ONLY'
        r['paired_analysis_now']='NOT_AUTHORIZED_CORE_AND_STATE_NOT_FROZEN'
        r['clinical_stability_use']='NOT_AUTHORIZED_CODE_POLARITY_CONFLICT'
        rows.append(r)
    p=pd.DataFrame(rows); p.to_csv(RUN/'paired_design_coverage.csv',index=False,encoding='utf-8-sig')
    plotting=(RUN/'sources/author_code/ath_rep_11_sc_bulk_celltype_proportions.ipynb.outputs.txt').read_text(encoding='utf-8')
    assert 'Length: 31' in plotting and 'Categories (31' in plotting
    code=(RUN/'sources/author_code/run_cellranger_count.sh').read_text(encoding='utf-8')
    assert '--include-introns=false' in code
    oldcode=(PRIOR/'sources/author_code/ath_9_manual_annotation.ipynb.source.txt').read_text(encoding='utf-8')
    newcode=(RUN/'sources/author_code/ath_rep_11_sc_bulk_celltype_proportions.ipynb.source.txt').read_text(encoding='utf-8')
    assert "{r'+':'unstable',r'-':'stable'}" in oldcode and "{'+':'stable','-':'unstable'}" in newcode
    tree=json.loads((PRIOR/'sources/author_github_tree.json').read_text())
    xls=[x['path'] for x in tree['tree'] if x['path'].lower().endswith(('.xlsx','.xls'))]
    jwrite(RUN/'samplemap_inventory.json',dict(tree_sha=tree['sha'],tree_truncated=tree['truncated'],excel_files=xls,referenced_missing=['Sample_Names_050823.xlsx','ScSeq_Patinfo1-17_toextern_18062024_NS-MVB.xlsx']))
    summary=dict(utc=prev.now(),geo_gsm=len(lib),experiments=lib.experiment_accession.nunique(),technical_runs=len(runs),patients=lib.patient.nunique(),author_samples=len(tissue),
       author_CD8=int(tissue.n_author_CD8.sum()),author_T=int(tissue.n_T.sum()),author_cells=int(tissue.n_all.sum()),
       barcode_supported_sample_links=int(tissue.gsm_supported_candidate.notna().sum()),unresolved_sample_links=int(tissue.gsm_supported_candidate.isna().sum()),exact_GSM_cell_link_certified=0,
       paired_patients=int(p.paired_tissues.sum()),author_CD8_ge20_pairs=int(p.author_CD8_both_ge20.sum()),author_CD8_ge50_pairs=int(p.author_CD8_both_ge50.sum()),
       source_supported_ge20_pairs=p.loc[p.author_CD8_both_ge20 & p.barcode_supported_both_sides,'patient'].tolist(),
       samebatch_ge20_pairs=p.loc[p.author_CD8_both_ge20 & p.same_recorded_batch,'patient'].tolist(),
       source_supported_samebatch_ge20_pairs=p.loc[p.author_CD8_both_ge20 & p.barcode_supported_both_sides & p.same_recorded_batch,'patient'].tolist(),
       plot_saved_n_samples=31,expression_read=False,entry_created=False,state_analysis_started=False,DE_started=False)
    assert summary['author_CD8']==1894 and summary['author_T']==4401 and summary['barcode_supported_sample_links']==24
    assert summary['unresolved_sample_links']==9 and summary['author_CD8_ge20_pairs']==10
    jwrite(RUN/'reconciliation_summary.json',summary)
    for fname in ['geo_ena_run_crosswalk','gsm_library_crosswalk','author_tissue_source_decision','paired_design_coverage']:
        (tables/f'{TASK}_{fname}_v1.csv').write_bytes((RUN/f'{fname}.csv').read_bytes())
    event('SOURCE_RECONCILIATION_COMPLETE',**summary)

def package():
    import pandas as pd, shutil
    future='HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01'
    tables=ROOT/'results/tables'
    report=ROOT/'reports'/f'{TASK}_review_v1.md'
    book=ROOT/'reports/tasks'/f'{future}_executor_task_v1.md'
    program=ROOT/'reports/tasks'/f'{future}_program_specification_v1.json'
    spec=json.loads(program.read_text(encoding='utf-8'))
    gene=pd.read_csv(PRIOR/'gene_key_audit.csv'); assert gene.symbol.is_unique
    # Gene presence is a schema check only: no expression values or phenotype selection.
    schema=[]
    for axis,genes in spec['programs'].items():
        for g in genes:
            hit=gene[gene.symbol.eq(g)]
            schema.append(dict(program=axis,gene=g,present_in_feature_schema=bool(len(hit)),ensembl_id=hit.ensembl_id.iloc[0] if len(hit) else None,expression_detection='NOT_EVALUATED'))
    pd.DataFrame(schema).to_csv(tables/f'{TASK}_planned_program_schema_v1.csv',index=False,encoding='utf-8-sig')
    oldmanifest=pd.read_csv(tables/'HUMAN-GSE247238-GSE294291-PAIRED-CD8-FEASIBILITY-01_output_manifest_v1.csv')
    oldrows=[]
    for r in oldmanifest.to_dict('records'):
        p=ROOT/r['path']; ok=p.exists() and p.stat().st_size==r['bytes'] and digest(p)==r['sha256']
        oldrows.append(dict(path=r['path'],preexisting_manifest_integrity=ok))
    assert all(x['preexisting_manifest_integrity'] for x in oldrows)
    csvwrite(RUN/'prior_manifest_verification.csv',oldrows)
    pre=json.loads((RUN/'input_protection.json').read_text(encoding='utf-8'))
    post=[dict(**r,post_sha256=digest(ROOT/r['path']),same=digest(ROOT/r['path'])==r['sha256']) for r in pre]
    assert all(x['same'] for x in post)
    csvwrite(tables/f'{TASK}_input_integrity_v1.csv',post)
    h5ads=list((PRIOR/'sources/unpacked').rglob('*.h5ad')); assert len(h5ads)==1
    h5=h5ads[0]; assert digest(h5)==spec['source_h5ad_sha256']
    issues=[
      ('S01','GEO_GSM_SRX_BioSample_run_patient','CLOSED_AT_REPOSITORY_LEVEL','33 GSM;33 experiments;118 distinct runs;17 CAR IDs;all joins concordant','Raw technical runs not independent patients','geo_ena_run_crosswalk.csv'),
      ('S02','author_patient_tissue','ACCEPTED_VERSION_BOUND','33 explicit original_sample;17 patient;16 pairs','Not raw-cell GSM certification','author_tissue_source_decision.csv'),
      ('S03','GSM_to_author_tissue','PARTIAL_UNRESOLVED','24 barcode-supported;9 unresolved;0 certified exact cell links','No Seq1/Seq2 or demographic guessing','author_tissue_source_decision.csv'),
      ('V01','31_plot_vs_33_release','SNAPSHOT_DIFFERENCE_DOCUMENTED_REASON_UNRESOLVED','Saved Figure2 notebook output Length31;released object33','No forced deletion;not exact figure reproduction','sources/author_code/ath_rep_11_sc_bulk_celltype_proportions.ipynb.outputs.txt:55-58'),
      ('V02','reference_version','VERSION_LOCKED_NOT_NUMERICAL_EQUIVALENCE','GEO earlier version;Zenodo v44 declared','Use one hashed object;no count mixing','sources/author_code/run_cellranger_mkref.sh'),
      ('V03','intron_flag','RUN_RECIPE_UNRESOLVED','Paper/release with_intron;public shell include-introns=false','No claim of independently confirmed alignment command','sources/author_code/run_cellranger_count.sh'),
      ('V04','doublet_class_vs_score','POLICY_DIFFERENCE_DOCUMENTED','Paper score<=0.5;code class!=doublet;241 author CD8 score>0.5','No automatic deletion;flag and planned sensitivity','prior ath_5_QC source plus author_obs.csv'),
      ('V05','clinical_stability','CODE_POLARITY_CONFLICT_QUARANTINED','Opposite +/- mappings in two notebooks;Zenodo explicit correction','No symptoms/stability analysis;no original metadata overwrite','sources/author_code/ath_rep_11_sc_bulk_celltype_proportions.ipynb.source.txt'),
      ('V06','high_low_celltype_dictionary','DOCUMENTATION_INTERPRETATION_RESOLVED','Dictionary descriptions reversed;actual enumeration unambiguous','Preserve field values;author labels not project-certified','prior author_obs.csv and scRNA_data_column_descriptions.md'),
      ('S04','technical_batch','PAIRED_COVARIATE_LIMITATION','CAR11/16/17 cross-batch tissue pairs','Same-batch sensitivity;not identity conflict','paired_design_coverage.csv')]
    csvwrite(tables/f'{TASK}_version_adjudication_v1.csv',[dict(issue_id=x[0],issue=x[1],decision=x[2],evidence=x[3],use_boundary=x[4],evidence_file=x[5]) for x in issues])
    summ=json.loads((RUN/'reconciliation_summary.json').read_text())
    qc=[
      ('old_package_integrity',all(r['preexisting_manifest_integrity'] for r in oldrows),f"{len(oldrows)}/{len(oldrows)} unchanged"),
      ('protected_inputs',all(r['same'] for r in post),f"{len(post)}/{len(post)} unchanged"),
      ('repository_crosswalk',summ['geo_gsm']==33 and summ['technical_runs']==118,'GSM/SRX/BioSample/title concordant'),
      ('author_key_grain',summ['author_samples']==33 and summ['patients']==17,'33 tissues /17 patients'),
      ('no_expression_analysis',summ['expression_read']==False and summ['state_analysis_started']==False,'metadata/source-code only'),
      ('design_not_execution',spec['execution_authorized']==False,'No task dispatched'),
      ('GSM_tissue_limit','WARN','9 unresolved;24 supportive not exact'),
      ('release_recipe_limit','WARN','31/33;intron;doublet policy remain qualified'),
      ('clinical_variable_scope','WARN','Stability polarity conflict quarantined'),
      ('coverage_not_core','WARN','1894 author labels only;core remains NOT_CREATED')]
    csvwrite(tables/f'{TASK}_qc_checks_v1.csv',[dict(check_id=k,status=v if isinstance(v,str) else ('PASS' if v else 'FAIL'),evidence=d) for k,v,d in qc])
    inputs=[h5,PRIOR/'author_obs.csv',PRIOR/'gene_key_audit.csv',PRIOR/'environment_receipt.json',
      tables/'HUMAN-GSE247238-GSE294291-PAIRED-CD8-FEASIBILITY-01_count_layer_audit_v1.csv',report,
      tables/f'{TASK}_author_tissue_source_decision_v1.csv',tables/f'{TASK}_paired_design_coverage_v1.csv',program]
    frozen=dict(task=future,version='v1',frozen_at_utc=prev.now(),status='DESIGN_FROZEN_NOT_DISPATCHED_NOT_STARTED',execution_authorized=False,
      book=dict(path=str(book),bytes=book.stat().st_size,sha256=digest(book)),
      program=dict(path=str(program),bytes=program.stat().st_size,sha256=digest(program)),
      inputs=[dict(path=str(p),bytes=p.stat().st_size,sha256=digest(p)) for p in inputs],
      authority_decision='AUTHOR_RELEASE_METADATA_ACCEPTED_FOR_VERSION_BOUND_ENTRY_REVIEW;RAW_GSM_PROVENANCE_NOT_FULLY_CERTIFIED',
      next_suggested_authorization='M0_PLUS_PHASE_A_ONLY',stopping_point='RETURN_TO_CONTROLLER_BEFORE_PHASE_B_C')
    jwrite(tables/f'{future}_design_freeze_v1.json',frozen)
    # A small runnable inspector reuses produced tables; it does not repeat source fetches or expression work.
    cell="from pathlib import Path\nimport pandas as pd, json\nrun=Path.cwd()\nassert (run/'reconciliation_summary.json').exists(), 'Open in source-version audit run directory'\nsummary=json.loads((run/'reconciliation_summary.json').read_text())\ndisplay(pd.DataFrame([summary]))\ndisplay(pd.read_csv(run/'paired_design_coverage.csv'))\n"
    notebook=dict(nbformat=4,nbformat_minor=5,metadata=dict(kernelspec=dict(display_name='Python 3',language='python',name='python3')),cells=[dict(cell_type='markdown',id='scope',metadata={},source=['Metadata-only receipt inspector. No matrix reading, gene scoring, clustering or DE.']),dict(cell_type='code',id='inspect',metadata={},execution_count=None,outputs=[],source=cell.splitlines(keepends=True))])
    jwrite(RUN/'source_review_inspector.ipynb',notebook)
    receipt=dict(schemaVersion=1,items=[
       dict(id='source-closure',title='患者、组织和测序run分别登记',queries=[dict(id='repository-author-bridge',source=dict(label='GEO/ENA与作者发布metadata',files=['geo_ena_run_crosswalk.csv','author_tissue_source_decision.csv'],links=[dict(label='作者数据发布',url='https://zenodo.org/records/17520898'),dict(label='原研究',url='https://www.nature.com/articles/s41467-025-67679-4')],caveats=['9个作者组织键仍无法唯一对应GSM；支持性barcode桥接不是精确逐细胞来源认证。']),rows=[dict(patients=17,author_tissues=33,GSM=33,experiments=33,runs=118)],columns=['patients','author_tissues','GSM','experiments','runs'],preview=dict(kind='aggregate',note='不同粒度的来源计数。',totalRows=1))]),
       dict(id='release-boundary',title='采用固定作者对象；不强行统一旧版本',queries=[dict(id='code-release',summary='31样本作图快照与33样本发布对象分别保留；独立CD8入口及配对方案已设计，尚未执行。',source=dict(label='作者代码与本轮冻结设计',links=[dict(label='作者代码',url='https://github.com/MendenLab/Carotid_artery_plaque')],files=['version_adjudication_v1.csv','CD8-ENTRY-PAIRED-STATE-01_executor_task_v1.md'],caveats=['公开脚本内含子设置和doublet保留标准与论文概述不完全一致。','不筛Tpex、不运行DE、不合并atlas；原始来源重建不宣称完全闭合。']))])])
    jwrite(RUN/'reviewed_sources_receipt.json',receipt)
    event('DESIGN_AND_REVIEW_COMPLETE',taskbook_sha256=frozen['book']['sha256'],program_sha256=frozen['program']['sha256'],old_manifest_verified=len(oldrows),protected_inputs=len(post),future_execution_authorized=False)
    shutil.copyfile(RUN/'execution.jsonl',RUN/'execution.jsonl.sealed')
    files=[p for p in RUN.rglob('*') if p.is_file()]
    files += [report,book,program,Path(__file__).resolve()]
    files += list(tables.glob(f'{TASK}_*_v1.csv'))+[tables/f'{future}_design_freeze_v1.json']
    manifest_path=tables/f'{TASK}_output_manifest_v1.csv'
    files=sorted(set(p for p in files if p!=manifest_path))
    rows=[]
    for p in files:
        n=None
        if p.suffix.lower()=='.csv':
            with p.open(encoding='utf-8-sig',newline='') as f: n=max(0,sum(1 for _ in csv.reader(f))-1)
        rows.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=digest(p),data_rows=n))
    csvwrite(manifest_path,rows)
    assert all((ROOT/r['path']).stat().st_size==r['bytes'] and digest(ROOT/r['path'])==r['sha256'] for r in rows)
    print(json.dumps(dict(taskbook_sha256=frozen['book']['sha256'],manifest_sha256=digest(manifest_path),files=len(rows),execution_authorized=False),indent=2))

if __name__=='__main__':
    a=argparse.ArgumentParser(); a.add_argument('mode',choices=['init','fetch-code','ena','small-source-probe','submitted-metadata','reconcile','package']); x=a.parse_args()
    {'init':init,'fetch-code':fetch_code,'ena':ena,'small-source-probe':small_source_probe,'submitted-metadata':submitted_metadata,'reconcile':reconcile,'package':package}[x.mode]()
