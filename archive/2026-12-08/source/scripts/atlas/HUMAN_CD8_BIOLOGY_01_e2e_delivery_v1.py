"""Required-output evaluation and synthetic/real-separated final delivery checks."""
from pathlib import Path
import csv,json
from HUMAN_CD8_BIOLOGY_01_e2e_runtime_v1 import package_gate,manifest_for,verify_manifest,sha

def read_csv(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def evaluate(run,mode,process,figure_qa,interpretation_review,manifest):
    run=Path(run)
    if mode=='synthetic':
        paths=['tables/synthetic_tests.csv','tables/new_axis_cell_scores.csv','tables/stratum_function_effects.csv','tables/all_unit_effects.csv','tables/cohort_direction_summary.csv','tables/claim_evidence_table.csv','tables/fixed_robustness.csv','tables/leave_one_unit_out.csv','tables/sensitivity_applicability_prelock.csv','tables/donor_condition_function_description.csv','tables/synthetic_proportions.csv','figures/SYNTHETIC_proportions_qa2.png','figures/SYNTHETIC_unit_effects.png','figures/SYNTHETIC_sensitivity.png','SYNTHETIC_chain_report.md','logs/numerical_receipt.json']
        numeric=json.loads((run/'logs/numerical_receipt.json').read_text(encoding='utf-8'))
        required=[dict(id=p,status='RESULT',exists=(run/p).is_file()) for p in paths]
        checks=dict(numerical_complete=numeric['status']=='SYNTHETIC_NUMERICAL_COMPLETE',RDS_reads_zero=numeric['RDS_reads']==0,real_analysis_false=not numeric['main_invoked'],tests_passed=all(r['passed']=='TRUE' for r in read_csv(run/'tables/synthetic_tests.csv')))
    elif mode=='real':
        contract=json.loads((Path(__file__).parent/'HUMAN_CD8_BIOLOGY_01_e2e_required_outputs_v1.json').read_text(encoding='utf-8'))
        paths=['tables/'+n+'.csv' for n in contract['tables']]+['tables/reused_'+n+'.csv' for n in contract['reused_tables']]+['figures/'+n for n in contract['figures']]+contract['reports']+['logs/'+n for n in contract['logs']]
        required=[dict(id=p,status='RESULT' if (run/p).is_file() else 'NOT_EXECUTED',exists=(run/p).is_file()) for p in paths]
        checks=dict(not_synthetic='e2e_ir1_preflight' not in str(run),numerical_complete=False,input_hashes=False,RDS_pre_post=False)
        if (run/'logs/completion.json').exists():checks['numerical_complete']=json.loads((run/'logs/completion.json').read_text(encoding='utf-8'))['status'].startswith('NUMERICAL_COMPLETE')
        if (run/'tables/input_pre_post.csv').exists():checks['input_hashes']=all(x['sha256']==x['post_sha256'] for x in read_csv(run/'tables/input_pre_post.csv'))
        if (run/'tables/RDS_pre_post.csv').exists():checks['RDS_pre_post']=all(x['pre_sha256']==x['post_sha256']=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634' for x in read_csv(run/'tables/RDS_pre_post.csv'))
    else:raise ValueError('UNKNOWN_PACKAGE_MODE')
    checks.update(figure_visual_QA=bool(figure_qa.get('pass')),interpretation_review=bool(interpretation_review.get('pass')),manifest_verified=verify_manifest(run,manifest))
    # A passing QA receipt is bound to the files inspected, not merely a boolean.
    for entry in figure_qa.get('file_hashes',[]):
        checks['figure_visual_QA'] &= (run/entry['path']).is_file() and sha(run/entry['path'])==entry['sha256']
    checks['figure_visual_QA'] &= bool(figure_qa.get('file_hashes'))
    for entry in interpretation_review.get('file_hashes',[]):
        checks['interpretation_review'] &= (run/entry['path']).is_file() and sha(run/entry['path'])==entry['sha256']
    checks['interpretation_review'] &= bool(interpretation_review.get('file_hashes'))
    return package_gate(mode,process,required,checks),required
