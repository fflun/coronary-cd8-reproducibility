"""Read-only verification of published evidence; no enrichment, DE or RDS access."""
from pathlib import Path
import csv, hashlib, json, math, shutil, sys
from datetime import datetime, timezone
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OLD = 'HUMAN-GSE253903-RESTRICTED-PATHWAY-ANALYSIS-01'
TASK = 'HUMAN-GSE253903-PATHWAY-REVIEW-WRITING-01'
WORK = ROOT/'results/HUMAN_GSE253903_RESTRICTED_PATHWAY_ANALYSIS_01_v1/run01'
OUT = ROOT/'results/HUMAN_GSE253903_PATHWAY_REVIEW_WRITING_01_v1'
TAB = ROOT/'results/tables'
OUT.mkdir(exist_ok=False)
shutil.copy2(ROOT/'PROJECT_CURRENT.md', OUT/'PROJECT_CURRENT.before.md')
checks = []
hashes = []

def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda: f.read(4*1024*1024), b''): h.update(block)
    return h.hexdigest()

def check(name, ok, detail):
    checks.append(dict(check=name, status='PASS' if bool(ok) else 'FAIL', detail=str(detail)))

def table(name): return pd.read_csv(TAB/f'{OLD}_{name}_v1.csv')

def bh(values):
    a = sorted(enumerate(values), key=lambda x: x[1]); result = [0.0]*len(a); last = 1.0
    for j in range(len(a)-1, -1, -1):
        index, p = a[j]; last = min(last, p*len(a)/(j+1)); result[index] = last
    return np.array(result)

def validate_files(rows, label):
    for row in rows:
        p = ROOT/row['path']; present = p.is_file()
        actual = sha(p) if present else 'MISSING'
        ok = present and p.stat().st_size == int(row['bytes']) and actual == row['sha256']
        hashes.append(dict(group=label, path=row['path'], expected_sha256=row['sha256'], actual_sha256=actual, verified=ok))
    entries = [r for r in hashes if r['group'] == label]
    check(label, all(r['verified'] for r in entries), f"{sum(r['verified'] for r in entries)}/{len(entries)} byte/hash match")

manifest_path = TAB/f'{OLD}_output_manifest_v1.csv'
receipt = json.loads((TAB/f'{OLD}_delivery_receipt_v1.json').read_text(encoding='utf-8'))
check('manifest versus sealed receipt', sha(manifest_path) == receipt['manifest_sha256'], sha(manifest_path))
manifest = table('output_manifest'); validate_files(manifest.to_dict('records'), 'pathway published artifacts')
check('artifact count', len(manifest) == receipt['artifacts'] == 287, len(manifest))
protected = json.loads((WORK/'protected_before.json').read_text(encoding='utf-8'))
validate_files(protected, 'prior protected files')
freeze = json.loads((WORK/'design_freeze.json').read_text(encoding='utf-8'))
check('execution taskbook unchanged', sha(ROOT/f'reports/tasks/{OLD}_executor_task_v1.md') == freeze['taskbook_sha256'], freeze['taskbook_sha256'])
check('active sealed log identical', sha(ROOT/f'logs/{OLD}.log') == sha(ROOT/f'logs/{OLD}.log.sealed'), sha(ROOT/f'logs/{OLD}.log'))
mapdf = table('853_gene_ID_mapping_coverage')
check('853 unique mapping and 19 report genes', len(mapdf) == mapdf.feature_id.nunique() == mapdf.submitted_symbol.nunique() == 853 and mapdf.report_flag.sum() == 19, mapdf.report_direction.value_counts().to_dict())
check('no silent ID aliases', not mapdf[['id_changed','symbol_changed','mapping_ambiguity','duplicate_id','duplicate_symbol']].any().any() and mapdf.alias_substitution.eq('NONE').all(), 'exact source ID-symbol mapping')
check('nonmembers retained', (~mapdf.in_any_allowed_set).sum() == 48 and mapdf.retained_in_rank_and_ORA_background.all(), '48 nonmembers retained in 853')
cov = table('gene_set_coverage')
for db, expected in [('Hallmark',(50,28)),('Reactome',(1787,268)),('GO_BP',(7583,893))]:
    t = cov[cov.database == db]
    check(db+' coverage rule', (len(t),int(t.eligible.sum())) == expected and (t.eligible == t.covered_n.between(10,300)).all(), expected)
summary = table('pathway_integrated_adjudication')
long = table('all_run_pathway_stability_long')
check('result keys and rows', len(summary)==1189 and len(long)==10701 and not long.duplicated(['run','database','term']).any(), '1189 main / 10701 run-set rows')
for (run,db), t in long.groupby(['run','database']):
    err = max(abs(bh(t.nominal_p.tolist()) - t.BH_FDR))
    check(f'{run}/{db} existing-P BH arithmetic', err < 1e-12 and t.nominal_p.notna().all(), f'max error {err:.3g}; n={len(t)}')
for row in table('ranking_audit').to_dict('records'):
    r = pd.read_csv(WORK/f"rank_{row['run']}.csv")
    error = max(abs(np.sign(r.logFC)*np.sqrt(r.F)-r.rank_stat))
    check(row['run']+' frozen rank arithmetic', len(r)==853 and set(r.feature_id)==set(mapdf.feature_id) and error<1e-12, f'max error {error:.3g}')
selected = table('figure_selected_primary_pathways')
check('figure selection equals all main Hallmark discoveries', set(selected.term)==set(summary[(summary.database=='Hallmark')&(summary.BH_FDR<.05)].term) and len(selected)==4, selected.term.tolist())
mainrank = pd.read_csv(WORK/'rank_main.csv').set_index('feature_id').rank_stat
sym = mapdf.set_index('feature_id').submitted_symbol.to_dict()
for row in selected.itertuples():
    actual = long[(long.term == row.term)&(long.database == 'Hallmark')].set_index('run')
    l = actual.loc[[f'LOO_{i}' for i in range(1,8)]]; m=actual.loc['main']; s=actual.loc['S1']
    check(row.term+' reported estimates', abs(row.NES-m.NES)<1e-12 and abs(row.BH_FDR-m.BH_FDR)<1e-12 and abs(row.S1_NES-s.NES)<1e-12 and abs(row.S1_BH_FDR-s.BH_FDR)<1e-12, f'main={m.NES}; BH={m.BH_FDR}; S1 BH={s.BH_FDR}')
    same = int((np.sign(l.NES) == np.sign(m.NES)).sum()); significant = int((l.BH_FDR < .05).sum())
    check(row.term+' sensitivity interpretation', same==row.LOO_same_direction_n==7 and significant==row.LOO_BH05_n and np.sign(s.NES)==np.sign(m.NES), f'LOO direction={same}/7; LOO significant={significant}/7')
    ids = m.leading_edge_ids.split(';'); w = abs(mainrank.loc[ids]).sort_values(ascending=False)
    check(row.term+' leading edge and frozen grade', len(ids)==row.leading_edge_n and ';'.join(sym[g] for g in ids)==row.leading_edge_symbols and abs(w.iloc[0]/w.sum()-row.leading_edge_top1_absrank_share)<1e-12 and row.grade=='ROBUST_DIRECTIONAL_SUPPORT' and len(ids)>=5 and w.iloc[0]/w.sum()<=.5, f'LE={len(ids)}; max share={w.iloc[0]/w.sum():.6f}')
check('only MYC retains depth BH threshold', selected[selected.S1_BH_FDR<.05].term.tolist()==['HALLMARK_MYC_TARGETS_V1'], selected[['term','S1_BH_FDR']].to_dict('records'))
ora = table('auxiliary_ORA')
for (db,direction), t in ora.groupby(['database','direction']):
    check(f'ORA {db}/{direction} scope and existing-P BH', t.universe_n.eq(853).all() and t.input_report_n.eq(4 if direction=='UP' else 15).all() and max(abs(bh(t.nominal_p.tolist())-t.BH_FDR))<1e-12, f'n={len(t)}; BH hits={int((t.BH_FDR<.05).sum())}')
for name in ['numerical_QC_checks','delivery_QC_checks']:
    q=table(name); check(name+' no unclosed failures', not q.status.eq('FAIL').any(), q.status.value_counts().to_dict())
check('no RDS in reviewed file list', not any(str(r['path']).lower().endswith('.rds') for r in hashes), 'No RDS opened; verification uses frozen tables/files only')
pd.DataFrame(checks).to_csv(TAB/f'{TASK}_verification_checks_v1.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(hashes).to_csv(TAB/f'{TASK}_hash_verification_v1.csv',index=False,encoding='utf-8-sig')
result=dict(at=datetime.now(timezone.utc).isoformat(),task=TASK,verification_only=True,new_scientific_analysis=False,checks=len(checks),PASS=sum(x['status']=='PASS' for x in checks),FAIL=sum(x['status']=='FAIL' for x in checks),manifest_sha256=sha(manifest_path),artifact_n=len(manifest),prior_protected_n=len(protected),STATUS_sha256=sha(ROOT/'STATUS.md'),review_taskbook_sha256=sha(ROOT/f'reports/tasks/{TASK}_controller_task_v1.md'))
(OUT/'verification_receipt.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
(ROOT/f'logs/{TASK}_verification_v1.log').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n'+'\n'.join(f"{r['status']} | {r['check']} | {r['detail']}" for r in checks)+'\n',encoding='utf-8')
print(json.dumps(result,ensure_ascii=False)); assert result['FAIL']==0, 'Specific evidence conflict: inspect new verification checks. No original output was changed.'
