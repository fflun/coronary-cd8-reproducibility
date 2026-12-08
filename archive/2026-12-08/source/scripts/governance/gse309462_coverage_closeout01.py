"""Delivery integrity only; no expression reads or new scientific computation."""
import csv,json,shutil
from pathlib import Path
import gse309462_panel_coverage01 as m
def main():
    assert len(list((m.OUT/'patients').glob('*/complete.json')))==12
    summary=json.loads((m.OUT/'coverage_summary.json').read_text())
    assert summary['published_barcodes']==115554 and not summary['symptom_statistics_run']
    inventory=json.loads((m.OUT/'archive_inventory.json').read_text())
    assert len({x['archive'] for x in inventory})==12
    # Preserve each completed log, and verify every JSONL line parses.
    logs={}
    for name in ['execution.jsonl','numeric_execution.jsonl']:
        p=m.OUT/name; lines=[json.loads(s) for s in p.read_text(encoding='utf-8').splitlines()]
        logs[name]=len(lines); q=m.OUT/(name+'.sealed'); assert not q.exists(); shutil.copy2(p,q); assert m.sha(p)==m.sha(q)
    m.save('closeout_receipt.json',dict(time_utc=m.stamp(),status='COMPLETE / PROVISIONAL COVERAGE ONLY / STOPPED',sample_receipts=12,archive_inventory_complete=True,jsonl_valid_lines=logs,clinical_statistics=False,HLA_effects=False,Tpex_screen=False,previous_scientific_inputs_modified=False))
    targets=list(m.OUT.rglob('*'))+[m.DESIGN,m.ROOT/'reports/HUMAN-GSE309462-MINIMAL-CD8-COVERAGE-01_completion_v1.md']+list((m.ROOT/'scripts/governance').glob('gse309462_*01.py'))
    targets=sorted(set(p for p in targets if p.is_file() and p.name!='output_manifest.json'))
    rows=[dict(path=str(p.relative_to(m.ROOT)),bytes=p.stat().st_size,sha256=m.sha(p)) for p in targets]
    m.save('output_manifest.json',dict(time_utc=m.stamp(),self_excluded=True,files=rows))
    for r in rows:
        p=m.ROOT/r['path']; assert p.stat().st_size==r['bytes'] and m.sha(p)==r['sha256']
    print(json.dumps(dict(manifest_files=len(rows),hash_and_size_match=True,logs=logs)))
if __name__=='__main__': main()
