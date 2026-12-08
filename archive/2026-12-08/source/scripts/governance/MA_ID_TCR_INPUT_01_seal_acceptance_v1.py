"""Seal Controller partial technical acceptance; no new analysis or authorization."""
from pathlib import Path
import json,hashlib
R=Path(__file__).resolve().parents[2]
paths=['reports/MA-ID-TCR-INPUT-01_controller_acceptance_v1.md',
 'results/tables/MA-ID-TCR-INPUT-01_controller_checks_v1.json',
 'scripts/audit/MA_ID_TCR_INPUT_01_controller_review_v1.py',
 'results/MA_ID_TCR_INPUT_01_v1/run01/output_manifest.csv',
 'results/MA_ID_TCR_INPUT_01_v1/run01/execution_seal.json',
 'results/MA_ID_TCR_INPUT_01_v1/run01/cell_key_crosswalk.csv',
 'results/MA_ID_TCR_INPUT_01_v1/run01/namespace_evidence.csv','STATUS.md']
records=[{'path':s,'bytes':(R/s).stat().st_size,'sha256':hashlib.sha256((R/s).read_bytes()).hexdigest()} for s in paths]
out=R/'results/tables/MA-ID-TCR-INPUT-01_reviewed_freeze_v1.json'
with out.open('x',encoding='utf-8') as f:json.dump({'verdict':'ACCEPTED / INPUT PARTIAL / MAPPING UNRESOLVED','downstream_authorized':False,'scope':'Reviewed technical mapping evidence, not receptor biological certification','artifacts':records},f,indent=2)
print('PARTIAL_ACCEPTANCE_SEALED; downstream_authorized=FALSE')
