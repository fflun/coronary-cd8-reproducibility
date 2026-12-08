"""Keep absent source features distinct from observed zero RNA counts."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
EXPORTS = ROOT/'results/LUO_GSE155512_AUTHOR_v1/run01/exports'
TABLES = ROOT/'results/tables/LUO_GSE155512_AUTHOR_v1'
availability = pd.read_json(EXPORTS/'per_input_marker_availability.json')
effects = pd.read_csv(EXPORTS/'author_panel_by_sample.csv.gz',dtype={'sample_batch':str})
effects['sample_batch'] = effects.sample_batch.str.zfill(3)
md = pd.read_csv(EXPORTS/'metadata.csv',dtype={'orig.ident':str}).set_index('barcode')
raw = pd.read_csv(EXPORTS/'marker_counts.csv.gz').set_index('barcode').loc[md.index]
embedding = pd.read_csv(EXPORTS/'embedding.csv').set_index('barcode').loc[md.index]
available = {gene:set(group.loc[group.in_original_matrix,'sample'].str.replace('RPE','',regex=False)) for gene,group in availability.groupby('gene')}
records = []
for row in pd.read_csv(EXPORTS/'author_panel_markers.csv').to_dict('records'):
    gene = row['gene']
    valid_samples = available[gene]
    valid_effects = effects[(effects.cluster==row['cluster'])&(effects.gene==gene)&effects.sample_batch.isin(valid_samples)]
    selected = (embedding.cluster==row['cluster']) & md['orig.ident'].isin(valid_samples)
    detected = float((raw.loc[selected,gene]>0).mean()) if selected.any() else np.nan
    median = float(valid_effects.delta.median()) if len(valid_effects) else np.nan
    positive = float((valid_effects.delta>0).mean()) if len(valid_effects) else np.nan
    records.append(dict(cluster=row['cluster'],gene=gene,cells=row['cells'],matrix_available_samples=len(valid_samples),matched_batches=len(valid_effects),pct_detected=detected,median_delta=median,positive_fraction=positive,descriptive_positive=bool(len(valid_effects)>=3 and median>=.5 and positive>=.75 and detected>=.1),absent_matrix_samples=','.join(sorted({'004','005','006'}-valid_samples)),unit='sample; unavailable features excluded from evidence denominator'))
pd.DataFrame(records).to_csv(TABLES/'availability_aware_marker_evidence.csv',index=False)
print('Marker evidence annotated with source-feature availability; raw R exports retained')
