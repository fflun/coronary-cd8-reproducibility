"""Render figures using validated outputs without repeating scientific fitting."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT/'results/LUO_GSE155512_AUTHOR_v1/run01'
EXPORTS = RUN/'exports'
TABLES = ROOT/'results/tables/LUO_GSE155512_AUTHOR_v1'
FIGURES = ROOT/'results/figures/LUO_GSE155512_AUTHOR_v1'
def read(path):
    return pd.read_csv(path).set_index('barcode')
cfg = json.loads((RUN/'config.json').read_text(encoding='utf-8'))
embedding = read(EXPORTS/'embedding.csv')
md = read(EXPORTS/'metadata.csv').loc[embedding.index]
raw = read(EXPORTS/'marker_counts.csv.gz').loc[embedding.index]
labels = embedding.cluster.astype(str)
samples = md['orig.ident'].astype(str).str.zfill(3)
label_array = labels.to_numpy()
sample_array = samples.to_numpy()
spaces = {'UMAP_PCA10':embedding.iloc[:,1:3].to_numpy()}
marker = pd.read_csv(TABLES/'availability_aware_marker_evidence.csv')
availability = pd.read_json(EXPORTS/'per_input_marker_availability.json')
available_samples = {gene:set(group.loc[group.in_original_matrix,'sample'].str.replace('RPE','',regex=False)) for gene,group in availability.groupby('gene')}
source = Path(__file__).with_name('assess.py').read_text(encoding='utf-8')
render_code = source.split('plt.rcParams.update',1)[1].split('result = dict',1)[0]
exec('plt.rcParams.update'+render_code)
print('Six figures rendered with unavailable features labeled and no numerical refit')
