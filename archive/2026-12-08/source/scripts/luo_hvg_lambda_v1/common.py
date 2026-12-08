from pathlib import Path
import pandas as pd,numpy as np
root=Path(__file__).resolve().parents[2]; t=root/'results/tables/LUO_HVG_LAMBDA_v1'
b=pd.read_csv(t/'paired_batches.csv');rows=[]
for (c,s,g),z in b.groupby(['target','source','gene']):
    v=z.pivot(index='batch',columns='arm',values='delta').reindex(columns=['baseline','balanced','automatic']).dropna()
    for arm in v:
        rows.append(dict(target=c,source=s,gene=g,arm=arm,common_batches=len(v),median_delta=v[arm].median(),positive=(v[arm]>0).mean()))
pd.DataFrame(rows).to_csv(t/'common_batch_marker_contrast.csv',index=False)
