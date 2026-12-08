from pathlib import Path
import json
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1');p=r/'public_reference_cache/bucket/celldex/monaco_immune/2024-02-26';out={}
for n in ['..manifest','..summary','_bioconductor.json']:
 out[n]=json.loads((p/n).read_text())
(r/'sources/MONACO_PUBLISHER_METADATA.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out))
