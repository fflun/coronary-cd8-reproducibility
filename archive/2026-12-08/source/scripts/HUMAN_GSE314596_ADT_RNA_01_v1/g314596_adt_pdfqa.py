import fitz,pandas as pd
from g314596_adt_control import W,put
out=W/'visual_QA';out.mkdir(exist_ok=True);rows=[]
for p in sorted((W/'figures').rglob('*.pdf')):
 d=fitz.open(p);rows.append(dict(file=str(p.relative_to(W)),pages=len(d),bytes=p.stat().st_size))
 if p.parent.name=='full_cd8' and p.name.startswith(('08','09','10')):
  pg=1 if p.name.startswith('08') else 5 if p.name.startswith('09') else 1
  d[pg].get_pixmap(matrix=fitz.Matrix(1.4,1.4)).save(out/(p.stem+'_page'+str(pg+1)+'.png'))
 d.close()
pd.DataFrame(rows).to_csv(W/'tables/pdf_inventory.csv',index=False);print(pd.DataFrame(rows).to_string(index=False))
