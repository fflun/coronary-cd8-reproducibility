"""Render two static descriptive figures from completed tables; no new scores or tests."""
import os,json,time,datetime,hashlib
from pathlib import Path
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01';T=RUN/'tables';F=RUN/'figures'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def read(p):return pd.read_csv(p,float_precision='round_trip')
def csv(name,d):
    with (T/name).open('x',encoding='utf-8',newline='') as f:d.to_csv(f,index=False,na_rep='NA')
def main():
    start=now();wall=time.monotonic()
    paths=[F/'01_existing_STATE_program_distributions.png',F/'02_source_and_ADT_coverage.png']
    assert not any(p.exists() for p in paths)
    d=read(T/'existing_program_cluster_distributions.csv');s=d[d.feature.str.startswith('score_')].copy();assert len(s)==132
    csv('figure01_data.csv',s)
    rev=read(ROOT/'results/tables/atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv').set_index('cluster')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.labelcolor':'#273444','text.color':'#273444'})
    features=list(s.feature.unique());fig,axes=plt.subplots(4,3,figsize=(22,18))
    fig.subplots_adjust(left=.09,right=.975,bottom=.24,top=.92,wspace=.32,hspace=.36)
    for ax,feat in zip(axes.flat,features):
        rows=s[s.feature==feat].sort_values('cluster')
        boxes=[dict(med=r['median'],q1=r.q25,q3=r.q75,whislo=r.minimum,whishi=r.maximum,fliers=[]) for _,r in rows.iterrows()]
        ax.bxp(boxes,positions=range(11),orientation='horizontal',showfliers=False,patch_artist=True,boxprops={'facecolor':'#cedfeb','edgecolor':'#456b83'},medianprops={'color':'#253c4a','linewidth':1.5},whiskerprops={'color':'#657989','linewidth':.8},capprops={'color':'#657989','linewidth':.8})
        ax.set(yticks=range(11),yticklabels=[f'C{cl} (n={int(rev.loc[cl,"n_cells"])})' for cl in range(11)],xlim=(0,1),xticks=[0,.25,.5,.75,1])
        ax.invert_yaxis();ax.set_title(feat.removeprefix('score_').replace('_',' '),fontsize=12,loc='left');ax.grid(axis='x',color='#e7e9eb',linewidth=.6);ax.set_axisbelow(True)
    fig.suptitle('Frozen CD8 clusters: existing STATE program distributions',fontsize=22,x=.09,ha='left',y=.97)
    fig.text(.09,.939,'All 16,323 cells / 11 reviewed clusters. Boxes: IQR; center: median; whiskers: full observed range (not confidence intervals).',fontsize=12)
    fig.text(.09,.19,'Original global-rank program scale (0–1), NOT raw RNA or detection. Score > 0 does not establish expression or identity. No p-values.',fontsize=12)
    labels=[f'C{cl}: {rev.loc[cl,"broad_annotation_reviewed_v1"]} / {rev.loc[cl,"state_reviewed_v1"]}' for cl in range(11)]
    fig.text(.09,.166,'Reviewed labels retained (not re-annotation):\n'+'\n'.join(labels[:6]),va='top',fontsize=10)
    fig.text(.55,.166,'\n'.join(labels[6:]),va='top',fontsize=10)
    fig.text(.09,.03,'Source: atlas_CD8_state01_cell_program_scores.csv → existing_program_cluster_distributions.csv; HUMAN-TPEX-CLUSTER-REVIEW-01 / resume01.\nCanonical RNA extraction unavailable; no pair coexpression or new identity inference is shown.',fontsize=10)
    fig.savefig(paths[0],dpi=140);plt.close(fig)
    source=read(T/'source_and_depth_context.csv').groupby(['cluster','dataset']).n_cells.sum().unstack(fill_value=0).reindex(range(11))
    cov=pd.read_csv(T/'ADT_whole_atlas_existing_coverage.csv',usecols=['barcode','cluster','coverage_status'])
    cov['display_status']=cov.coverage_status.replace({'EXISTING_VALUE_AVAILABLE':'Value available (including zero)','OBSERVED_ZERO':'Value available (including zero)','NOT_EVALUATED_IN_PRIOR_QUERY':'Outside old query: not evaluated','NOT_MAPPED_IN_AUTHORIZED_SOURCE':'Not mapped in authorized source','NO_AUTHORIZED_SOURCE_ROUTE':'No authorized source route'})
    assert cov.groupby('barcode').size().eq(38).all()
    assert cov.groupby('barcode').display_status.nunique().eq(1).all()
    cell=cov.drop_duplicates('barcode');assert len(cell)==16323
    adt=pd.crosstab(cell.cluster,cell.display_status).reindex(range(11))
    assert source.sum(axis=1).eq(adt.sum(axis=1)).all()
    csv('figure02_source_counts.csv',source.rename_axis(columns='dataset').reset_index())
    csv('figure02_ADT_cell_counts.csv',adt.rename_axis(columns='availability').reset_index())
    fig,axes=plt.subplots(1,2,figsize=(23,11));fig.subplots_adjust(left=.31,right=.98,bottom=.19,top=.79,wspace=.22)
    colors=['#497f9b','#d3a04a','#7c8350','#bc7862','#977f91'];hatches=['','//','..','xx','\\\\']
    labels=[f'C{cl}  {rev.loc[cl,"broad_annotation_reviewed_v1"]}\n{rev.loc[cl,"state_reviewed_v1"]}  (n={int(rev.loc[cl,"n_cells"])})' for cl in range(11)]
    order=['Value available (including zero)','Not mapped in authorized source','No authorized source route','Outside old query: not evaluated']
    for ax,tab,title in [(axes[0],source,'Dataset composition'),(axes[1],adt[order],'Existing 19-protein / two-layer coverage')]:
        left=np.zeros(11)
        for j,col in enumerate(tab.columns):
            val=tab[col].to_numpy();ax.barh(range(11),val,left=left,label=col,color=colors[j],edgecolor='white',linewidth=.4,hatch=hatches[j]);left+=val
        ax.set(yticks=range(11),yticklabels=labels if ax is axes[0] else [f'C{cl}' for cl in range(11)],xlim=(0,3100),xlabel='Cells (not independent biological replicates)')
        ax.invert_yaxis();ax.grid(axis='x',color='#e7e9eb',linewidth=.6);ax.set_axisbelow(True);ax.set_title(title,fontsize=15,loc='left',pad=18)
        ax.legend(loc='lower left',bbox_to_anchor=(0,1.075),frameon=False,fontsize=10,ncol=2)
    fig.suptitle('Frozen CD8 atlas: source composition and existing ADT coverage',x=.04,ha='left',y=.98,fontsize=23)
    fig.text(.04,.94,'16,323 unique cells; fixed reviewed partition. Coverage is availability, NOT protein positivity or a new cluster-level comparison.',fontsize=13)
    fig.text(.04,.10,'ADT: 7,149 cells with all 19 × 2 values (including observed zeros); 1,586 not mapped; 2,530 no route; 5,058 outside old query.\nWorking-unit metadata: 13,712 known / 2,611 unknown; unknowns are not treated as donors or fabricated units.\nSource: source_and_depth_context.csv and ADT_whole_atlas_existing_coverage.csv; HUMAN-TPEX-CLUSTER-REVIEW-01 / resume01.\nNo new mapping, normalization, ADT effects, disease analysis or identity upgrade.',fontsize=12,va='top')
    fig.savefig(paths[1],dpi=140);plt.close(fig)
    with (RUN/'logs/figures01_receipt.json').open('x',encoding='utf-8') as f:json.dump(dict(pid=os.getpid(),start=start,end=now(),elapsed=time.monotonic()-wall,figures=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in paths],new_scores=0,new_tests=0,visual_QA='PENDING_MAIN_AGENT_INSPECTION'),f,indent=2)
    print('Two static figures generated from completed tables; visual inspection pending.')
if __name__=='__main__':main()
