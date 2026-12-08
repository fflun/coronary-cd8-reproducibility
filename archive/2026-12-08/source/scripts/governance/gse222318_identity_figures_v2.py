from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[2]/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
t=root/"tables";f=root/"figures";f.mkdir(exist_ok=True)
z=pd.read_csv(t/"IDENTITY_STATE_TCR_JOIN.csv");u=pd.read_csv(t/"EXISTING_T_UMAP.csv");z=z.merge(u,on="cell",validate="one_to_one")
cap="GSE222318 AZ-AT3 | one donor | cells/clones | SingleR 2.12.0, Monaco 2024-02-26; Seurat 5.5.1; STARTRAC 0.1.0 | descriptive"
def save(fig,name):
 fig.text(.01,.01,cap,fontsize=7);fig.tight_layout(rect=(0,.04,1,1))
 for ext in ["png","pdf"]:fig.savefig(f/(name+"."+ext),dpi=180,facecolor="white")
 plt.close(fig)
coords=list(u.columns[1:3]);fig,axs=plt.subplots(1,2,figsize=(13,6))
for ax,key in zip(axs,["identity_status","old_state"]):
 for i,(k,d) in enumerate(z.groupby(key,dropna=False)):
  label="Outside original 1331" if pd.isna(k) else str(k)
  ax.scatter(d[coords[0]],d[coords[1]],s=5,alpha=.65,label=label,color=plt.get_cmap("tab20")(i))
 ax.legend(fontsize=6,markerscale=2,loc="best");ax.set(title=key,xlabel="Existing T UMAP1",ylabel="Existing T UMAP2")
save(fig,"01_identity_existing_umap")
a=z[z.in_original_1331].copy();a["identity_group"]=np.where(a.strict_CD8,"Strict CD8",np.where(a.broad_CD8,"Broad uncertain","Other/unresolved"))
ct=pd.crosstab(a.old_state,a.identity_group);fig,ax=plt.subplots(figsize=(10,6));ct.plot.barh(stacked=True,ax=ax);ax.set(xlabel="RNA cells",ylabel="",title="Original 1331 cells: identity reassessment");save(fig,"02_v1_identity_composition")
m=pd.read_csv(t/"MARKER_COUNTS.csv").merge(z[["cell","old_state","strict_CD8"]],on="cell",validate="one_to_one")
genes=["CD3D","CD3E","TRAC","CD8A","CD8B","RUNX3","CD4","CD40LG","ZBTB7B","TRDC","TRGC1","FCER1G","TCF7","LEF1","CCR7","IL7R","PDCD1","TOX","TIGIT","GZMB","NKG7"]
d=(m.dropna(subset=["old_state"]).groupby("old_state")[genes].agg(lambda x:100*(x>0).mean()))
fig,ax=plt.subplots(figsize=(13,5));im=ax.imshow(d.values,vmin=0,vmax=100,cmap="Blues",aspect="auto");ax.set_xticks(range(len(genes)),genes,rotation=60,ha="right");ax.set_yticks(range(len(d)),d.index);ax.set_title("Raw RNA marker detection (%), original states");fig.colorbar(im,ax=ax,label="% cells detected");save(fig,"03_marker_evidence")
progs=["naive_memory","activation","cytotoxicity","checkpoint","cycling","heat_shock"]
d=z[z.strict_CD8].groupby("reference_state")[[p+"_score" for p in progs]].mean();fig,ax=plt.subplots(figsize=(10,5));im=ax.imshow(d.values,cmap="coolwarm",aspect="auto");ax.set_xticks(range(len(progs)),progs,rotation=35,ha="right");ax.set_yticks(range(len(d)),d.index);ax.set_title("Strict CD8: mean Seurat module scores (descriptive)");fig.colorbar(im,ax=ax,label="Mean module score");save(fig,"04_program_scores")
s=pd.read_csv(t/"SET_SUMMARY.csv");fig,axs=plt.subplots(1,2,figsize=(11,5));axs[0].barh(s.set,100*s.coverage);axs[0].set(xlabel="Paired TCR / RNA (%)",title="Coverage");axs[1].barh(s.set,100*s.expanded_cells/s.paired_cells);axs[1].set(xlabel="Expanded / paired cells (%)",title="Expansion within each set");save(fig,"05_coverage_expansion")
a=pd.read_csv(t/"SHARING_VS_CLONE_SIZE_NULL.csv");a=a[a.set.isin(["original_v1","strict_in_v1"])];fig,ax=plt.subplots(figsize=(12,7));y=np.arange(len(a));ax.hlines(y,a.null_q025,a.null_q975,color="#888",lw=5,label="95% conditional null interval");ax.scatter(a.null_mean,y,color="black",label="Null mean");ax.scatter(a.shared,y,color="#d7301f",label="Observed");ax.set_yticks(y,[r.set+" | "+r.stateA[:12]+" / "+r.stateB[:12] for r in a.itertuples()]);ax.set(xlabel="Shared paired clones",title="Sharing against clone-size-preserving official permutation");ax.legend(fontsize=8);save(fig,"06_clone_size_null")
a=pd.read_csv(t/"BALANCED_SAMPLING.csv");a=a[a.set.isin(["original_v1","strict_in_v1"])];a["pair"]=a.set+" | "+a.stateA.str[:12]+" / "+a.stateB.str[:12];groups=list(a.groupby("pair"));fig,ax=plt.subplots(figsize=(12,6));ax.boxplot([x.shared.values for _,x in groups],orientation="horizontal",tick_labels=[n+" (n="+str(int(x.n_per_state.iloc[0]))+")" for n,x in groups],showfliers=False);ax.set(xlabel="Shared clones after equal cells/state",title="100 balanced cell subsamples; descriptive sensitivity");save(fig,"07_balanced_sampling")
print("FIGURES_DONE",len(list(f.glob("*.png"))))
