#!/usr/bin/env python
# coding: utf-8

import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as pl
from matplotlib import rcParams
from matplotlib.pyplot import rc_context
import scanpy as sc
import scvelo as scv
import math


os.getcwd()
os.chdir('/Users/z3166885/Documents/DocumentsTEST/HCV_Data/SCANPY/')

sc.settings.verbosity = 3             # verbosity: errors (0), warnings (1), info (2), hints (3)
# sc.logging.print_versions()
sc.settings.set_figure_params(dpi=80, facecolor='white')


# Read the data
adata = sc.read_10x_mtx('/Users/z3166885/Documents/DocumentsTEST/HCV_Data/HCV_GENE_EXPRESSION/sct_combine/',
                        var_names='gene_symbols',
                        cache=True)
adata

# Read metadata
metadata = pd.read_csv('/Users/z3166885/Documents/DocumentsTEST/HCV_Data/HCV_GENE_EXPRESSION/HCV_metadata_August20_2022.csv')
metadata.index = metadata.CellID
print(metadata.shape)
# Filter †maimetadata to keep only cells in matrix in their order.
metadata = metadata.loc[adata.obs_names]
print(metadata.shape)
# Updated adata.obs with the metadata
adata.obs = metadata
adata.obs

# Add log clone size
adata.obs['log2(clone_size)'] = np.log2(adata.obs['clone_size'])

# Parameters for filtering
CHRONIC_SUBJECTS_TO_KEEP = ['3256', '3132', '4059', '3221', '3023', 'HOKD', 'THDS']
CHRONIC_EPITOPES_TO_KEEP = ['GPR', 'HYP', 'ATD', 'CIN', 'KSK', 'HPV', 'KLV']
CLEARER_SUBJECTS_TO_KEEP = ['3089', 'MCRL']
CLEARER_EPITOPES_TO_KEEP = ['ATD', 'GPR']


# Keep only cells from subjects/epitopes we have specified
adata_ch = adata[adata.obs.Subject.isin(CHRONIC_SUBJECTS_TO_KEEP) & adata.obs.Epitope.isin(CHRONIC_EPITOPES_TO_KEEP),]
adata_cl = adata[adata.obs.Subject.isin(CLEARER_SUBJECTS_TO_KEEP) & adata.obs.Epitope.isin(CLEARER_EPITOPES_TO_KEEP),]
adata_mcrl_gpr = adata[(adata.obs.Subject == "MCRL") & (adata.obs.Epitope == "GPR"),]
adata_all = adata


#LOG
# sc.pp.log1p(adata_ch,base=10)
# PREPROCESSING AND VISUALISATION
sc.tl.pca(adata_ch, svd_solver='arpack')
sc.pp.neighbors(adata_ch, n_neighbors=4, n_pcs=50)
sc.tl.draw_graph(adata_ch)
# CLUSTTERING AND PAGA
sc.tl.louvain(adata_ch, resolution=0.7)
sc.tl.paga(adata_ch, groups='louvain')


sc.pl.draw_graph(adata_ch, color='louvain', title='Clusters (louvain)', legend_loc='on data')
sc.pl.draw_graph(adata_ch, wspace=0.3, color=['DPI','ELISPOT','log2(clone_size)','Subject','Epitope', 'MemLike'], title=['DPI','ELISPOT','log2(Clone size)','Subject','Epitope'], legend_fontsize=11, legend_loc='right margin', size=36, save='Chronics_SCT_combined_subsets.pdf', ncols=3)
sc.pl.paga_compare(adata_ch, threshold=0.15, title='', right_margin=0.2, size=10, edge_width_scale=0.5, legend_fontsize=12, fontsize=12, frameon=False, edges=True, save='Ch_Integrated_subsets.pdf')


with rc_context({'figure.figsize': (5.5, 3)}):
    sc.pl.violin(adata_ch, ['ELISPOT','DPI'], groupby='louvain' )


cluster_values = sc.get.obs_df(adata_ch,keys=["louvain"])


path_T1 = ["4","6", "1", "9", "7"]
path_T2 = ["8","0", "7","11","2"]
path_T3 = ["3","5", "10","12"]

# T10:
root_node = path_T1[0]
index_path_T1 = cluster_values[cluster_values.louvain.isin(path_T1)]
T1_cells = index_path_T1.index
T1_adata = adata_ch[T1_cells]
T1_adata.uns['iroot'] = np.flatnonzero(((T1_adata.obs['louvain'] == root_node) & (T1_adata.obs.DPI == min(T1_adata.obs.DPI))))[0]
sc.tl.dpt(T1_adata)
sc.pl.draw_graph(T1_adata, color=['louvain', 'dpt_pseudotime','Epitope'], legend_loc='on data',size=55)

root_node = path_T2[0]
index_path_T2 = cluster_values[cluster_values.louvain.isin(path_T2)]
T2_cells = index_path_T2.index
T2_adata = adata_ch[T2_cells]
T2_adata.uns['iroot'] = np.flatnonzero(((T2_adata.obs['louvain'] == root_node) & (T2_adata.obs.DPI == min(T2_adata.obs.DPI))))[0]
sc.tl.dpt(T2_adata)
sc.pl.draw_graph(T2_adata, color=['louvain', 'dpt_pseudotime','Epitope'], legend_loc='on data',size=55)

root_node = path_T3[0]
index_path_T3 = cluster_values[cluster_values.louvain.isin(path_T3)]
T3_cells = index_path_T3.index
T3_adata = adata_ch[T3_cells]
T3_adata.uns['iroot'] = np.flatnonzero(((T3_adata.obs['louvain'] == root_node) & (T3_adata.obs.DPI == min(T3_adata.obs.DPI))))[0]
sc.tl.dpt(T3_adata)
sc.pl.draw_graph(T3_adata, color=['louvain', 'dpt_pseudotime','Epitope'], legend_loc='on data',size=55)



# PRINT CLUSTERS FOR CHRONIC
tmpg = pd.DataFrame(adata_ch.obsm['X_draw_graph_fa'])
tmpg.columns = ["ch_fa1", "ch_fa2"]
tmpg.index = adata_ch.obs.index
tmpg['Ch_PAGA__NOINT_Clusters'] = np.array(adata_ch.obs['louvain'])
tmpg.to_csv("~/Documents/DocumentsTEST/HCV_Data/SCANPY/CH_NOINT_res0.7.csv", index=True)


# CH Trajectory 
trajectories = pd.DataFrame(
    T1_adata.obs.dpt_pseudotime
).join(
    T2_adata.obs.dpt_pseudotime, lsuffix='_T1', rsuffix='_T2', how='outer'
).join(
    T3_adata.obs.dpt_pseudotime, rsuffix='_T3', how='outer'
)
trajectories.columns = ['CH_T1','CH_T2','CH_T3']
trajectories.to_csv("trajectories_CH_res0.7_NOINT.csv")


#CLEARERS ONLY 
# PREPROCESSING AND VISUALISATION
sc.tl.pca(adata_cl, svd_solver='arpack')
sc.pp.neighbors(adata_cl, n_neighbors=4, n_pcs=50)
sc.tl.draw_graph(adata_cl)
# CLUSTTERING AND PAGA
sc.tl.louvain(adata_cl, resolution=0.7)
sc.tl.paga(adata_cl, groups='louvain')

#CLEARERS DATA 
sc.pl.draw_graph(adata_cl, color='louvain', title='Clusters (louvain)', legend_loc='on data')
sc.pl.paga_compare(adata_cl, threshold=0.05, title='', right_margin=0.2, size=10, edge_width_scale=0.5, legend_fontsize=12, fontsize=12, frameon=False, edges=True, save='CL_SCT_combined_subsets.pdf')
sc.pl.draw_graph(adata_cl, wspace=0.3, color=['DPI','ELISPOT','log2(clone_size)','Subject','Epitope', 'MemLike'], title=['DPI','ELISPOT','log2(Clone size)','Subject','Epitope'], legend_fontsize=11, legend_loc='right margin', size=36, save='CL_SCT_combiined_subsets.pdf', ncols=3)


with rc_context({'figure.figsize': (5.5, 3)}):
    sc.pl.violin(adata_cl, ['ELISPOT','DPI'], groupby='louvain' )


cluster_values = sc.get.obs_df(adata_cl,keys=["louvain"])


#Res 0.7
path_T1b = ["6","11","10", "2","7","5","1"] # RNA VELOCTY
path_T2a = ["9","0","3","8","4"]

# T1b:
root_node = path_T1b[0]
index_path_T1b = cluster_values[cluster_values.louvain.isin(path_T1b)]
T1b_cells = index_path_T1b.index
T1b_adata = adata_cl[T1b_cells]
T1b_adata.uns['iroot'] = np.flatnonzero(((T1b_adata.obs['louvain'] == root_node) & (T1b_adata.obs.DPI == min(T1b_adata.obs.DPI))))[0]
sc.tl.dpt(T1b_adata)
sc.pl.draw_graph(T1a_adata, color=['louvain', 'dpt_pseudotime'], legend_loc='on data',size=55)


# T2a:
root_node = path_T2a[0]
index_path_T2a = cluster_values[cluster_values.louvain.isin(path_T2a)]
T2a_cells = index_path_T2a.index
T2a_adata = adata_cl[T2a_cells]
T2a_adata.uns['iroot'] = np.flatnonzero(((T2a_adata.obs['louvain'] == root_node) & (T2a_adata.obs.DPI == min(T2a_adata.obs.DPI))))[0]
sc.tl.dpt(T2a_adata)
sc.pl.draw_graph(T2a_adata, color=['louvain', 'dpt_pseudotime'], legend_loc='on data',size=55)


# PRINT CLUSTERS FOR CHRONIC
tmpg = pd.DataFrame(adata_cl.obsm['X_draw_graph_fa'])
tmpg.columns = ["CL_fa1", "CL_fa2"]
tmpg.index = adata_cl.obs.index
tmpg['CL_PAGA__NOINT_Clusters'] = np.array(adata_cl.obs['louvain'])
tmpg.to_csv("~/Documents/DocumentsTEST/HCV_Data/SCANPY/CL_NOINT_res0.7.csv", index=True)


# CL trajectories
trajectories = pd.DataFrame(
    T1b_adata.obs.dpt_pseudotime
).join(
    T2a_adata.obs.dpt_pseudotime, lsuffix='_T1b', rsuffix='_T2a', how='outer'
)
trajectories.columns = ['CL_T1b','CL_T2a']
trajectories.to_csv("trajectories_CL_res0.7_NOINTT1T2.csv")


# MCRL
# sc.pp.log1p(adata_cl,base=10)
# PREPROCESSING AND VISUALISATION
sc.tl.pca(adata_mcrl_gpr, svd_solver='arpack')
sc.pp.neighbors(adata_mcrl_gpr, n_neighbors=4, n_pcs=50)
sc.tl.draw_graph(adata_mcrl_gpr)
# CLUSTTERING AND PAGA
sc.tl.louvain(adata_mcrl_gpr, resolution=1)
sc.tl.paga(adata_mcrl_gpr, groups='louvain')


#CLEARERS DATA 
sc.pl.draw_graph(adata_mcrl_gpr, color='louvain', title='Clusters (louvain)', legend_loc='on data',save='MCRL_CLUSTERS_combined_subsets.pdf')
sc.pl.paga_compare(adata_mcrl_gpr, threshold=0.05, title='', right_margin=0.2, size=10, edge_width_scale=0.5, legend_fontsize=12, fontsize=12, frameon=False, edges=True, save='MCRL_SCT_combined_subsets.pdf')
sc.pl.draw_graph(adata_mcrl_gpr, wspace=0.3, color=['DPI','ELISPOT','log2(clone_size)','Subject','Epitope', 'MemLike'], title=['DPI','ELISPOT','log2(Clone size)','Subject','Epitope'], legend_fontsize=11, legend_loc='right margin', size=36, save='CL_SCT_combiined_subsets.pdf', ncols=3)


with rc_context({'figure.figsize': (4.5, 3)}):
    sc.pl.violin(adata_mcrl_gpr, ['ELISPOT','DPI'], groupby='louvain' )


cluster_values = sc.get.obs_df(adata_mcrl_gpr,keys=["louvain"])


path_T1a = ["2", "7","3","6","4","5"] # RNA VELOCTY
path_T2a = ["1", "0","8","9"]

# T1a:
root_node = path_T1a[0]
index_path_T1a = cluster_values[cluster_values.louvain.isin(path_T1a)]
T1a_cells = index_path_T1a.index
T1a_adata = adata_mcrl_gpr[T1a_cells]
T1a_adata.uns['iroot'] = np.flatnonzero(((T1a_adata.obs['louvain'] == root_node) & (T1a_adata.obs.DPI == min(T1a_adata.obs.DPI))))[0]
sc.tl.dpt(T1a_adata)
sc.pl.draw_graph(T1a_adata, color=['louvain', 'dpt_pseudotime','FOS','NKG7'], legend_loc='on data',size=55)

# T2a:
root_node = path_T2a[0]
index_path_T2a = cluster_values[cluster_values.louvain.isin(path_T2a)]
T2a_cells = index_path_T2a.index
T2a_adata = adata_mcrl_gpr[T2a_cells]
T2a_adata.uns['iroot'] = np.flatnonzero(((T2a_adata.obs['louvain'] == root_node) & (T2a_adata.obs.DPI == min(T2a_adata.obs.DPI))))[0]
sc.tl.dpt(T2a_adata)
sc.pl.draw_graph(T2a_adata, color=['louvain', 'dpt_pseudotime','FOS','NKG7'], legend_loc='on data',size=55)


tmpg = pd.DataFrame(adata_mcrl_gpr.obsm['X_draw_graph_fa'])
tmpg.columns = ["mcrl_gpr_fa1", "mcrl_gpr_fa2"]
tmpg.index = adata_mcrl_gpr.obs.index
tmpg['mcrl_gpr_PAGA_Clusters'] = np.array(adata_mcrl_gpr.obs['louvain'])
tmpg.to_csv("~/Documents/DocumentsTEST/HCV_Data/SCANPY/mcrl_gpr_NOINT_res1.csv", index=True)


# MCRL Trajectory 
trajectories = pd.DataFrame(
    T1a_adata.obs.dpt_pseudotime
).join(
    T2a_adata.obs.dpt_pseudotime,lsuffix = '_T1a', rsuffix='_T2a', how='outer'
)
trajectories.columns = ['gpr_T1a','gpr_T2a']
trajectories.to_csv("trajectories_gpr_res1_NOINT3Traj.csv")

