from common import *
import sys,ast,logging,types
from typing import Literal
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE253903_RESTRICTED_PATHWAY_ANALYSIS_01_v1/run01/private_packages'))
import numpy as np,pandas as pd,gseapy as gp
def author_genesets():
 """Execute the original pure gene-set helper unchanged, with a lightweight var_names adapter."""
 path=RUN/'sources/hucira_enrichment_test.py'
 tree=ast.parse(path.read_text());node=next(x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name=='_get_genesets')
 mod=ast.Module(body=[ast.ImportFrom(module='__future__',names=[ast.alias(name='annotations')],level=0),node],type_ignores=[])
 ast.fix_missing_locations(mod)
 env={'pd':pd,'np':np,'logger':logging.getLogger('hucira_original_helper'),'Literal':Literal}
 exec(compile(mod,str(path),'exec'),env)
 return env['_get_genesets']
def prerank(rank,sets,permutations=1000):
 rank=rank.sort_values(['rank','gene'],ascending=[False,True])
 return gp.prerank(rnk=rank[['gene','rank']],gene_sets=sets,min_size=10,max_size=1000,permutation_num=permutations,weight=1,seed=20261208,threads=2,outdir=None,no_plot=True,verbose=False).res2d
def sample_scores(x,sets):
 return gp.ssgsea(data=x,gene_sets=sets,min_size=10,max_size=1000,sample_norm_method='rank',correl_norm_type='rank',weight=.25,permutation_num=0,seed=20261208,threads=2,outdir=None,no_plot=True,verbose=False).res2d
