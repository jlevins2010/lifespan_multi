#!/usr/bin/env python
# coding: utf-8

# ## Further cleaning of the integrated object
# Cleaning and annotation of the multiVI object. It also subsets to just paired cells. Run on CUDA.

# ### Import Libraries

# In[1]:


import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import anndata as ad
import scanpy as sc
import matplotlib as mpl
import os
import os.path
from IPython.display import display
from pathlib import Path


# In[2]:


colors = {"DCT_CNT": "black",
               "Endothelium": "#7ae031",
               "Podocyte": "#b56a07", 
               "Stroma": "#794b82",
               "NPC": "#ff8000", 
               "PT": "#ff00d4", 
               "Int": "#698cff",
               "IC": "#191985", 
               "PEC": "#ff0011", 
               "LOH": "#235e00",
               "Immune Cells": '#757575',
               "iPT":"#f78e52"
         }



# In[3]:


sc.set_figure_params(
    dpi=80,  
    dpi_save=300,  
    frameon=False, 
    vector_friendly=True, 
    format="pdf",  
)

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial']
plt.rcParams['pdf.fonttype'] = 42 
plt.rcParams['ps.fonttype'] = 42
plt.rcParams['font.size'] = 7
plt.rcParams['axes.titlesize'] = 8
plt.rcParams['axes.labelsize'] = 7
plt.rcParams['xtick.labelsize'] = 6
plt.rcParams['ytick.labelsize'] = 6

sc.settings.figdir = "/home/levinsj/MultiOme/Analysis/pythonNotebooks/pythonPlots"
fig_savedir = Path("/home/levinsj/MultiOme/Analysis/pythonNotebooks/pythonPlots")


# ### scanpy variables

# In[4]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams['figure.dpi'] = 450
min_distUMAP = 0.2
res = 2.0
n_features = 250000


# ### SCVI import

# ### SCANPY Settings

# In[5]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams['figure.dpi'] = 450
min_distUMAP = 0.2


# In[6]:


outputSCVIfile_genes_only = "/home/levinsj/MultiOme/MergedObjects/merged_postMultiVI_annotated_onlyGEX_human.h5ad"


# In[ ]:


adata_gex = sc.read_h5ad(outputSCVIfile_genes_only)
adata_gex.obs_names_make_unique()
groupby_col = "sample_final"

# 5. QC Calculations
adata_gex.var["mito"] = adata_gex.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(
    adata_gex, qc_vars=["mito"], percent_top=None, log1p=False, inplace=True
)

# 6. Plot Violin
sc.pl.violin(
    adata_gex,
    keys=["n_genes_by_counts", "total_counts", "pct_counts_mito"],
    groupby=groupby_col if groupby_col in adata_gex.obs else None,
    jitter=0.4,
    multi_panel=True,
    rotation=45,
    show=False,
)

# 7. Save cleanly with path handling
plt.gcf().savefig(
    fig_savedir / "GEX_QC_finalAtlas.pdf",
    format="pdf",
    bbox_inches="tight",
)
plt.show()
plt.close()

