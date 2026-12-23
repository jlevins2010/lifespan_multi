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
from scipy.io import mmread
import scipy.sparse as sp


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


# ### scanpy variables

# In[3]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams['figure.dpi'] = 450
min_distUMAP = 0.2
res = 2.0
n_features = 250000


# ### SCVI import

# In[4]:


batch_size = 32
max_epochs = 2000
earlyStopping = True
learning_rate = 0.0005
scvi_layers = 3
scvi_latent = 30
fraction_expressed = 0.01

multiVI_LATENT_KEY = "X_multivi"
multiVI_CLUSTERS_KEY = "clusters_multivi"


# ### SCANPY Settings

# In[5]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams['figure.dpi'] = 450
min_distUMAP = 0.2


# In[6]:


def keep_matching_elements(my_list, adata_var_names):
  return [element for element in my_list if element in adata_var_names]


# In[7]:


demographics = pd.read_csv('/home/levinsj/MultiOme/Sample_demographics.csv') 
demographics.index = demographics["SampleName"]


# In[8]:


SCVIfile_ATAC_only = "/home/levinsj/MultiOme/MergedObjects/merged_postMultiVI_annotated_onlyATAC_human.h5ad"
gene_accessibility_adata = "/home/levinsj/MultiOme/ATAC_data/Human/04_SCVI/postSCVI_geneAccessibility.h5ad"
final_output = "/home/levinsj/MultiOme/MergedObjects/final_gene_accessibility_with_metadata.h5ad"


# In[9]:


### take the matrix from the output gene_expression matrix and merge it with the metadata from output file.


# In[10]:


gene_adata = sc.read_h5ad(gene_accessibility_adata)
multivi_adata = sc.read_h5ad(SCVIfile_ATAC_only)

gene_adata.obs_names = [name.replace(':', '_') for name in gene_adata.obs_names]
multivi_adata.obs_names = [name.replace(':', '_') for name in multivi_adata.obs_names]

# Prepend "<sample>_" to multivi_adata barcodes if not already prefixed
samples = multivi_adata.obs['sample'].astype(str)
multivi_adata.obs_names = [
    name if name.startswith(f"{sample}_") else f"{sample}_{name}"
    for name, sample in zip(multivi_adata.obs_names, samples)
]

# Make unique AFTER prefixing (avoids corrupting barcodes that only collided across samples)
if not multivi_adata.obs_names.is_unique:
    print("Duplicates found in MultiVI object. Making names unique...")
    multivi_adata.obs_names_make_unique()

if not gene_adata.obs_names.is_unique:
    print("Duplicates found in Gene Matrix. Making names unique...")
    gene_adata.obs_names_make_unique()

# Match cells (preserve order via Index.intersection)
common_cells = multivi_adata.obs_names.intersection(gene_adata.obs_names)
print(f"Found {len(common_cells)} matching cells between both objects.")

gene_adata = gene_adata[common_cells].copy()
multivi_adata = multivi_adata[common_cells].copy()

# Align obs & embeddings
gene_adata.obs = multivi_adata.obs.copy()

if 'X_umap' in multivi_adata.obsm:
    gene_adata.obsm['X_umap'] = multivi_adata.obsm['X_umap']
if multiVI_LATENT_KEY in multivi_adata.obsm:
    gene_adata.obsm[multiVI_LATENT_KEY] = multivi_adata.obsm[multiVI_LATENT_KEY]

if 'cellType' in gene_adata.obs.columns:
    gene_adata.uns['cellType_colors'] = [
        colors[ct] for ct in gene_adata.obs['cellType'].cat.categories
    ]

gene_adata.write(final_output)


# In[11]:


print(f"Successfully saved integrated gene matrix to: {final_output}")
print(gene_adata)
print(gene_adata.obs['cellType'].value_counts())
print(gene_adata.obs['age'].value_counts())
print(gene_adata.obs['sample'].value_counts())
print(gene_adata.obs['type'].value_counts())

