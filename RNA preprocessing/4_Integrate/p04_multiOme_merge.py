#!/usr/bin/env python
# coding: utf-8

# ### Import Libraries

# In[1]:


import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import anndata as ad
import scanpy as sc
import scvi
import matplotlib as mpl
import torch
import os.path
from IPython.display import display


# ### SCVI import

# In[2]:


scvi.__version__
os.environ["CUDA_VISIBLE_DEVICES"] = "0"

scvi.settings.seed = 0
batch_size = 64
max_epochs = 2000
earlyStopping = True
learning_rate = 0.0005
scvi_layers = 3
scvi_latent = 30

torch.set_float32_matmul_precision('high')


SCVI_LATENT_KEY = "X_scvi"
SCVI_CLUSTERS_KEY = "clusters_scvi"


# ### SCANPY Settings

# In[3]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams['figure.dpi'] = 450
min_distUMAP = 0.2
minCells = 50


# In[4]:


merged_file = "/home/levinsj/MultiOme/CellBenderCorrected_snRNA/02_SCVI/preSCVI_allsamples_human.h5ad"
scVI_model = "/home/levinsj/MultiOme/scvi_Models/all_snRNA_with_doublets_human/"
outputFile = "/home/levinsj/MultiOme/CellBenderCorrected_snRNA/02_SCVI/postSCVI_snRNA_preclean1_human.h5ad"


# ### demographics

# In[5]:


demographics = pd.read_csv('/home/levinsj/MultiOme/Sample_demographics.csv') 
demographics.index = demographics["SampleName"]
display(demographics)


# ### merge samples

# In[6]:


sample_list = []

for index, item in enumerate(demographics['sampleRawH5Matricies_snRNA']):
    input_file = "/home/levinsj/MultiOme/CellBenderCorrected_snRNA/04_postAmulet/" + demographics['SampleName'][index] + "_postSOLO.h5ad"
    if os.path.isfile(input_file):
        print(demographics['SampleName'][index] + " added!")
        adata = sc.read_h5ad(input_file)
        sample_list.append(adata)  
    else:
        print("Did not add " + demographics['SampleName'][index] + ". No postSOLO h5ad!")


# In[7]:


adata_merge = ad.concat(sample_list, merge="same")

unique_cell_ids = [sa + '_' + bc for sa, bc in zip(adata_merge.obs['sample'], adata_merge.obs_names)]
adata_merge.obs_names = unique_cell_ids

print(adata_merge)
sc.pp.filter_genes(adata_merge, min_cells=minCells)
print(adata_merge.obs_names[0:10])
print(adata_merge)


# In[8]:


sc.pl.violin(adata_merge, keys = ['UMOD'],  size = 1, groupby = 'sample', rotation= 45)


# ### SCVI integrate

# In[9]:


adata_merge.var_names_make_unique()

adata_merge.X = adata_merge.layers["counts"]
adata_merge.write(merged_file)

scvi.model.SCVI.setup_anndata(
    adata_merge,
    batch_key="sample",
    layer="counts", categorical_covariate_keys=["study", "PrepType"],
    continuous_covariate_keys=["total_counts","pct_counts_mt"])

model = scvi.model.SCVI(adata_merge, n_layers=scvi_layers, n_latent=scvi_latent, gene_likelihood="nb", dropout_rate=0.1)
model.view_anndata_setup(adata_merge)

model.train(max_epochs = max_epochs, plan_kwargs={"lr":learning_rate}, early_stopping = earlyStopping, batch_size=batch_size) 

model.save(scVI_model, overwrite=True)


# ### Plot ELBO

# In[10]:


ax=model.history['elbo_train'].plot()
pl=model.history['elbo_validation'].plot(ax=ax)


# ### plot integration

# In[11]:


latent = model.get_latent_representation()
adata_merge.obsm[SCVI_LATENT_KEY] = latent
latent.shape


# In[12]:


sc.pp.neighbors(adata_merge, use_rep=SCVI_LATENT_KEY)
sc.tl.umap(adata_merge, min_dist=min_distUMAP)
sc.pl.umap(adata_merge, color = "SOLO")
sc.pl.umap(adata_merge, color = "Amulet_doublet")
sc.pl.umap(adata_merge, color = "sample")
sc.pl.umap(adata_merge, color = "type")

adata_merge.write(outputFile)

