#!/usr/bin/env python
# coding: utf-8

# ### Import libraries

# In[1]:


import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import anndata
import scanpy as sc
import scvi
import matplotlib as mpl
import torch
import os.path
from IPython.display import display


# ### SCVI Settings

# In[2]:


scvi.__version__

scvi.settings.seed = 0
batch_size = 64
torch.set_float32_matmul_precision('high')


# ### Scanpy settings

# In[3]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams['figure.dpi'] = 450


# ### Sample Demographics

# In[4]:


demographics = pd.read_csv('/home/levinsj/MultiOme/Sample_demographics.csv') 
demographics.index = demographics["SampleName"]
display(demographics)


# ### Run doublet removal
# Using SOLO annotating doublets for each sample

# In[5]:


for index, item in enumerate(demographics['sampleRawH5Matricies_snRNA']):
    input_file = "/home/levinsj/MultiOme/CellBenderCorrected_snRNA/02_initialQC/"+demographics['SampleName'][index]+"_initialQC.h5ad"
    output_file = "/home/levinsj/MultiOme/CellBenderCorrected_snRNA/03_post_SOLO/"+demographics['SampleName'][index]+"_postSOLO.h5ad"
    if os.path.isfile(input_file):
        if not os.path.isfile(output_file):
            try:
                print("calling doublets for " + demographics['SampleName'][index])
                adata = sc.read_h5ad(input_file)
                print(adata)
                adata.var_names_make_unique()
                adata.X = adata.layers["counts"]
                scvi.model.SCVI.setup_anndata(adata, layer='counts', batch_key=None, labels_key=None) 
                vae = scvi.model.SCVI(adata, n_layers=2, n_latent=30, gene_likelihood="nb", dropout_rate=0.1)
                vae.view_anndata_setup(adata)
                vae.train(max_epochs = 1000, plan_kwargs={"lr":0.0005}, early_stopping = True, batch_size=batch_size) 
                solo = scvi.external.SOLO.from_scvi_model(vae)
                solo.train(batch_size=batch_size)
                df = solo.predict()
                df["prediction"] = solo.predict(soft= False)
                adata.obs["SOLO"] = df.prediction.astype(str)
                adata.write(output_file) 
            except Exception as e:
                print("An unexpected error occurred:", e)
        else:
            print(demographics['SampleName'][index] + " already has doublets called!")
    else:
        print(demographics['SampleName'][index] + " does not have a filtered h5ad file!")


# ### Count doublets in each sample and export doublet barcodes

# In[6]:


doublet_col = demographics.columns.get_loc('snRNA_SOLO_singlets')

for index, item in enumerate(demographics['sampleRawH5Matricies_snRNA']):
    output_file = "/home/levinsj/MultiOme/CellBenderCorrected_snRNA/03_post_SOLO/"+demographics['SampleName'][index]+"_postSOLO.h5ad"
    barcodes_file = "/home/levinsj/MultiOme/Barcodes/SOLO_doublets/" +demographics['SampleName'][index]+"_soloBarCodes.csv"
    if os.path.isfile(output_file):
        adata = sc.read_h5ad(output_file)
        # check if SOLO column is present, and has a numeric value
        if 'SOLO' in adata.obs and 'singlet' in adata.obs['SOLO'].values:
            #write to demographics file
            demographics.iloc[index, doublet_col] = adata.obs['SOLO'].value_counts()['singlet']
            #export barcodes to a csv
            index_df = pd.DataFrame(adata.obs.index[adata.obs['SOLO'] == 'doublet'])
            index_df.to_csv(barcodes_file, index=False, header=False)
        else:
            print(demographics['SampleName'][index] + " does not doublets called correctly!")
    else:
        print(demographics['SampleName'][index] + " does not have a filtered h5ad file!")


# In[7]:


display(demographics)

demographics.to_csv('/home/levinsj/MultiOme/Sample_demographics.csv', index=False)

