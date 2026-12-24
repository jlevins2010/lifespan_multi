#!/usr/bin/env python
# coding: utf-8

# ### Import Libraries

# In[1]:


import matplotlib.pyplot as plt
import scanpy as sc
import matplotlib as mpl
import os
import os.path
from IPython.display import display
import seaborn as sns

import anndata as ad
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats


# ### scanpy variables

# In[2]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams['figure.dpi'] = 450
min_distUMAP = 0.2
res = 2.0
n_features = 250000


# In[3]:


demographics = pd.read_csv('/home/levinsj/MultiOme/Sample_demographics.csv') 
demographics.index = demographics["SampleName"]


# ### SCANPY Settings

# In[4]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams['figure.dpi'] = 450
min_distUMAP = 0.2


# In[5]:


inputSCVIfile = "/home/levinsj/MultiOme/MergedObjects/merged_postMultiVI_annotated_onlyATAC_human.h5ad"
output_dir = "/home/levinsj/MultiOme/DAR/injury_development_DARs"


# In[6]:


adata = sc.read_h5ad(inputSCVIfile)
print(adata)
X = adata.layers["counts"] if "counts" in adata.layers else adata.X
# Example: total counts (or swap for mean/variance across cells)
scores = np.asarray(X.sum(axis=0)).ravel()

n_top = min(50_000, adata.n_vars)
top_idx = np.argpartition(scores, -n_top)[-n_top:]
top_idx = top_idx[np.argsort(scores[top_idx])[::-1]]

adata = adata[:, top_idx].copy()
print(adata)


# In[7]:


target_cell_types = ["iPT", "PT", "NPC", "Int"]
target_stages = ["Fetal", "Adult"]


# #### Get cell types to test, so we can loop through them

# In[8]:


mask = (
    adata.obs["cellType"].isin(target_cell_types)
    & adata.obs["type"].isin(target_stages)
    & adata.obs["PrepType"].notna()
)
sub = adata[mask].copy()
sub.obs_names_make_unique()

sub.obs["group"] = (
    sub.obs["type"].astype(str) + "_" + sub.obs["cellType"].astype(str)
).astype("category")
sub.obs["PrepType"] = sub.obs["PrepType"].astype("category")

# Extract integer raw counts (prefer .layers["counts"] or .raw.X if available)
raw_matrix = sub.X
if hasattr(raw_matrix, "toarray"):
    raw_matrix = raw_matrix.toarray()

counts_df = pd.DataFrame(
    np.rint(raw_matrix).astype(int),
    index=sub.obs_names,
    columns=sub.var_names,
)


# In[9]:


sample_col = "sample"
pb_key = (
    sub.obs[sample_col].astype(str)
    + "__"
    + sub.obs["PrepType"].astype(str)
    + "__"
    + sub.obs["group"].astype(str)
)

pb_counts = counts_df.groupby(pb_key).sum()

# Build sample-level metadata matching pb_counts rows
pb_meta = (
    sub.obs[[sample_col, "PrepType", "group"]]
    .assign(pb_key=pb_key)
    .drop_duplicates("pb_key")
    .set_index("pb_key")
    .loc[pb_counts.index]
    .copy()
)

# Filter low-abundance genes across pseudobulk samples
pb_counts = pb_counts.loc[:, pb_counts.sum(axis=0) >= 10]
pb_meta["PrepType"] = pb_meta["PrepType"].astype("category")
pb_meta["group"] = pb_meta["group"].astype("category").cat.remove_unused_categories()

# Fit PyDESeq2 on pseudobulk counts
inference = DefaultInference(n_cpus=4)
dds = DeseqDataSet(
    counts=pb_counts,
    metadata=pb_meta,
    design="~PrepType + group",
    refit_cooks=True,
    inference=inference,
)
dds.deseq2()


# In[10]:


contrasts = {
    "AdultiPT_vs_AdultPT": ["group", "Adult_iPT", "Adult_PT"],
    "FetalNPC_vs_AdultPT": ["group", "Fetal_NPC", "Adult_PT"],
    "FetalInt_vs_AdultPT": ["group", "Fetal_Int", "Adult_PT"],
}

os.makedirs(output_dir, exist_ok=True)

results = {}
for name, contrast in contrasts.items():
    stat_res = DeseqStats(
        dds,
        contrast=contrast,
        alpha=0.05,
        inference=inference,
    )
    stat_res.summary()
    res_df = stat_res.results_df.sort_values("padj")
    results[name] = res_df
    res_df.to_csv(os.path.join(output_dir, f"{name}_DESeq2.csv"))

