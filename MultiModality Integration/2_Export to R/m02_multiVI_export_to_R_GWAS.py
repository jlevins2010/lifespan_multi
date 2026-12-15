#!/usr/bin/env python
# coding: utf-8

# ### Import Libraries

# In[1]:


import os
import os.path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import anndata as ad
import scanpy as sc
from scipy import sparse
from scipy.sparse import csr_matrix
import scipy.io as sio


# ### scanpy variables

# In[2]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams["figure.dpi"] = 450
min_distUMAP = 0.2
res = 2.0


# ### demographics

# In[3]:


outputSCVIfile_paired_only = "/home/levinsj/MultiOme/MergedObjects/merged_postMultiVI_annotated_onlyPaired_human.h5ad"
gene_peak_links_path = "/home/levinsj/MultiOme/credible_set/link_tests/gene_peak_links_merged_gwas_loci.tsv"
adata_paired_GEX_path_forGWAS = "/home/levinsj/MultiOme/MergedObjects/merged_postMultiVI_annotated_onlyPaired_human_GEX_GWAS.h5ad"
adata_paired_ATAC_path_forGWAS = "/home/levinsj/MultiOme/MergedObjects/merged_postMultiVI_annotated_onlyPaired_human_ATAC_GWAS.h5ad"

all_outputs = [adata_paired_GEX_path_forGWAS, adata_paired_ATAC_path_forGWAS]
all_names = ["GEX_GWAS", "ATAC_GWAS"]


# In[4]:


obs_to_keep = ["sample_final", "cellType", "type","combined_type"]


# ### Functions

# In[5]:


def load_target_peaks(links_file: str) -> set:
    if not os.path.exists(links_file):
        raise FileNotFoundError(
            f"Could not find gene-peak links file at: {links_file}\n"
            "Please update `gene_peak_links_path` to the correct file path."
        )
    links_df = pd.read_csv(links_file, sep="\t", usecols=["peak_id"])
    return set(links_df["peak_id"].dropna().astype(str))


def process_and_export_modality(
    adata_obj, modality_id: str, output_path: str, cols_to_keep: list, peaks_to_keep=None
):
    adata_mod = adata_obj[:, adata_obj.var.modality == modality_id].copy()

    # Subset peaks only for ATAC (modality '1'); keep all genes for GEX (modality '0')
    if str(modality_id) == "1" and peaks_to_keep is not None:
        if "peak_id" in adata_mod.var.columns:
            peak_mask = adata_mod.var["peak_id"].astype(str).isin(peaks_to_keep)
        else:
            peak_mask = adata_mod.var_names.astype(str).isin(peaks_to_keep)
        adata_mod = adata_mod[:, peak_mask].copy()
        print(f"Kept {adata_mod.n_vars} peaks matching gene_peak_links_cs_plus_10kb.tsv.")
    elif str(modality_id) == "0":
        print(f"Kept all {adata_mod.n_vars} genes.")

    adata_mod.obs_names = (
        adata_mod.obs["sample_final"].astype(str) + "_" + adata_mod.obs_names
    )

    adata_mod.obs = adata_mod.obs[cols_to_keep].astype(str)
    for col in adata_mod.var.columns:
        if adata_mod.var[col].dtype.name == "category":
            adata_mod.var[col] = adata_mod.var[col].astype(str)

    adata_mod.obsp = {}
    adata_mod.obsm = {}
    adata_mod.layers = {}
    adata_mod.uns = {}

    if not isinstance(adata_mod.X, csr_matrix):
        adata_mod.X = csr_matrix(adata_mod.X)

    adata_mod.write_h5ad(filename=output_path)
    return adata_mod


# ##Run the script

# In[6]:


target_peaks = load_target_peaks(gene_peak_links_path)
print(f"Loaded {len(target_peaks)} unique peak_ids from gene_peak_links_cs_plus_10kb.tsv.")

adata_paired = sc.read_h5ad(outputSCVIfile_paired_only)
adata_paired.obs_names_make_unique()

adata_paired.obs.loc[adata_paired.obs["sample_final"] == "HK3558", "type"] = "Fetal"

adata_paired.obs["combined_type"] = (
    adata_paired.obs["type"].astype(str)
    + "_"
    + adata_paired.obs["cellType"].astype(str)
)

print(f"Total cells retained (no cell downsampling): {adata_paired.n_obs}")
print(adata_paired.obs["type"].value_counts())

# Export GEX (all genes) and ATAC (filtered peaks) across all cells
for gex_path, atac_path in [
    (adata_paired_GEX_path_forGWAS, adata_paired_ATAC_path_forGWAS),
]:
    process_and_export_modality(
        adata_paired, "0", gex_path, obs_to_keep, peaks_to_keep=None
    )
    process_and_export_modality(
        adata_paired, "1", atac_path, obs_to_keep, peaks_to_keep=target_peaks
    )

print("H5AD Export Complete.")

# Export Matrix Market, barcodes, features, and metadata for R
output_dir = "/home/levinsj/MultiOme/MergedObjects/R_objects/conversion_files/"
os.makedirs(output_dir, exist_ok=True)

for j, h5ad_path in enumerate(all_outputs):
    print(f"\n--- Processing Export for Modality Group: {all_names[j]} ---")
    print(f"Loading AnnData object from: {h5ad_path}")
    adata = sc.read_h5ad(h5ad_path)

    # 1. Matrix Market Coordinate format (.T for GenexCell R format)
    matrix_path = os.path.join(output_dir, f"{all_names[j]}_matrix.mtx")
    print(f"Writing matrix chunk to: {matrix_path}")
    sio.mmwrite(matrix_path, adata.X.T)

    # 2. Unique Cell Barcodes
    barcodes_path = os.path.join(output_dir, f"{all_names[j]}_barcodes.tsv")
    print(f"Writing barcodes to: {barcodes_path}")
    with open(barcodes_path, "w") as f:
        f.write("\n".join(adata.obs_names.tolist()) + "\n")

    # 3. Unique Gene/Peak Features
    genes_path = os.path.join(output_dir, f"{all_names[j]}_features.tsv")
    print(f"Writing features to: {genes_path}")
    with open(genes_path, "w") as f:
        f.write("\n".join(adata.var_names.tolist()) + "\n")

    print("Exporting clean cell metadata...")
    metadata_df = adata.obs.copy()
    for col in metadata_df.columns:
        if (
            metadata_df[col].dtype.name == "category"
            or metadata_df[col].dtype.name == "object"
        ):
            metadata_df[col] = metadata_df[col].astype(str).fillna("Unknown")

    metadata_out_path = os.path.join(output_dir, f"{all_names[j]}_metadata.csv")
    metadata_df.to_csv(metadata_out_path)

print(
    f"\nSuccess! All files have been cleanly isolated to:\n{output_dir}"
)

