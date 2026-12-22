#!/usr/bin/env python
# coding: utf-8

# ### Time dependent Genes
# This script works to identify genes that change over time. It employs a pseudobulk approach and uses input from the cleaned integrated multiVI object. 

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
import seaborn as sns

from pydeseq2.dds import DeseqDataSet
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


demographics_path = "/home/levinsj/MultiOme/Sample_demographics.csv"
input_scvi_file = "/home/levinsj/MultiOme/MergedObjects/merged_postMultiVI_annotated_onlyGEX_human.h5ad"
output_dir = "/home/levinsj/MultiOme/Analysis/DEGs/human/"
os.makedirs(output_dir, exist_ok=True)

demographics = pd.read_csv(demographics_path)
if "SampleName" in demographics.columns:
    demographics = demographics.set_index("SampleName", drop=False)

cell_types_to_test = list(
    dict.fromkeys(["PT", "LOH", "Podocyte", "Endothelium", "PEC", "Stroma", "Endothelium", "DCT_CNT", "IC"])
)

CKD_samples = {"HK2846", "HK2851", "HK2887", "HK2888", "HK2907", "HK2414", "HK2429", "HK2458"}
chemo_samples = {"HK3551", "HK3548", "HK3550", "HK3894", "HK3895"}
candidate_factors = ["type", "study", "PrepType", "CKD_samples", "chemo_samples"]

contrasts_list = [
    ("type", "Adult", "Fetal"),
    ("type", "Pediatric", "Fetal"),
    ("type", "Adult", "Pediatric"),
]

padj_threshold = 0.05
log2fc_threshold = 0.58
min_pb_counts = 10
min_nonzero_samples = 2


# In[6]:


adata = sc.read_h5ad(input_scvi_file, backed="r")
print(adata)


# In[7]:


def active_design_for_contrast(meta, factor, num, den, candidate_factors):
    """Subset metadata to the two compared levels and drop factors with < 2 levels."""
    sub_meta = meta[meta[factor].isin([num, den])].copy()
    kept = []
    for col in candidate_factors:
        if col not in sub_meta.columns:
            continue
        series = sub_meta[col]
        if col == factor:
            n_levels = series[series.isin([num, den])].dropna().nunique()
        else:
            n_levels = series.dropna().nunique()
        if n_levels >= 2:
            kept.append(col)
    return sub_meta, kept


def resolve_full_rank_factors(sub_meta, contrast_factors, target_factor):
    """Greedily drop lowest-priority nuisance factors until the design matrix is full rank."""
    kept = list(contrast_factors)

    def _rank_and_cols(cols):
        dummies = pd.get_dummies(sub_meta[cols], drop_first=True, dtype=float)
        design_mat = np.column_stack([np.ones(len(sub_meta), dtype=float), dummies.to_numpy()])
        return np.linalg.matrix_rank(design_mat), design_mat.shape[1]

    rank, n_cols = _rank_and_cols(kept)
    if rank == n_cols:
        return kept, rank, n_cols

    # Drop from the end of kept (lowest priority first), never dropping target_factor
    for col in reversed(list(contrast_factors)):
        if col == target_factor or col not in kept:
            continue
        trial = [c for c in kept if c != col]
        if target_factor not in trial:
            continue
        kept = trial
        rank, n_cols = _rank_and_cols(kept)
        print(f"  [collinearity] Dropped '{col}' -> trying {kept} (rank={rank}/{n_cols})")
        if rank == n_cols:
            return kept, rank, n_cols

    return None, rank, n_cols


# In[8]:


manifest_rows = []

for cell_type in cell_types_to_test:
    print(f"\n--- Processing Cell Type: {cell_type} ---")
    cell_mask = adata.obs["cellType"] == cell_type
    if cell_mask.sum() == 0:
        print(f"Warning: No cells found for {cell_type}. Skipping.")
        continue

    sub = adata[cell_mask].to_memory()
    unique_samples = sub.obs["sample_final"].unique()
    if len(unique_samples) < 2:
        print(f"Warning: Not enough unique samples ({len(unique_samples)}) for {cell_type}. Skipping.")
        continue

    pseudo_bulk_samples = []
    var_names = sub.var_names.astype(str)

    for sample_id in unique_samples:
        s_adata = sub[sub.obs["sample_final"] == sample_id]
        summed = s_adata.X.sum(axis=0)
        vec = summed.A1 if hasattr(summed, "A1") else np.asarray(summed).ravel()

        rep = sc.AnnData(X=vec.reshape(1, -1), var=pd.DataFrame(index=var_names))
        rep.obs_names = [str(sample_id)]
        for col in ["type", "study", "PrepType"]:
            rep.obs[col] = s_adata.obs[col].iloc[0]
        rep.obs["CKD_samples"] = "yes" if sample_id in CKD_samples else "no"
        rep.obs["chemo_samples"] = "yes" if sample_id in chemo_samples else "no"
        pseudo_bulk_samples.append(rep)

    pb = sc.concat(pseudo_bulk_samples, join="outer")
    meta = pb.obs.copy()
    for col in ["type", "CKD_samples", "chemo_samples", "PrepType", "study"]:
        meta[col] = meta[col].astype("category")

    counts_df = pd.DataFrame(
        np.rint(pb.X).astype(np.int64),
        index=pb.obs_names.astype(str),
        columns=pb.var_names.astype(str),
    )

    for factor, num, den in contrasts_list:
        sub_meta, contrast_factors = active_design_for_contrast(
            meta, factor, num, den, candidate_factors
        )
        present_levels = set(sub_meta[factor].dropna().astype(str).unique())
        if factor not in contrast_factors or not {num, den}.issubset(present_levels):
            print(f"Skipping {cell_type} {num} vs {den}: missing contrast levels.")
            manifest_rows.append({
                "cell_type": cell_type,
                "contrast": f"{num}_vs_{den}",
                "status": "skipped_missing_levels",
                "n_samples": len(sub_meta),
                "factors_used": "",
                "output_file": "",
            })
            continue

        # Put reference level (denominator) first, tested level (numerator) second
        sub_meta[factor] = pd.Categorical(sub_meta[factor].astype(str), categories=[den, num])

        # Drop rows with missing covariates used in this contrast
        req_cols = [c for c in contrast_factors if c != factor]
        if req_cols:
            sub_meta = sub_meta.dropna(subset=req_cols)

        final_factors, rank, n_cols = resolve_full_rank_factors(sub_meta, contrast_factors, factor)
        if final_factors is None:
            print(f"Skipping {cell_type} {num} vs {den}: '{factor}' is collinear/unidentifiable.")
            manifest_rows.append({
                "cell_type": cell_type,
                "contrast": f"{num}_vs_{den}",
                "status": "skipped_collinear_target",
                "n_samples": len(sub_meta),
                "factors_used": "",
                "output_file": "",
            })
            continue

        sub_meta_fit = sub_meta[final_factors].copy()
        for col in final_factors:
            if col != factor:
                sub_meta_fit[col] = sub_meta_fit[col].astype("category")

        sub_counts = counts_df.loc[sub_meta_fit.index].copy()
        gene_keep = (sub_counts.sum(axis=0) >= min_pb_counts) & (
            (sub_counts > 0).sum(axis=0) >= min_nonzero_samples
        )
        sub_counts = sub_counts.loc[:, gene_keep]

        print(
            f"Fitting {cell_type} {num} vs {den}: n_samples={len(sub_meta_fit)}, "
            f"n_genes={sub_counts.shape[1]}, factors={final_factors}, rank={rank}/{n_cols}"
        )

        dds = DeseqDataSet(
            counts=sub_counts,
            metadata=sub_meta_fit,
            design_factors=final_factors,
        )
        dds.deseq2()

        stat_res = DeseqStats(dds, contrast=[factor, num, den])
        stat_res.summary()
        ds_results = stat_res.results_df.sort_values("stat", ascending=True)

        out_path = os.path.join(output_dir, f"{cell_type}_{num}_{den}_genes.csv")
        ds_results.to_csv(out_path, index=True)
        print(f"Saved: {out_path}")

        manifest_rows.append({
            "cell_type": cell_type,
            "contrast": f"{num}_vs_{den}",
            "status": "ok",
            "n_samples": len(sub_meta_fit),
            "n_genes": sub_counts.shape[1],
            "factors_used": ";".join(final_factors),
            "output_file": out_path,
        })

manifest_path = os.path.join(output_dir, "deseq2_model_manifest.csv")
pd.DataFrame(manifest_rows).to_csv(manifest_path, index=False)
print(f"\nManifest saved to: {manifest_path}")

