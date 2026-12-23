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
n_cpus = 8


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

def get_sample_age(sample_id, s_adata, demo_df):
    sid = str(sample_id)
    if demo_df is not None and sid in demo_df.index and "age" in demo_df.columns:
        val = demo_df.loc[sid, "age"]
        if isinstance(val, pd.Series):
            val = val.iloc[0]
        if pd.notna(val):
            return float(val)
    if "age" in s_adata.obs.columns:
        vals = pd.to_numeric(s_adata.obs["age"], errors="coerce").dropna()
        if len(vals) > 0:
            return float(vals.iloc[0])
    return np.nan


nuisance_factors = ["CKD_samples", "chemo_samples", "PrepType", "study"]
age_col = "age"

for cell_type in cell_types_to_test:
    print(f"\n--- Processing Cell Type: {cell_type} ---")
    cell_mask = adata.obs["cellType"] == cell_type
    if cell_mask.sum() == 0:
        print(f"Warning: No cells found for {cell_type}. Skipping.")
        continue

    sub = adata[cell_mask].to_memory()
    unique_samples = sub.obs["sample_final"].unique()
    if len(unique_samples) < 3:
        print(f"Warning: Not enough unique samples ({len(unique_samples)}) for age regression in {cell_type}. Skipping.")
        continue

    pseudo_bulk_samples = []
    var_names = sub.var_names.astype(str)

    for sample_id in unique_samples:
        s_adata = sub[sub.obs["sample_final"] == sample_id]
        summed = s_adata.X.sum(axis=0)
        vec = summed.A1 if hasattr(summed, "A1") else np.asarray(summed).ravel()

        rep = sc.AnnData(X=vec.reshape(1, -1), var=pd.DataFrame(index=var_names))
        rep.obs_names = [str(sample_id)]
        for col in ["study", "PrepType"]:
            rep.obs[col] = s_adata.obs[col].iloc[0] if col in s_adata.obs.columns else np.nan
        rep.obs["CKD_samples"] = "yes" if sample_id in CKD_samples else "no"
        rep.obs["chemo_samples"] = "yes" if sample_id in chemo_samples else "no"
        rep.obs[age_col] = get_sample_age(sample_id, s_adata, demographics)
        pseudo_bulk_samples.append(rep)

    pb = sc.concat(pseudo_bulk_samples, join="outer")
    meta = pb.obs.copy()
    meta[age_col] = pd.to_numeric(meta[age_col], errors="coerce")
    meta = meta.dropna(subset=[age_col])

    if meta[age_col].nunique() < 2 or len(meta) < 3:
        print(f"Skipping {cell_type}: insufficient age variation.")
        manifest_rows.append({
            "cell_type": cell_type,
            "contrast": age_col,
            "status": "skipped_age_variation",
            "n_samples": len(meta),
            "factors_used": "",
            "output_file": "",
        })
        continue

    avail_cats = [
        c for c in nuisance_factors
        if c in meta.columns and meta[c].dropna().nunique() >= 2
    ]
    if avail_cats:
        meta = meta.dropna(subset=avail_cats)
        avail_cats = [c for c in avail_cats if meta[c].dropna().nunique() >= 2]

    for col in avail_cats:
        meta[col] = pd.Categorical(meta[col].astype(str))

    kept_cats = list(avail_cats)
    while True:
        parts = [np.ones((len(meta), 1), dtype=float)]
        if kept_cats:
            dummies = pd.get_dummies(meta[kept_cats], drop_first=True, dtype=float)
            if dummies.shape[1] > 0:
                parts.append(dummies.to_numpy(dtype=float))
        parts.append(meta[[age_col]].to_numpy(dtype=float))
        design_mat = np.hstack(parts)
        rank = np.linalg.matrix_rank(design_mat)
        if rank == design_mat.shape[1]:
            break
        if not kept_cats:
            kept_cats = None
            break
        dropped = kept_cats.pop()
        print(f"  [collinearity] Dropped '{dropped}' -> cats={kept_cats}")

    if kept_cats is None:
        print(f"Skipping {cell_type}: design matrix singular even without nuisance factors.")
        manifest_rows.append({
            "cell_type": cell_type,
            "contrast": age_col,
            "status": "skipped_singular",
            "n_samples": len(meta),
            "factors_used": "",
            "output_file": "",
        })
        continue

    design_factors = kept_cats + [age_col]
    meta_fit = meta[design_factors].copy()
    meta_fit.index = meta_fit.index.astype(str)
    for col in kept_cats:
        meta_fit[col] = pd.Categorical(meta_fit[col].astype(str))
    meta_fit[age_col] = meta_fit[age_col].to_numpy(dtype=np.float64)

    age_mean = meta_fit[age_col].mean()
    age_std = meta_fit[age_col].std()
    if not np.isfinite(age_std) or age_std == 0:
        print(f"Skipping {cell_type}: zero/non-finite age std.")
        manifest_rows.append({
            "cell_type": cell_type,
            "contrast": age_col,
            "status": "skipped_age_std",
            "n_samples": len(meta_fit),
            "factors_used": "",
            "output_file": "",
        })
        continue
    meta_fit["age_scaled"] = (meta_fit[age_col] - age_mean) / age_std

    counts_df = pd.DataFrame(
        np.rint(pb.X).astype(np.int64),
        index=pb.obs_names.astype(str),
        columns=pb.var_names.astype(str),
    ).loc[meta_fit.index]

    gene_keep = (counts_df.sum(axis=0) >= min_pb_counts) & (
        (counts_df > 0).sum(axis=0) >= min_nonzero_samples
    )
    counts_df = counts_df.loc[:, gene_keep]

    candidate_cat_sets = [list(kept_cats)]
    if "study" in meta.columns and meta["study"].dropna().nunique() >= 2 and kept_cats != ["study"]:
        candidate_cat_sets.append(["study"])
    if kept_cats != []:
        candidate_cat_sets.append([])

    dds = None
    used_cats = None
    design_formula = None

    for cats_try in candidate_cat_sets:
        cols_try = [c for c in cats_try if c in meta_fit.columns]
        meta_try = meta_fit[cols_try + ["age_scaled"]].copy()
        design_formula = "~" + " + ".join(cols_try + ["age_scaled"]) if cols_try else "~age_scaled"

        print(
            f"Fitting {cell_type}: n_samples={len(meta_try)}, n_genes={counts_df.shape[1]}, "
            f"design={design_formula}, n_cpus={n_cpus}"
        )
        try:
            dds_try = DeseqDataSet(
                counts=counts_df,
                metadata=meta_try,
                design=design_formula,
                n_cpus=n_cpus,
                quiet=True,
            )
            dds_try.deseq2()
            dds = dds_try
            used_cats = cols_try
            break
        except np.linalg.LinAlgError:
            print(f"  [weighted singular] Failed design={design_formula} for {cell_type}; trying fallback.")

    if dds is None:
        print(f"Skipping {cell_type}: all candidate designs hit LinAlgError.")
        manifest_rows.append({
            "cell_type": cell_type,
            "contrast": age_col,
            "status": "skipped_weighted_singular",
            "n_samples": len(meta_fit),
            "factors_used": "",
            "output_file": "",
        })
        continue

    stat_res = DeseqStats(dds, contrast=["age_scaled", 1, 0], n_cpus=n_cpus, quiet=True)
    stat_res.summary()
    ds_results = stat_res.results_df.copy()
    ds_results["log2FoldChange"] = ds_results["log2FoldChange"] / age_std
    ds_results["lfcSE"] = ds_results["lfcSE"] / age_std
    ds_results = ds_results.sort_values("padj", ascending=True)

    out_path = os.path.join(output_dir, f"{cell_type}_age_genes.csv")
    ds_results.to_csv(out_path, index=True)
    print(f"Saved: {out_path}")

    manifest_rows.append({
        "cell_type": cell_type,
        "contrast": age_col,
        "status": "ok",
        "n_samples": len(meta_fit),
        "n_genes": counts_df.shape[1],
        "factors_used": design_formula,
        "used_cats": ";".join(used_cats),
        "output_file": out_path,
    })

manifest_path = os.path.join(output_dir, "deseq2_age_manifest.csv")
manifest_df = pd.DataFrame(manifest_rows)
manifest_df.to_csv(manifest_path, index=False)
print(f"\nManifest saved to: {manifest_path}")


# In[9]:


cell_types_to_test = list(
    dict.fromkeys(["NPC","Int","PT", "LOH", "Podocyte", "Endothelium", "PEC", "Stroma", "Endothelium", "DCT_CNT", "IC"])
)


# In[10]:


manifest_rows = []

ga_col = "gestational_age"  # change to match your column name (e.g. "ga_weeks" or "age")
nuisance_factors = ["study", "PrepType"]
output_dir_fetal = os.path.join(output_dir, "gestational_age")
os.makedirs(output_dir_fetal, exist_ok=True)


# In[11]:


def get_sample_ga(sample_id, s_adata, demo_df, ga_col="gestational_age"):
    sid = str(sample_id)
    for col in [ga_col, "age"]:
        if demo_df is not None and sid in demo_df.index and col in demo_df.columns:
            val = demo_df.loc[sid, col]
            if isinstance(val, pd.Series):
                val = val.iloc[0]
            if pd.notna(val):
                return float(val)
        if col in s_adata.obs.columns:
            vals = pd.to_numeric(s_adata.obs[col], errors="coerce").dropna()
            if len(vals) > 0:
                return float(vals.iloc[0])
    return np.nan


for cell_type in cell_types_to_test:
    print(f"\n--- Processing Cell Type (Fetal GA): {cell_type} ---")
    cell_mask = (adata.obs["cellType"] == cell_type) & (adata.obs["type"] == "Fetal")
    if cell_mask.sum() == 0:
        print(f"Warning: No fetal cells found for {cell_type}. Skipping.")
        continue

    sub = adata[cell_mask].to_memory()
    unique_samples = sub.obs["sample_final"].unique()
    if len(unique_samples) < 3:
        print(f"Warning: Too few fetal samples ({len(unique_samples)}) in {cell_type}. Skipping.")
        continue

    pseudo_bulk_samples = []
    var_names = sub.var_names.astype(str)

    for sample_id in unique_samples:
        s_adata = sub[sub.obs["sample_final"] == sample_id]
        summed = s_adata.X.sum(axis=0)
        vec = summed.A1 if hasattr(summed, "A1") else np.asarray(summed).ravel()

        rep = sc.AnnData(X=vec.reshape(1, -1), var=pd.DataFrame(index=var_names))
        rep.obs_names = [str(sample_id)]
        for col in ["study", "PrepType"]:
            rep.obs[col] = s_adata.obs[col].iloc[0] if col in s_adata.obs.columns else np.nan
        rep.obs["CKD_samples"] = "yes" if sample_id in CKD_samples else "no"
        rep.obs["chemo_samples"] = "yes" if sample_id in chemo_samples else "no"
        rep.obs[ga_col] = get_sample_ga(sample_id, s_adata, demographics, ga_col=ga_col)
        pseudo_bulk_samples.append(rep)

    pb = sc.concat(pseudo_bulk_samples, join="outer")
    meta = pb.obs.copy()
    meta[ga_col] = pd.to_numeric(meta[ga_col], errors="coerce")
    meta = meta.dropna(subset=[ga_col])

    if meta[ga_col].nunique() < 2 or len(meta) < 3:
        print(f"Skipping {cell_type}: insufficient gestational age variation.")
        manifest_rows.append({
            "cell_type": cell_type,
            "contrast": ga_col,
            "status": "skipped_ga_variation",
            "n_samples": len(meta),
            "factors_used": "",
            "output_file": "",
        })
        continue

    avail_cats = [
        c for c in nuisance_factors
        if c in meta.columns and meta[c].dropna().nunique() >= 2
    ]
    if avail_cats:
        meta = meta.dropna(subset=avail_cats)
        avail_cats = [c for c in avail_cats if meta[c].dropna().nunique() >= 2]

    for col in avail_cats:
        meta[col] = pd.Categorical(meta[col].astype(str))

    kept_cats = list(avail_cats)
    while True:
        parts = [np.ones((len(meta), 1), dtype=float)]
        if kept_cats:
            dummies = pd.get_dummies(meta[kept_cats], drop_first=True, dtype=float)
            if dummies.shape[1] > 0:
                parts.append(dummies.to_numpy(dtype=float))
        parts.append(meta[[ga_col]].to_numpy(dtype=float))
        design_mat = np.hstack(parts)
        rank = np.linalg.matrix_rank(design_mat)
        if rank == design_mat.shape[1]:
            break
        if not kept_cats:
            kept_cats = None
            break
        dropped = kept_cats.pop()
        print(f"  [collinearity] Dropped '{dropped}' -> cats={kept_cats}")

    if kept_cats is None:
        print(f"Skipping {cell_type}: design matrix singular even without nuisance factors.")
        manifest_rows.append({
            "cell_type": cell_type,
            "contrast": ga_col,
            "status": "skipped_singular",
            "n_samples": len(meta),
            "factors_used": "",
            "output_file": "",
        })
        continue

    design_factors = kept_cats + [ga_col]
    meta_fit = meta[design_factors].copy()
    meta_fit.index = meta_fit.index.astype(str)
    for col in kept_cats:
        meta_fit[col] = pd.Categorical(meta_fit[col].astype(str))
    meta_fit[ga_col] = meta_fit[ga_col].to_numpy(dtype=np.float64)

    counts_df = pd.DataFrame(
        np.rint(pb.X).astype(np.int64),
        index=pb.obs_names.astype(str),
        columns=pb.var_names.astype(str),
    ).loc[meta_fit.index]

    gene_keep = (counts_df.sum(axis=0) >= min_pb_counts) & (
        (counts_df > 0).sum(axis=0) >= min_nonzero_samples
    )
    counts_df = counts_df.loc[:, gene_keep]

    design_formula = "~" + " + ".join(kept_cats + [ga_col]) if kept_cats else f"~{ga_col}"

    print(
        f"Fitting {cell_type} (Fetal): n_samples={len(meta_fit)}, n_genes={counts_df.shape[1]}, "
        f"design={design_formula}, n_cpus={n_cpus}"
    )

    dds = DeseqDataSet(
        counts=counts_df,
        metadata=meta_fit,
        design=design_formula,
        n_cpus=n_cpus,
        quiet=True,
    )
    dds.deseq2()

    stat_res = DeseqStats(dds, contrast=[ga_col, 1, 0], n_cpus=n_cpus, quiet=True)
    stat_res.summary()
    ds_results = stat_res.results_df.sort_values("padj", ascending=True)

    out_path = os.path.join(output_dir_fetal, f"{cell_type}_fetal_{ga_col}_genes.csv")
    ds_results.to_csv(out_path, index=True)
    print(f"Saved: {out_path}")

    manifest_rows.append({
        "cell_type": cell_type,
        "contrast": ga_col,
        "status": "ok",
        "n_samples": len(meta_fit),
        "n_genes": counts_df.shape[1],
        "factors_used": design_formula,
        "output_file": out_path,
    })

manifest_path = os.path.join(output_dir_fetal, "deseq2_fetal_ga_manifest.csv")
manifest_df = pd.DataFrame(manifest_rows)
manifest_df.to_csv(manifest_path, index=False)
print(f"\nManifest saved to: {manifest_path}")

