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
from scipy import sparse

from pygam import GAM, s, te, PoissonGAM, GammaGAM, LinearGAM
from pygam.utils import OptimizationError


import seaborn as sns
import scipy


# In[2]:


sc.set_figure_params(
    dpi=80,  
    dpi_save=300,  
    frameon=False, 
    vector_friendly=True, 
    format="pdf",  
)

plt.rcParams['pdf.fonttype'] = 42 
plt.rcParams['ps.fonttype'] = 42
plt.rcParams['font.size'] = 7
plt.rcParams['axes.titlesize'] = 8
plt.rcParams['axes.labelsize'] = 7
plt.rcParams['xtick.labelsize'] = 6
plt.rcParams['ytick.labelsize'] = 6

sc.settings.figdir = "/home/levinsj/MultiOme/Analysis/pythonNotebooks/pythonPlots/GEX_GAM"


# ### scanpy variables

# In[3]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams['figure.dpi'] = 450
min_distUMAP = 0.2
res = 2.0
n_features = 250000


# In[4]:


demographics = pd.read_csv('/home/levinsj/MultiOme/Sample_demographics.csv') 
demographics.index = demographics["SampleName"]

keys = demographics['SampleName']
age = demographics['Age']
gAge = demographics['gAge']

# Use zip to pair them up and then convert to a dictionary
age_dict = dict(zip(keys, age))
gAge_dict = dict(zip(keys, gAge))

age_dict['HK2801'] = '45'
age_dict['HK3032'] = '61'
age_dict['HK2826'] = '68'
age_dict['HK2804'] = '49'
age_dict['HK3101'] = '48'
age_dict['HK2823'] = '20'
gAge_dict['HK2801'] = 'Not documented'
gAge_dict['HK3032'] = 'Not documented'
gAge_dict['HK2826'] = 'Not documented'
gAge_dict['HK2804'] = 'Not documented'
gAge_dict['HK3101'] = 'Not documented'
gAge_dict['HK2823'] = 'Not documented'


# ### SCANPY Settings

# In[5]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams['figure.dpi'] = 450
min_distUMAP = 0.2


# In[6]:


inputSCVIfile = "/home/levinsj/MultiOme/MergedObjects/merged_postMultiVI_annotated_onlyGEX_human.h5ad"
output_dir = "/home/levinsj/MultiOme/Analysis/DEGs/"


# In[7]:


adata = sc.read_h5ad(inputSCVIfile)
adata.X = adata.layers["counts"]
adata.obs["age"] = adata.obs["sample_final"]
adata.obs["gestational_age"] = adata.obs["sample_final"]

adata.obs["age"] = adata.obs["age"].map(age_dict).astype('category')
values_to_replace = ['45/61', '49/68', '20/48']
adata.obs["age"] = adata.obs["age"].replace(values_to_replace, np.nan)

non_nan_age_mask = adata.obs['age'].notna()
adata_cleaned = adata[non_nan_age_mask, :].copy() 
adata_cleaned.obs['age'] = adata_cleaned.obs['age'].astype(float)

adata_cleaned.obs["gestational_age"] = adata_cleaned.obs["gestational_age"].map(gAge_dict).astype('category')
adata_cleaned.obs["gestational_age"] = adata_cleaned.obs["gestational_age"].str.slice(0, 2)
adata_cleaned.obs["gestational_age"] = adata_cleaned.obs["gestational_age"].replace("No", np.nan)
adata_cleaned.obs['gestational_age'] = adata_cleaned.obs['gestational_age'].astype(float)
adata_cleaned.obs['gestational_age'] = 0-((39-adata_cleaned.obs['gestational_age'])/52)

has_gestational_age = adata_cleaned.obs['gestational_age'].notna()

adata_cleaned.obs.loc[has_gestational_age, 'age'] = adata_cleaned.obs.loc[has_gestational_age, 'gestational_age']
age_data = adata_cleaned.obs['age'].dropna()


# In[ ]:


CKD_BWS_SAMPLES = [
    "HK3564",
    "HK3559",
    "HK3547",
    "HK2770",
    "HK2846",
    "HK2851",
    "HK2887",
    "HK2888",
    "HK2907",
    "HK2414",
    "HK2429",
    "HK2458",
]


# #### Get cell types to test, so we can loop through them

# In[ ]:


def _get_raw_anndata_for_norm(adata, counts_layer: str = "counts"):
    """Return an AnnData copy whose .X holds raw counts (not log-transformed)."""
    if counts_layer in adata.layers:
        sub = adata.copy()
        sub.X = sub.layers[counts_layer]
        return sub
    if adata.raw is not None:
        return adata.raw.to_adata()
    return adata.copy()


def plot_gene_expression_gam(
    goi: str,
    adata,
    age_max: float,
    cell_types: list = None,
    use_symlog_scale: bool = False,
    show_averages: bool = False,
    ignore_g_age: bool = False,
    sample_col: str = "sample_final",
    counts_layer: str = "counts",
    target_sum: float = 1e4,
    min_cells_per_sample: int = 1,
    exclude_samples: list = None,
):
    # --- GAM Model Parameters ---
    n_splines = 6
    lam = 2
    spline_order = 3

    if cell_types is None:
        cell_types = ["PT", "LOH", "DCT_CNT", "Endothelium", "Stroma"]

    exclude_set = (
        {str(s).strip() for s in exclude_samples if s is not None and str(s).strip()}
        if exclude_samples
        else set()
    )

    if goi not in adata.var.index:
        raise ValueError(
            f"Gene '{goi}' not found in adata.var.index. Please check your gene name or adata.var."
        )
    for col in (sample_col, "age", "cellType"):
        if col not in adata.obs.columns:
            raise ValueError(f"'{col}' not found in adata.obs.")

    # --- Filter Age & Excluded Samples Once ---
    ages_numeric = pd.to_numeric(adata.obs["age"], errors="coerce")
    age_mask = ages_numeric.notna() & (ages_numeric <= age_max)
    if ignore_g_age:
        age_mask = age_mask & (ages_numeric > 0)
        print("ignoring gestational age")
    else:
        print("using gestational age")

    sample_mask = (
        ~adata.obs[sample_col].astype(str).isin(exclude_set)
        if exclude_set
        else np.ones(adata.n_obs, dtype=bool)
    )

    adata_filtered = adata[age_mask & sample_mask].copy()
    adata_raw_norm_src = _get_raw_anndata_for_norm(
        adata_filtered, counts_layer=counts_layer
    )
    goi_idx = int(np.flatnonzero(adata_raw_norm_src.var.index == goi)[0])

    # --- Plot Setup ---
    fig, ax = plt.subplots(figsize=(6, 4))
    xx_grid = np.linspace(-0.5, age_max + 1, 500)
    df = pd.DataFrame({"age_grid": xx_grid})

    try:
        # --- Iterate through Cell Types ---
        for cell_type in cell_types:
            ct_mask = (adata_raw_norm_src.obs["cellType"] == cell_type).to_numpy()
            if not np.any(ct_mask):
                print(f"Skipping {cell_type}: No observations found for this cell type.")
                continue

            ct_adata = adata_raw_norm_src[ct_mask].copy()
            ct_adata.obs[sample_col] = ct_adata.obs[sample_col].astype(str)
            ct_adata.obs["_age_num"] = pd.to_numeric(
                ct_adata.obs["age"], errors="coerce"
            )
            ct_adata = ct_adata[ct_adata.obs["_age_num"].notna()].copy()

            # Filter out samples with fewer than min_cells_per_sample before aggregating
            sample_counts = ct_adata.obs[sample_col].value_counts()
            valid_samples = sample_counts[sample_counts >= min_cells_per_sample].index
            ct_adata = ct_adata[ct_adata.obs[sample_col].isin(valid_samples)].copy()

            if ct_adata.n_obs == 0:
                print(f"Skipping {cell_type}: No samples meet min_cells_per_sample.")
                continue

            # 1. Pseudobulk raw counts by sample and cellType
            pb = sc.get.aggregate(
                ct_adata, by=[sample_col, "cellType"], func="sum"
            )  # sums .X into pb.layers["sum"]
            pb.X = pb.layers["sum"]

            # 2. Library-size normalize each pseudobulk profile, then log1p
            norm_res = sc.pp.normalize_total(
                pb,
                target_sum=target_sum,
                inplace=False,
            )
            X_norm = norm_res["X"] if isinstance(norm_res, dict) else norm_res

            gene_norm_vals = np.log1p(
                np.asarray(
                    X_norm[:, goi_idx].todense()
                    if sparse.issparse(X_norm)
                    else X_norm[:, goi_idx]
                )
                .ravel()
                .astype(float)
            )

            sample_to_age = ct_adata.obs.groupby(sample_col, observed=True)[
                "_age_num"
            ].first()

            psbulk = pd.DataFrame({
                "sample": pb.obs[sample_col].astype(str).values,
                "sample_expr": gene_norm_vals,
            })
            psbulk["age"] = psbulk["sample"].map(sample_to_age)
            psbulk = psbulk.dropna(subset=["age", "sample_expr"])

            if len(psbulk) < 3:
                print(
                    f"Skipping {cell_type}: Fewer than 3 pseudobulk samples ({len(psbulk)})."
                )
                continue

            X_age = psbulk["age"].to_numpy(dtype=float).reshape(-1, 1)
            y_expr = psbulk["sample_expr"].to_numpy(dtype=float)

            effective_splines = min(n_splines, max(3, len(psbulk) - 1))

            # --- Fit GAM Model on Sample Pseudobulk Values ---
            current_model = LinearGAM(
                s(0, spline_order=spline_order, n_splines=effective_splines, lam=lam),
                max_iter=2000,
                fit_intercept=True,
                tol=1e-3,
                verbose=False,
            )
            current_model.fit(X_age, y_expr)

            y_pred = current_model.predict(xx_grid)
            ci = current_model.confidence_intervals(xx_grid, width=0.95)

            df[f"GEX_{cell_type}"] = y_pred
            df[f"GEX_{cell_type}_lower"] = ci[:, 0]
            df[f"GEX_{cell_type}_upper"] = ci[:, 1]

            (line,) = ax.plot(xx_grid, y_pred, label=cell_type)
            line_color = line.get_color()

            ax.fill_between(
                xx_grid, ci[:, 0], ci[:, 1], alpha=0.2, color=line_color
            )

            if show_averages:
                ax.scatter(
                    psbulk["age"],
                    psbulk["sample_expr"],
                    color=line_color,
                    s=25,
                    alpha=0.75,
                    marker="o",
                    edgecolor="none",
                    label=f"{cell_type} Sample Pseudobulk",
                )

        if len(df.columns) <= 1:
            print(
                "No data was processed for plotting. Please check your inputs and cell types."
            )
            return df

        if not ignore_g_age:
            ax.set_xlim(-0.6, age_max)
            ax.axvline(
                x=0, color="black", linestyle="--", linewidth=1.0, label="Birth"
            )
        else:
            ax.set_xlim(0, age_max)

        if use_symlog_scale:
            ax.set_xscale("symlog", linthresh=5)

        ax.set_title(
            f"Pseudobulk GAM Fit for {goi} by Cell Type (95% CI, Log Normalized)"
        )
        ax.set_xlabel("Age")
        ax.set_ylabel(f"{goi} log1p(CP{int(target_sum)})")
        ax.legend(bbox_to_anchor=(1.05, 1), loc="upper left", borderaxespad=0.0)
        ax.grid(True, linestyle="-", alpha=0.7)
        fig.suptitle(f"{goi} Pseudobulk GAM", fontsize=16, weight="bold", y=1.02)

        out_dir = "/home/levinsj/plots/GEX_GAM"
        os.makedirs(out_dir, exist_ok=True)
        age_min_tag = "0" if ignore_g_age else "fetal"
        sample_tag = "subset" if exclude_set else "all_samples"
        out_path = (
            f"{out_dir}/GEX_GAM_{goi}_GAM_ages_{age_min_tag}_{age_max}_{sample_tag}_V2.pdf"
        )
        fig.tight_layout()
        fig.savefig(out_path, format="pdf", bbox_inches="tight")
        return df
    finally:
        plt.close(fig)


# ### Fetal Specific genes

# In[9]:


goi = ["APOL1","PLA2R1","NPHS1","THSD7A","NELL1","NPHS2"]

for i in goi: 

    try:
        plot_gene_expression_gam(i, adata_cleaned, 80, use_symlog_scale=False, show_averages=False, ignore_g_age = False, cell_types = ["Podocyte","Endothelium","Stroma"])
        plot_gene_expression_gam(i, adata_cleaned, 80, use_symlog_scale=False, show_averages=False, ignore_g_age = False, cell_types = ["Podocyte","Endothelium","Stroma"], exclude_samples=CKD_BWS_SAMPLES)

    except Exception as e:
        print(f"An error occurred during the GAM analysis for {i}")
        print(e)


# In[10]:


goi = ["NPHS1", "NPHS2", "PODXL"]

for i in goi: 

    try:
        plot_gene_expression_gam(i, adata_cleaned, 20, use_symlog_scale=False, show_averages=False, ignore_g_age = False, cell_types = ["Podocyte","Endothelium","Stroma"])
        plot_gene_expression_gam(i, adata_cleaned, 20, use_symlog_scale=False, show_averages=False, ignore_g_age = False, cell_types = ["Podocyte","Endothelium","Stroma"], exclude_samples=CKD_BWS_SAMPLES)

    except Exception as e:
        print(f"An error occurred during the GAM analysis for {i}")
        print(e)


# In[11]:


### Fetal Specific Genes


# In[12]:


goi = ["HIF3A","HMGA2"]

for i in goi: 

    try:
        plot_gene_expression_gam(i, adata_cleaned, 3, use_symlog_scale=False, show_averages=False, ignore_g_age = False)
        plot_gene_expression_gam(i, adata_cleaned, 3, use_symlog_scale=False, show_averages=False, ignore_g_age = False, exclude_samples=CKD_BWS_SAMPLES)


    except Exception as e:
        print(f"An error occurred during the GAM analysis for {i}")
        print(e)


# In[13]:


goi = ["GSTA2","HNF4A", "HNF1B"]

for i in goi: 

    try:
        plot_gene_expression_gam(i, adata_cleaned, 80, use_symlog_scale=False, show_averages=False, ignore_g_age = False)
        plot_gene_expression_gam(i, adata_cleaned, 80, use_symlog_scale=False, show_averages=False, ignore_g_age = False, exclude_samples=CKD_BWS_SAMPLES)

    except Exception as e:
        print(f"An error occurred during the GAM analysis for {i}")
        print(e)


# In[14]:


goi = ["HMGA2","WT1","SOX4","SOX11", "SOX12", "EYA1", "HIF3A", "VCAN"]

for i in goi: 

    try:
        plot_gene_expression_gam(i, adata_cleaned, 3, use_symlog_scale=False, show_averages=False, ignore_g_age = False, exclude_samples=CKD_BWS_SAMPLES)
        plot_gene_expression_gam(i, adata_cleaned, 3, use_symlog_scale=False, show_averages=False, ignore_g_age = False)
    except Exception as e:
        print(f"An error occurred during the GAM analysis for {i}")
        print(e)


# In[15]:


goi = ["ESR1", "KL","HNF4A","HNF1A","TMEM63A","SLC17A9", "HNF4G", "HNF1B", "GSTA1","GSTA2","HIF3A","VCAN","PCDH15","RDX","VCAM1"]
for i in goi: 
    try:
        plot_gene_expression_gam(i, adata_cleaned, 80, use_symlog_scale=False, show_averages=False, ignore_g_age = False, exclude_samples=CKD_BWS_SAMPLES)
        plot_gene_expression_gam(i, adata_cleaned, 80, use_symlog_scale=False, show_averages=False, ignore_g_age = False)
    except Exception as e:
        print(f"An error occurred during the GAM analysis for {i}")
        print(e)


# ### Adult Tx changes

# In[17]:


goi = ["MEIS2","KLF9","ARNT2","EYA2","FOXO1","PLCG2","KL","LDB2"]

for i in goi: 
    try:
        plot_gene_expression_gam(i, adata_cleaned, 80, use_symlog_scale=False, show_averages=False, ignore_g_age = False, exclude_samples=CKD_BWS_SAMPLES)
        plot_gene_expression_gam(i, adata_cleaned, 80, use_symlog_scale=False, show_averages=False, ignore_g_age = False)

    except Exception as e:
        print(f"An error occurred during the GAM analysis for {i}")
        print(e)

