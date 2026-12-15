#!/usr/bin/env python
# coding: utf-8

# In[1]:


from pathlib import Path
import matplotlib
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import numpy as np
import snapatac2 as snap
import scanpy as sc

plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42
plt.rcParams['font.family'] = 'sans-serif'

filtered_dir = Path("/ceph/projects/ksusztak/nephrobase_1/levinsj/MultiOme/ATAC_data/Human/01_filtered")

sample_files = sorted(list(filtered_dir.glob("*.h5ad")) + list(filtered_dir.glob("*.h5snap")))
print(f"Processing {len(sample_files)} sample files...")

obs_list = []

for filepath in sample_files:
    sample_name = filepath.stem.replace("_filtered", "")

    try:
        adata = snap.read(str(filepath), backed="r")
        df = adata.obs[:]
        adata.close()
    except Exception:
        adata = sc.read_h5ad(filepath, backed="r")
        df = adata.obs.copy()
        if hasattr(adata, "file"):
            adata.file.close()

    if hasattr(df, "to_pandas"):
        df = df.to_pandas()
    elif not isinstance(df, pd.DataFrame):
        df = pd.DataFrame(df)

    # Assign sample column safely in Pandas
    if "sample" not in df.columns:
        df["sample"] = sample_name

    obs_list.append(df)

combined_obs = pd.concat(obs_list, axis=0, ignore_index=True)

# 2. Extract metrics (n_fragment, frac_dup, frac_mito, tsse)
qc_metrics = [m for m in ["n_fragment", "frac_dup", "frac_mito", "tsse"] if m in combined_obs.columns]

# Add log1p fragment count
if "n_fragment" in qc_metrics:
    combined_obs["log1p_n_fragment"] = np.log1p(combined_obs["n_fragment"])
    qc_metrics[qc_metrics.index("n_fragment")] = "log1p_n_fragment"

print(f"Loaded {len(combined_obs):,} total cells across {len(sample_files)} samples.")
print(f"Plotting metrics: {qc_metrics}")

fig, axes = plt.subplots(
    nrows=len(qc_metrics), 
    ncols=1, 
    figsize=(max(14, len(sample_files) * 0.35), 3.2 * len(qc_metrics)), 
    sharex=True
)

if len(qc_metrics) == 1:
    axes = [axes]

palette = sns.color_palette("muted", n_colors=len(sample_files))

for ax, metric in zip(axes, qc_metrics):
    sns.violinplot(
        data=combined_obs,
        x="sample",
        y=metric,
        ax=ax,
        palette=palette,
        inner="quartile",
        cut=0,
        density_norm="width",
        linewidth=0.8
    )
    ax.set_title(f"{metric} distribution", fontsize=11, fontweight="bold")
    ax.set_ylabel(metric, fontsize=10)
    ax.grid(axis="y", linestyle="--", alpha=0.4, linewidth=0.5)

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

axes[-1].tick_params(axis="x", rotation=90, labelsize=8)
axes[-1].set_xlabel("Sample ID", fontsize=10, fontweight="bold")

plt.tight_layout()

# Save as vector PDF
output_pdf = "/vast/home/l/levinsj/plots/multiOme/human_atac_qc_violins.pdf"
plt.savefig(output_pdf, format="pdf", bbox_inches="tight")
plt.close()

print(f"Successfully saved vectorized PDF plot to: {output_pdf}")

