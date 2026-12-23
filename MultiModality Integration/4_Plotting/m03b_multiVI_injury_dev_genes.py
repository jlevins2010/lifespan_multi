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
from pathlib import Path


# ### scanpy variables

# In[2]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams['figure.dpi'] = 450
min_distUMAP = 0.2
res = 2.0
n_features = 250000


# ### SCANPY Settings

# In[3]:


sc.settings.verbosity = 3
sc.logging.print_header()
mpl.rcParams['figure.dpi'] = 450
min_distUMAP = 0.2


# In[4]:


from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

deg_dir = Path("/home/levinsj/MultiOme/DEG/injury_development_DEGs")
out_path = Path("/home/levinsj/plots/lui_genes_ipt_vs_fetal_log2FC.pdf")
out_path.parent.mkdir(parents=True, exist_ok=True)

ipt_df = pd.read_csv(deg_dir / "AdultiPT_vs_AdultPT_DESeq2.csv", index_col=0)
npc_df = pd.read_csv(deg_dir / "FetalNPC_vs_AdultPT_DESeq2.csv", index_col=0)
int_df = pd.read_csv(deg_dir / "FetalInt_vs_AdultPT_DESeq2.csv", index_col=0)

# Deduplicate index if needed before concatenating
lfc_df = pd.concat(
    {
        "adult_ipt_vs_adult_pt": ipt_df["log2FoldChange"],
        "fetal_npc_vs_adult_pt": npc_df["log2FoldChange"],
        "fetal_int_vs_adult_pt": int_df["log2FoldChange"],
    },
    axis=1,
)

lui_df = pd.read_csv("/home/levinsj/MultiOme/Lui_et_al_genes.csv")
lui_genes = {g.strip().upper() for g in lui_df.iloc[:, 0].dropna().astype(str)}

genes_to_label = {
    "HAVCR1", "VCAM1", "SOX4", "NFKB1", "NFKB2", "ELF3", "EYA1", "SIX2"
}

y_col = "adult_ipt_vs_adult_pt"
panels = [
    ("fetal_npc_vs_adult_pt", "Fetal NPC vs. Adult PT (log2FoldChange)"),
    ("fetal_int_vs_adult_pt", "Fetal Int vs. Adult PT (log2FoldChange)"),
]

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5), dpi=300)

for ax, (x_col, x_label) in zip(axes, panels):
    sub = lfc_df[[x_col, y_col]].dropna().copy()
    gene_upper = sub.index.to_series(index=sub.index).astype(str).str.strip().str.upper()

    is_lui = gene_upper.isin(lui_genes).to_numpy()
    is_labeled = gene_upper.isin(genes_to_label).to_numpy()

    bg = sub.iloc[~is_lui & ~is_labeled]
    lui_only = sub.iloc[is_lui & ~is_labeled]
    labeled = sub.iloc[is_labeled]

    ax.scatter(
        bg[x_col], bg[y_col],
        c="#BDBDBD", s=14, alpha=0.45, edgecolors="none",
        label="Other genes", zorder=1,
    )
    ax.scatter(
        lui_only[x_col], lui_only[y_col],
        c="#0072B2", s=34, alpha=0.85, edgecolors="black", linewidths=0.4,
        label="Lui et al. prioritized genes", zorder=2,
    )
    if not labeled.empty:
        ax.scatter(
            labeled[x_col], labeled[y_col],
            c="#D55E00", s=46, alpha=0.95, edgecolors="black", linewidths=0.6,
            label="Genes of Interest", zorder=3,
        )

    ax.axhline(0, color="grey", linestyle="--", linewidth=0.8, alpha=0.7, zorder=0)
    ax.axvline(0, color="grey", linestyle="--", linewidth=0.8, alpha=0.7, zorder=0)

    for gene, row in labeled.iterrows():
        ax.annotate(
            str(gene),
            (row[x_col], row[y_col]),
            xytext=(4, 4),
            textcoords="offset points",
            fontsize=8,
            fontweight="bold",
            color="#000000",
            zorder=4,
        )

    ax.set_xlabel(x_label, fontsize=10)
    ax.set_ylabel("Adult Injured PT vs. Adult PT (log2FoldChange)", fontsize=10)
    ax.set_title(f"{x_label}\nvs. Adult iPT", fontsize=10.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

axes[0].legend(frameon=False, loc="upper left")
plt.tight_layout()
plt.savefig(out_path, bbox_inches="tight")
plt.show()

