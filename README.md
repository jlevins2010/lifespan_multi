# ReadMe
Scripts are listed in order of running, unless mentioned otherwise. Every script run with an apptainer sif file is listed with the parent docker container (which originally built and then converted to apptainer format using apptainer pull). Apptainer 1.1.9 was used for running these scripts. Occasionally scripts were run in different clusters, hence file paths may occasionally change.

## Demographics Plotting
Demographics.ipynb
Makes histograms for figure 1, using the demographics input values from supplementary tables. 

## RNA preprocessing
### CellBender
**00_cellBender_adjustMatricies_<sample>.ipynb**

For each sample, cellbender was used to remove ambient RNA and identify empty droplets. Input was the raw h5 matrix file from cellRanger-arc or cellRanger. This was performed on only the RNA samples. Parameters were adjusted if the learning rate curve showed abnormalities. Output file is a corrected .h5 matrix which is used for the next processing step.  Run with a b200 GPU.

***Apptainer container used: cellbender_cuda_latest.sif, Docker container: https://hub.docker.com/r/10jll/cellbender_cuda/tags***

### Quality Control Scripts
**p01_multiOme_snRNAseq.ipynb**

Assembles the h5 ambient RNA corrected matricies from cellbender into an anndata object. Basic QC is performed using practices described in single cell best practices (https://www.sc-best-practices.org/). In short, cells outside of 5 median absolute deviations of genes detected, log counts or percent in top 20 genes were excluded, with cells outside of 3 median absolute deviations for percent mitochondrial reads, or any cells with > 50% mitochondrial reads were excluded. Any cells with less than 200 genes detected were excluded, and any genes detected in fewer than 3 cells were also excluded.

***Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags***

### Doublet annotation
**p02_multiOme_doublet_removal.ipynb**

Using the output from p01_multiOme_snRNAseq.ipynb, we used SOLO to identify doublet cells. These cells were not excluded, just marked at this stage. This is performed for each sample independently. Run with a b200 GPU.

***Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags***

**p03_multiOme_doublet_amulet.ipynb**

Using the input from p02_multiOme_doublet_removal.ipynb, We take annotations from amulet (done by atac preprocessing step p02_multiOme_doublet_removal_PARCC.ipynb) and map them over to the snRNAcells with the same barcode. This can only be done for paired snRNA/snATAC seq samples. 

***Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags***

### Integration
**p04_multiOme_merge.ipynb**

All RNA samples from p03_multiOme_doublet_amulet.ipynb are merged and integrated using SCVI. In short, we use a model with 3 layers, 30 latent variables and covariates of sample, study (location of preparation), PrepType (multiOme or snRNAseq), total_counts and pct_counts_mt. Run with a GPU.

***Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags***

**p05_RNA_merge_integrate_clean1.ipynb**

The integrated dataset from p04_multiOme_merge_PARCC.ipynb is cleaned by using the following method: leiden clusters that are comprised of >~90% of a single sample, have >50% SOLO doublets, or >30% amulet doublets are removed. 

***Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags***

**p06_multiOme_integrate_2.ipynb**
Using the integrated dataset from p05_RNA_merge_integrate_clean1_PARCC.ipynb, the data is re-integrated with SCVI using a model with 3 layers, 30 latent variables and covariates of sample, study (location of preparation), PrepType (multiOme or snRNAseq), total_counts and pct_counts_mt. Run with a GPU.

***Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags***

**p07_RNA_merge_integrate_clean2.ipynb**
Using the reintegrated data from p06_multiOme_integrate_2_PARCC.ipynb, we again perform the same cluster based cleaning from p05, however, after this we remove any remaining cells with a SOLO or amulet doublet annotation. 

***Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags***

**p08_RNA_merge_annotate.ipynb**
Takes the cleaned, SCVI-integrated human snRNA dataset from p07_RNA_merge_integrate_clean2.ipynb, this script, runs Leiden clustering (resolution = 2.0), inspects UMAPs for metadata and canonical kidney cell-type markers along with Wilcoxon rank-genes marker tables, removes three unwanted clusters (10, 26, and 56) which lack cell specific markers and are marked by only mitochondrial genes, indicating dead cells or empty droplets. This then assigns broad cellType_RNA labels. The script then recomputes neighbors/UMAP/Leiden on X_scvi, and saves the annotated dataset (postSCVI_snRNA_annotated_human.h5ad).

***Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags***

### Fetal Trajectory Analysis
**v01_STAR_solo.py**
This is a wrapper script for aligning with STAR!
Runs STAR (--soloFeatures Gene Velocyto --soloType CB_UMI_Simple --soloUMIlen 12 --soloCellFilter None) against a STAR genome index and MultiOme barcode whitelist to generate gene and spliced/unspliced/ambiguous RNA velocity matrices for fetal samples (FK4, FK26, HK3049, HK3492, HK3478, HK3524, HK3526).   

**v02_import_scVelo.py**
Imports STARsolo gene and Velocyto matrices (spliced, unspliced, ambiguous) for the fetal samples from v01_STAR_solo.py, subsets cells to CellBender output cell barcodes (stripping and restoring -1 suffixes), writes per-sample *_scv.h5ad files with spliced/unspliced proportion plots, and concatenates them into a single object for further testing.  

***Apptainer container used: cellrank_version2.sif, Docker container: https://hub.docker.com/r/10jll/cellrank2/tags***

## ATAC Preprocessing
### Initial Processing and QC
**m01_ATAC_prepare.py**
Imports snATAC fragment files listed in Sample_demographics.csv into SnapATAC2 (snapatac2 v2.6.0) .h5ad objects aligned to hg38 (min_num_fragments=1000, sorted_by_barcode=False), computes 5,000 bp tile matrices and TSS enrichment (tsse) scores for newly created files, logs missing or pre-existing files, and saves the updated Sample_demographics.csv. 

***Apptainer container used: snapatac_cuda_version1.sif, Docker container: https://hub.docker.com/r/p4rkerw/scvi-tools_py3.11-cu11-runtime-latest-snapatac2/tags (with jupyter/nbconvert and notebook subsequently installed via Apptainer).***

**m02_ATAC_filter.py**
Filters SnapATAC2.h5ad objects using per-sample cutoffs (min_frags, min_tsse, max_frags derived from examining output from plotting TSSE and fragment size), selects features with hg38-blacklist.bed, exports filtered barcodes (*_snapBarcodes.csv), copies Cell Ranger per_barcode_metrics.csv files, builds *_singlecell.csv Amulet input tables marking SnapATAC2-called barcodes.

***Apptainer container used: snapatac_cuda_version1.sif, Docker container: https://hub.docker.com/r/p4rkerw/scvi-tools_py3.11-cu11-runtime-latest-snapatac2/tags (with jupyter/nbconvert and notebook subsequently installed via Apptainer).***




