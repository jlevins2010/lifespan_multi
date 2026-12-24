# ReadMe
Scripts are listed in order of running, unless mentioned otherwise and were originally run as python notebooks. Given size of the images, I have provided executable .py scripts of these notebooks. Every script run with an apptainer sif file is listed with the parent docker container (which originally built and then converted to apptainer format using apptainer pull). Apptainer 1.1.9 was used for running these scripts. Occasionally scripts were run in different clusters, hence file paths may occasionally change. Versions as part of the script title are for the authors reference and do not indicate lack of consistency of version number between scripts does not indicate a pipeline mismatch.

## Demographics Plotting
Demographics.ipynb
Makes histograms for **Figure 1b**, using the demographics input values from supplementary tables. 

## RNA preprocessing
### CellBender

**00_cellBender_adjustMatricies_<sample>.ipynb**

For each sample, cellbender was used to remove ambient RNA and identify empty droplets. Input was the raw h5 matrix file from cellRanger-arc or cellRanger. This was performed on only the RNA samples. Parameters were adjusted if the learning rate curve showed abnormalities. Output file is a corrected .h5 matrix which is used for the next processing step. *Apptainer container used: cellbender_cuda_latest.sif, Docker container: https://hub.docker.com/r/10jll/cellbender_cuda/tags*

### Quality Control Scripts

**p01_multiOme_snRNAseq.ipynb**

Assembles the h5 ambient RNA corrected matricies from cellbender into an anndata object. Basic QC is performed using practices described in single cell best practices (https://www.sc-best-practices.org/). In short, cells outside of 5 median absolute deviations of genes detected, log counts or percent in top 20 genes were excluded, with cells outside of 3 median absolute deviations for percent mitochondrial reads, or any cells with > 50% mitochondrial reads were excluded. Any cells with less than 200 genes detected were excluded, and any genes detected in fewer than 3 cells were also excluded. *Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags*

### Doublet annotation

**p02_multiOme_doublet_removal.ipynb**
Using the output from p01_multiOme_snRNAseq.ipynb, we used SOLO to identify doublet cells. These cells were not excluded, just marked at this stage. This is performed for each sample independently. Run with a b200 GPU. *Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags*

**p03_multiOme_doublet_amulet.ipynb**
Using the input from p02_multiOme_doublet_removal.ipynb, We take annotations from amulet (done by atac preprocessing step p02_multiOme_doublet_removal_PARCC.ipynb) and map them over to the snRNAcells with the same barcode. This can only be done for paired snRNA/snATAC seq samples. *Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags*

### Integration
**p04_multiOme_merge.ipynb**
All RNA samples from p03_multiOme_doublet_amulet.ipynb are merged and integrated using SCVI. In short, we use a model with 3 layers, 30 latent variables and covariates of sample, study (location of preparation), PrepType (multiOme or snRNAseq), total_counts and pct_counts_mt. *Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags*

**p05_RNA_merge_integrate_clean1.ipynb**
The integrated dataset from p04_multiOme_merge_PARCC.ipynb is cleaned by using the following method: leiden clusters that are comprised of >~90% of a single sample, have >50% SOLO doublets, or >30% amulet doublets are removed. *Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags*

**p06_multiOme_integrate_2.ipynb**
Using the integrated dataset from p05_RNA_merge_integrate_clean1_PARCC.ipynb, the data is re-integrated with SCVI using a model with 3 layers, 30 latent variables and covariates of sample, study (location of preparation), PrepType (multiOme or snRNAseq), total_counts and pct_counts_mt. *Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags*

**p07_RNA_merge_integrate_clean2.ipynb**
Using the reintegrated data from p06_multiOme_integrate_2_PARCC.ipynb, we again perform the same cluster based cleaning from p05, however, after this we remove any remaining cells with a SOLO or amulet doublet annotation. *Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags*

**p08_RNA_merge_annotate.ipynb**
Takes the cleaned, SCVI-integrated human snRNA dataset from p07_RNA_merge_integrate_clean2.ipynb, this script, runs Leiden clustering (resolution = 2.0), inspects UMAPs for metadata and canonical kidney cell-type markers along with Wilcoxon rank-genes marker tables, removes three unwanted clusters (10, 26, and 56) which lack cell specific markers and are marked by only mitochondrial genes, indicating dead cells or empty droplets. This then assigns broad cellType_RNA labels. The script then recomputes neighbors/UMAP/Leiden on X_scvi, and saves the annotated dataset (postSCVI_snRNA_annotated_human.h5ad). *Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags*

### Fetal Trajectory Analysis
**v01_STAR_solo.py**
This is a wrapper script for aligning with STAR!
Runs STAR (--soloFeatures Gene Velocyto --soloType CB_UMI_Simple --soloUMIlen 12 --soloCellFilter None) against a STAR genome index and MultiOme barcode whitelist to generate gene and spliced/unspliced/ambiguous RNA velocity matrices for fetal samples (FK4, FK26, HK3049, HK3492, HK3478, HK3524, HK3526).   

**v02_import_scVelo.py**
Imports STARsolo gene and Velocyto matrices (spliced, unspliced, ambiguous) for the fetal samples from v01_STAR_solo.py, subsets cells to CellBender output cell barcodes (stripping and restoring -1 suffixes), writes per-sample *_scv.h5ad files with spliced/unspliced proportion plots, and concatenates them into a single object for further testing.  *Apptainer container used: cellrank_version2.sif, Docker container: https://hub.docker.com/r/10jll/cellrank2/tags*

## ATAC Preprocessing
### Initial Processing and QC
**m01_ATAC_prepare.py**
Imports snATAC fragment files listed in Sample_demographics.csv into SnapATAC2 (snapatac2 v2.6.0) .h5ad objects aligned to hg38 (min_num_fragments=1000, sorted_by_barcode=False), computes 5,000 bp tile matrices and TSS enrichment (tsse) scores for newly created files, logs missing or pre-existing files, and saves the updated Sample_demographics.csv. *Apptainer container used: snapatac_cuda_version1.sif, Docker container: https://hub.docker.com/r/p4rkerw/scvi-tools_py3.11-cu11-runtime-latest-snapatac2/tags (with jupyter/nbconvert and notebook subsequently installed via Apptainer).*

**m02_ATAC_filter.py**
Filters SnapATAC2.h5ad objects using per-sample cutoffs (min_frags, min_tsse, max_frags derived from examining output from plotting TSSE and fragment size), selects features with hg38-blacklist.bed, exports filtered barcodes (*_snapBarcodes.csv), copies Cell Ranger per_barcode_metrics.csv files, builds *_singlecell.csv Amulet input tables marking SnapATAC2-called barcodes. *Apptainer container used: snapatac_cuda_version1.sif, Docker container: https://hub.docker.com/r/p4rkerw/scvi-tools_py3.11-cu11-runtime-latest-snapatac2/tags (with jupyter/nbconvert and notebook subsequently installed via Apptainer).*

**m02b_ATAC_QC.py**
Plots per sample QC violin plots-- **Supplementary Figure 1d**-- for all ATAC samples. *Apptainer container used: snapatac_cuda_version1.sif, Docker container: https://hub.docker.com/r/p4rkerw/scvi-tools_py3.11-cu11-runtime-latest-snapatac2/tags (with jupyter/nbconvert and notebook subsequently installed via Apptainer).*

### Doublet Annotation
**m03_ATAC_annotate_Doublets.py**
Reads filtered SnapATAC2 .h5ad files (01_filtered/), annotates Amulet_doublet (singlet/doublet) from Amulet multiplet IDs and SOLO status for MultiOme samples from SOLO doublet barcode files (_soloBarCodes.csv, marking non-MultiOme samples as Not_measured), adds study, sample, and PrepType annotations, writes annotated .h5ad files. Annotated doublets are not removed at this step, just marked. *Apptainer container used: snapatac_cuda_version1.sif, Docker container: https://hub.docker.com/r/p4rkerw/scvi-tools_py3.11-cu11-runtime-latest-snapatac2/tags (with jupyter/nbconvert and notebook subsequently installed via Apptainer).*

### Integrate
**m04a_ATAC_merge_integrate_prepare1.py**
Copies doublet-annotated snATAC .h5ad files into a working directory, builds a SnapATAC2 AnnDataSet (preSCVI_w_doublets_data.h5ads), selects features with hg38-blacklist.bed, assigns unique cell IDs and transfers Amulet_doublet, SOLO, PrepType, study, and type metadata, filters features expressed in at least 1% of cells, writes postSCVI_ATAC_preclean1.h5ad, and trains a PEAKVI model (n_latent=30, 2 encoder/decoder layers, batch_key="sample", categorical covariates study and PrepType). *Apptainer container used: snapatac_cuda_version1.sif, Docker container: https://hub.docker.com/r/p4rkerw/scvi-tools_py3.11-cu11-runtime-latest-snapatac2/tags (with jupyter/nbconvert and notebook subsequently installed via Apptainer).*

**m04b_ATAC_merge_train.py**
Loads postSCVI_ATAC_preclean1.h5ad from the previous script, and the PEAKVI model, runs iterative PEAKVI training/checkpointing (from m04a_ATAC_merge_integrate_prepare1.py), saves the model to all_snATAC_with_doublets_human_preclean1/, plots the training ELBO curve, stores X_peakvi in adata.obsm, computes neighbors and UMAP colored by PrepType, study, and type, and writes the updated postSCVI_ATAC_preclean1.h5ad
*Apptainer container used: snapatac_cuda_version1.sif, Docker container: https://hub.docker.com/r/p4rkerw/scvi-tools_py3.11-cu11-runtime-latest-snapatac2/tags (with jupyter/nbconvert and notebook subsequently installed via Apptainer).*

**m04b_ATAC_merge_train.py**
Loads postSCVI_ATAC_preclean1.h5ad, incrementally trains/loads a PEAKVI model and continues to train it, plots the ELBO curve, computes X_peakvi latent embeddings, runs neighbors and UMAP (PrepType, study, type), and writes the updated postSCVI_ATAC_preclean1.h5ad. *Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags*

**m05_ATAC_merge_integrate_clean1.py**
Loads Sample_demographics.csv and postSCVI_ATAC_preclean1.h5ad, runs Leiden clustering (clusters_peakvi, resolution=1.0) and plots UMAPs for PrepType, study, SOLO, type, Amulet_doublet, and clusters_peakvi, computes per-cluster sample proportions and SOLO / Amulet_doublet doublet fractions with stacked bar plots, flags clusters and removes clusters (40, 38, 41, 7, 22, 31, and 37) due to high doublet count (> 50% SOLO doublets or > 30% Amulet doublets). Writes output as postSCVI_ATAC_postclean1.h5ad. *Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags*

**m05_ATAC_merge_integrate_prepare2.py**
Loads Sample_demographics.csv and postSCVI_ATAC_postclean1.h5ad, sets up and trains a PEAKVI model (n_latent=30, 2 encoder/decoder layers, dropout_rate=0.1, batch_key="sample", categorical covariates study and PrepType,plots the ELBO curve, computes X_peakvi latent embeddings, runs neighbors and UMAP (PrepType, study, type), and writes post_SCVI_clean2.h5ad.  *Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags*

**m07_ATAC_merge_integrate_clean2**
Loads Sample_demographics.csv and post_SCVI_clean2.h5ad, runs Leiden clustering (clusters_peakvi, resolution=1.0) and plots UMAPs for PrepType, study, SOLO, Amulet_doublet, and clusters_peakvi, computes per-cluster sample proportions and SOLO / Amulet_doublet doublet fractions with stacked bar plots, flags and removes clusters (34, 4, 23, 24, and 28) due to high doublet count (> 50% SOLO doublets or > 30% Amulet doublets), removes any remaining doublets (called by SOLO and amulet) recomputes neighbors and UMAP and saves postSCVI_ATAC_postclean2.h5ad, and exports postPeakVI_barcodes_human.csv *Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags*

### Call Peaks
**m08_ATAC_callPeaks.py**
Loads Sample_demographics.csv and postPeakVI_barcodes_human.csv, subsets the backed SnapATAC2 AnnDataSet preSCVI_w_doublets_data.h5ads to postSCVI_final_data.h5ads, attaches clusters_peakvi (PEAKVI_CLUSTERS_KEY) to filtered_anndata[0].obs, computes and writes an hg38 gene accessibility matrix to postSCVI_geneAccessibility.h5ad (for annotation with genes and cell types (see next script), also performs macs3 peak calling and make_peak_matrix block targeting postSCVI_ATAC_peaks_called.h5ad for multiVI integration. *Apptainer container used: snapatac_cuda_version1.sif, Docker container: https://hub.docker.com/r/p4rkerw/scvi-tools_py3.11-cu11-runtime-latest-snapatac2/tags (with jupyter/nbconvert and notebook subsequently installed via Apptainer).*

### Annotate
**m09_ATAC_annotate.py**
Loads Sample_demographics.csv and postPeakVI_barcodes_human.csv, opens the subsetted SnapATAC2 AnnDataSet postSCVI_final_data.h5ads, attempts snap.pp.make_gene_matrix(..., gene_anno=snap.genome.hg38) on adataset and adataset[0], closes the dataset, writes gene_matrix to postSCVI_geneAccessibility.h5ad, and prints gene_matrix along with sample value counts. *Apptainer container used: snapatac_cuda_version1.sif, Docker container: https://hub.docker.com/r/p4rkerw/scvi-tools_py3.11-cu11-runtime-latest-snapatac2/tags (with jupyter/nbconvert and notebook subsequently installed via Apptainer).*

## MultiModality Integration
### Itegrate
**m01_multiVI_integrate_part1_v2.py**
Loads Sample_demographics.csv, postSCVI_snRNA_annotated_human.h5ad (from RNA Preprocessing), and postSCVI_ATAC_peaks_called.h5ad (from ATAC preprocessing), maps PrepType (snRNA/snATAC or MultiOme), study, and type onto the ATAC object, intersects multiOme cell barcodes to split paired vs. unpaired snRNA/snATAC cells, organizes them with scvi.data.organize_multiome_anndata function, sorts features by modality (Gene Expression first), and writes merged_preMultiVI_human.h5ad.  *Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags*

**m01_multiVI_integrate_part2_v3.py**
Loads merged_preMultiVI_human.h5ad, filters features expressed in at least 1% of cells and writes merged_preMultiVI_human_filtered.h5ad, configures and initializes scvi.model.MULTIVI (batch_key="modality", categorical covariates sample, PrepType, and type, continuous covariates total_counts and pct_counts_mt), saves to multiVI_pretrained_integration1/, trains for up to 500 epochs with early stopping (batch_size=64, lr=0.0001), saves to multiVI_posttrained_integration1/, computes X_multivi latent embeddings, runs neighbors and UMAP (sample, modality, type), plots training/validation ELBO curves, and writes merged_postMultiVI_human.h5ad.  *Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags*

**m01_multiVI_integrate_part3a.py**
Loads merged_postMultiVI_human.h5ad, runs Leiden clustering (clusters_multivi, resolution=2.0), computes per-cluster sample proportions along with multiOme (PrepType) and paired (modality) fractions with stacked bar plots, flags and removes clusters 56, 54, 0, 1, 2, 16, 38, 48, 49, 52, and 53 as bad_clusters due to being represented by a single sample, single prep type, or a single modality. The script then ecomputes neighbors/UMAP/Leiden, removes clusters 9, 17, 37, and 41 due to being composed of a single modality, and recomputes neighbors/UMAP/Leiden once more, and writes merged_postMultiVI_V3_human_filtered.h5ad.  *Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags*

**m01_multiVI_integrate_part3b.py**
Loads merged_postMultiVI_V3_human_filtered.h5ad and merged_preMultiVI_human.h5ad, subsets the original object to shared cell barcodes (shared_obs_names), aligns and copies .obsm matrices from the filtered object onto adata_original, plots kidney lineage marker UMAPs (NPC, Int, Stro, Endo, PT, IC), prints sample counts, and writes merged_postMultiVI_V3_human_filtered_final.h5ad.  *Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags*

**m01_multiVI_integrate_part4.py**
Cleans, clusters, annotates, demultiplexes, and exports the integrated human MultiVI object (merged_postMultiVI_V3_human_filtered_final.h5ad) into full, modality-specific, and paired-cell AnnData objects alongside barcode annotation tables and updated sample demographics.   Workflow OverviewClustering & Cell-Type Annotation: Computes neighbors on X_multivi, runs UMAP (min_dist=0.2) and Leiden clustering (resolution=2.0, stored in clusters_multivi), removes cluster "52", maps remaining Leiden clusters to 12 cellType categories (DCT_CNT, Endothelium, Podocyte, Stroma, NPC, PT, Int, IC, PEC, LOH, Immune Cells, iPT), and saves UMAPs and dot plots.Adult Demultiplexing & Age Harmonization: Extracts 16-bp barcodes (with optional -N suffix), maps multiplexed pool samples (HK2801_HK3032, HK2804_HK2826, HK2823_HK3101) to singlet assignments in sample_final using final.csv tables, sets adata.X = adata.layers["counts"], fills missing ages/gestational ages for demultiplexed donor IDs (HK2801, HK3032, HK2826, HK2804, HK3101, HK2823), drops ambiguous slash-separated ages (45/61, 49/68, 20/48) and missing ages, and converts gestational age to negative years relative to 39 weeks (0 - ((39 - gAge) / 52)).  Splits the cleaned object into gene expression (var["modality"] == "0"), ATAC (var["modality"] == "1"), and paired cells (obs["modality"] == "paired"), writes .h5ad files, updates sharedBarcodes_finalCells in Sample_demographics.csv, and exports barcode CSVs (all_annotated.csv, all_annotated_paired.csv, and type_celltype_anno_barcodes.csv). Generates **Figure 1c-e**.  *Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags*

**m01_multiVI_integrate_part5_addgeneATAC**
Uses the final annotations from multiVI object to map them back to the ATAC object with per-gene accessibility (postSCVI_geneAccessibility.h5ad) from m08_ATAC_callPeaks.py. This is done using the barcodes of each annotated sample. This outputs a final_gene_accessibility_with_metadata.h5ad object for plotting. *Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags*

**m01_multiVI_integrate_part5_QC_plots.py**
Generates additional UMAP feature plots and per cell type bar plots. Also generates dot plots to show gene marker expression across each type (fetal, pediatric, adult). **Supplementary Figure 1a-c, f-i.**  *Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags*

**m01_multiVI_integrate_part6_moreQC_GEX.py**
Computes per-cell gene expression quality control metrics and exports sample-level violin plots for the annotated human MultiVI GEX-only AnnData object. **Supplementary Figure 1e**  *Apptainer container used: spatial_version3.sif, Docker container: https://hub.docker.com/r/10jll/spatial/tags*

### Export to R
**m02_multiVI_export_to_R_GWAS.py**
Subsets paired human MultiVI cells (merged_postMultiVI_annotated_onlyPaired_human.h5ad) to GEX (all genes) and ATAC (peaks overlapping gene_peak_links_merged_gwas_loci.tsv), prefixes cell barcodes with sample_final, adds combined_type ({type}_{cellType}), clears extra slots/layers/embeddings, and exports both filtered .h5ad files and transposed Matrix Market (.mtx), barcode, feature, and metadata files for R import (see R scripts).  *Apptainer container used: scvi_b200_version1.sif, Docker container: https://hub.docker.com/r/10jll/scvi_b200/tags*

### DESEQ
**m03_multiVI_ageDependent_genes_V2.py**
Uses pyDESEQ2 to calculate differentially expressed genes between lifespan timepoints (fetal vs. pediatric vs. adult) as pairwise comparisons. The model includes CKD, chemotherapy given, preptype and study (location where the sequencing was performed). We use a few functions to simplify the model when it is not appropriate (e.g. fetal vs. adult comparisons lack any samples with chemotherapy exposure) and to guard against perfect collinearity. *Apptainer container used: pydeseq_version4.sif, Docker container: https://hub.docker.com/r/10jll/pydeseq/tags*

**m03_multiVI_timeDependent_genes_V2.py**
Uses pyDESEQ2 to calculate differentially expressed genes associated with age (and for a subset of fetal samples gestationl age). The model includes CKD, chemotherapy given, preptype and study (location where the sequencing was performed). We use a few functions to simplify the model when it is not appropriate (e.g. fetal vs. adult comparisons lack any samples with chemotherapy exposure) and to guard against perfect collinearity. *Apptainer container used: pydeseq_version4.sif, Docker container: https://hub.docker.com/r/10jll/pydeseq/tags*

**m03a_multiVI_injury_dev_genes.py**
Uses DESeq2 to calcualte differentially expressed genes between adult PT and either adult iPT, Fetal NPC or Fetal Intermediate. The output is used in plotting conserved genes between development and injury in *m03b_multiVI_injury_dev_genes.py.* *Apptainer container used: pydeseq_version4.sif, Docker container: https://hub.docker.com/r/10jll/pydeseq/tags*

### Plotting
**m03b_multiVI_ageDependent_genes_GAM_V2.py**
Prepares GAMS of normalized log counts that are pseudobulked by sample for gene expression. Has the option to exclude samples with DKD/CKD or BWS diagnoses, to ensure that gene changes are associated with changes in gene expression and not disease specific. Generates **Figure 2b, Supplemental Figure 4**. *Apptainer container used: cellrank2_version5.sif, Docker container: https://hub.docker.com/r/10jll/cellrank2/tags*

**m03b_multiVI_ageDependent_regions_GAM_V2.py**
Prepares GAMS of normalized log ATAC counts that are pseudobulked by sample for per gene accessibility of selected genes. Has the option to exclude samples with DKD/CKD or BWS diagnoses, to ensure that gene changes are associated with changes in gene expression and not disease specific. Generates **Figure 2b, Supplemental Figure 4**. *Apptainer container used: cellrank2_version5.sif, Docker container: https://hub.docker.com/r/10jll/cellrank2/tags*

**m03b_multiVI_injury_dev_genes.py**
Plots logFC changes of genes as related to changes in RNA expression between adult PT and adult iPT, Fetal NPC or Fetal Intermediate, using the input from *m03a_multiVI_injury_dev_genes.py*. *Apptainer container used: pydeseq_version4.sif, Docker container: https://hub.docker.com/r/10jll/pydeseq/tags*

**m03b_multiVI_injury_dev_chromatin.py**
Plots logFC changes of chromatin accessibility as related to changes in epigenetic expression between adult PT and adult iPT, Fetal NPC or Fetal Intermediate, using the input from *m03a_multiVI_injury_dev_regions.py*. *Apptainer container used: pydeseq_version4.sif, Docker container: https://hub.docker.com/r/10jll/pydeseq/tags*

# multiMap_analysis
### GWAS
**01_convert_rds_GWAS_PMACS.R**
Uses output from m02_multiVI_export_to_R_GWAS.py to generate a seurat object, which is required to run scMultiMap. *Apptainer container used: scmultimap_version1.sif, Docker container: https://hub.docker.com/r/10jll/scmultimap/tags*

**02_Credible_set_liftOver_PMACS.R**
Lifts over the multi-ancestry credible set from Liu et al from hg19 to hg38. *Apptainer container used: scmultimap_version1.sif, Docker container: https://hub.docker.com/r/10jll/scmultimap/tags*

**03_generate_pairs_to_test_PMACS.R**
Using lifted over credible set from Credible_set_liftOver_PMACS.R and peaks from convert_rds_GWAS_PMACS.R, this generates a list of gene-peak pairs to test. This script generates all gene peak links from a prescribed peak set to all genes with at least 50 counts within the dataset that are within 500 kb of the peak. This is done for (a) all peaks that lie within a highly credible set, (b) peaks within 1kb of a highly credible set (c) all peaks within a highly credible set region (1kb padding), and (d) all peaks within a GWAS region.  *Apptainer container used: scmultimap_version1.sif, Docker container: https://hub.docker.com/r/10jll/scmultimap/tags*

**04_test_gene_peak_links.R**
Uses scMultiMap to iteratively test each gene peak combination 100 times for downsampled for both number of samples tested and number of cells per sample. This is done for fetal samples and adult samples independently (7 samples per downsample with 4106 cells -- for smallest sample size), recording p-adjusted value and test statistic for each test. *Apptainer container used: scmultimap_version1.sif, Docker container: https://hub.docker.com/r/10jll/scmultimap/tags*

