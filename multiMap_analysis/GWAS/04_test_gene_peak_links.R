suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(dplyr)
  library(GenomicRanges)
  library(scMultiMap)
  library(Signac)
})

# ------------------------------------------------------------------------------
# 1. PATHS & PARAMETERS
# ------------------------------------------------------------------------------
seurat_path <- "/home/levinsj/MultiOme/MergedObjects/R_objects/GWAS_paired_multiOme.rds"
gene_peaks_path <- "/home/levinsj/MultiOme/Analysis/GWAS/credible_set/link_tests/04_merged_gwas_loci_peaks/gene_peak_links_merged_gwas_loci.tsv" ### Altered for each peak set-- change this accordingly.
cs_path <- "/home/levinsj/MultiOme/Analysis/GWAS/credible_set/highly_credible_hg38.csv"
out_dir <- "/home/levinsj/MultiOme/credible_set/link_tests/04_merged_gwas_loci_peaks/scmultimap_downsampling" ### Altered for each peak set-- change this accordingly.
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Choose which loci from the gene-peaks table to run:
#   "first" -> first unique locus (fast test)
#   "all"   -> all unique loci in gene_peaks_path
#   c(...)  -> specific locus_id values, e.g. c("chr10_99473294_100155816")
loci_to_run <- "all"

type_col <- "type"
sample_col <- "sample"
celltype_col <- "cellType"

min_cells_per_sample <- 4106L
n_cells_per_sample <- 4106L
n_fetal_samples <- 7L
n_adult_samples <- 7L
n_reps <- 100L
seed_val <- 42L

sanitize_filename <- function(x) {
  gsub("[^A-Za-z0-9._-]", "_", as.character(x))
}

norm_peak_key <- function(x) gsub(":", "-", x)

parse_peaks <- function(peak_vec) {
  clean <- gsub(":", "-", peak_vec)
  parts <- tstrsplit(clean, "-", fixed = TRUE)
  data.table(
    peak = peak_vec,
    peak_chr = as.character(parts[[1]]),
    peak_start = as.integer(parts[[2]]),
    peak_end = as.integer(parts[[3]])
  )
}

# ------------------------------------------------------------------------------
# 2. LOAD INPUTS & RESOLVE LOCI FROM GENE-PEAKS DATA
# ------------------------------------------------------------------------------
links_raw <- fread(gene_peaks_path, sep = "\t")
setnames(links_raw, old = c(1L, 2L, 3L), new = c("locus_id", "peak", "gene"))
links_raw[, `:=`(
  locus_id = as.character(locus_id),
  peak = as.character(peak),
  gene = as.character(gene)
)]

cs_dt <- fread(cs_path)
setnames(
  cs_dt,
  old = c(
    "Merged GWAS loci",
    "Chromosome",
    "Position",
    "CARMA posterior inclusion probability (PIP)",
    "CARMA Credible Set"
  ),
  new = c("locus_id", "chr", "pos", "pip", "cs_label"),
  skip_absent = TRUE
)
if (!"cs_id" %in% names(cs_dt)) {
  if ("V12" %in% names(cs_dt)) {
    cs_dt[, cs_id := fifelse(
      !is.na(V12) & nzchar(as.character(V12)),
      as.character(V12),
      paste0(locus_id, "-", cs_label)
    )]
  } else {
    cs_dt[, cs_id := paste0(locus_id, "-", cs_label)]
  }
}
cs_dt[, `:=`(
  locus_id = as.character(locus_id),
  chr = as.character(chr),
  pos = as.integer(pos),
  pip = as.numeric(pip),
  RSID = as.character(RSID),
  cs_id = as.character(cs_id)
)]
cs_dt[!is.na(chr) & nzchar(chr) & !startsWith(chr, "chr"), chr := paste0("chr", chr)]

if (!"cs_id" %in% names(links_raw)) {
  locus_cs_map <- unique(
    cs_dt[!is.na(locus_id) & nzchar(locus_id) & !is.na(cs_id) & nzchar(cs_id), .(locus_id, cs_id)]
  )
  links_raw <- merge(links_raw, locus_cs_map, by = "locus_id", all.x = TRUE, allow.cartesian = TRUE)
  links_raw[is.na(cs_id) | !nzchar(cs_id), cs_id := locus_id]
} else {
  links_raw[, cs_id := as.character(cs_id)]
}

stopifnot(all(c("cs_id", "peak", "gene") %in% names(links_raw)))
links_all <- unique(links_raw[!is.na(locus_id) & nzchar(locus_id), .(locus_id, cs_id, peak, gene)])
rm(links_raw)
stopifnot(nrow(links_all) > 0L)

all_available_loci <- unique(links_all$locus_id)

target_loci <- if (identical(loci_to_run, "first")) {
  all_available_loci[1L]
} else if (identical(loci_to_run, "all")) {
  all_available_loci
} else {
  intersect(as.character(loci_to_run), all_available_loci)
}
stopifnot(length(target_loci) >= 1L)
message("Loci selected (", length(target_loci), "): ", paste(target_loci, collapse = ", "))

cs_valid <- cs_dt[!is.na(chr) & nzchar(chr) & !is.na(pos)]
gr_cs <- if (nrow(cs_valid) > 0L) {
  GRanges(
    seqnames = cs_valid$chr,
    ranges = IRanges(start = cs_valid$pos, end = cs_valid$pos),
    cs_id = cs_valid$cs_id,
    rsid = cs_valid$RSID,
    pip = cs_valid$pip
  )
} else {
  NULL
}

cs_lead_rsid <- cs_valid[
  !is.na(cs_id) & nzchar(cs_id) & !is.na(RSID) & nzchar(RSID)][
    order(-pip, na.last = TRUE),
    .(cs_lead_rsid = RSID[1L]),
    by = cs_id
  ]

map_peak_to_rsid <- function(links_dt) {
  out <- merge(copy(links_dt), cs_lead_rsid, by = "cs_id", all.x = TRUE)
  out[, rsid := cs_lead_rsid]
  out[, cs_lead_rsid := NULL]
  
  if (!is.null(gr_cs) && length(gr_cs) > 0L && nrow(out) > 0L) {
    p_dt <- parse_peaks(unique(out$peak))
    gr_p <- GRanges(
      seqnames = p_dt$peak_chr,
      ranges = IRanges(start = p_dt$peak_start, end = p_dt$peak_end),
      peak = p_dt$peak
    )
    hits <- findOverlaps(gr_p, gr_cs)
    if (length(hits) > 0L) {
      ov_dt <- data.table(
        peak = mcols(gr_p)$peak[queryHits(hits)],
        cs_id = mcols(gr_cs)$cs_id[subjectHits(hits)],
        ov_rsid = mcols(gr_cs)$rsid[subjectHits(hits)],
        ov_pip = mcols(gr_cs)$pip[subjectHits(hits)]
      )[!is.na(ov_rsid) & nzchar(ov_rsid)]
      if (nrow(ov_dt) > 0L) {
        best_ov <- ov_dt[order(-ov_pip, na.last = TRUE), .(peak_rsid = ov_rsid[1L]), by = .(cs_id, peak)]
        out <- merge(out, best_ov, by = c("cs_id", "peak"), all.x = TRUE)
        out[!is.na(peak_rsid) & nzchar(peak_rsid), rsid := peak_rsid]
        out[, peak_rsid := NULL]
      }
    }
  }
  out
}

seu <- readRDS(seurat_path)
names(seu@meta.data)[names(seu@meta.data) == "V3"] <- "cellType"
names(seu@meta.data)[names(seu@meta.data) == "V4"] <- "type"
names(seu@meta.data)[names(seu@meta.data) == "orig.ident"] <- "sample"

stopifnot(
  type_col %in% names(seu@meta.data),
  sample_col %in% names(seu@meta.data),
  celltype_col %in% names(seu@meta.data)
)

meta_all <- as.data.table(seu@meta.data, keep.rownames = "cell_id")
meta_all[, type_lower := tolower(as.character(get(type_col)))]

gene_assay_name <- if ("RNA" %in% Assays(seu)) "RNA" else DefaultAssay(seu)
peak_assay_name <- if ("ATAC" %in% Assays(seu)) "ATAC" else if ("peak" %in% Assays(seu)) "peak" else stop("No ATAC or peak assay found in Seurat object.")

# ------------------------------------------------------------------------------
# 3. CELL COUNTS PER SAMPLE BY TYPE & FILTER (< min_cells_per_sample CELLS)
# ------------------------------------------------------------------------------
sample_counts_by_type <- meta_all[
  ,
  .(n_cells = .N),
  by = list(
    type_grp = meta_all[[type_col]],
    sample_grp = meta_all[[sample_col]]
  )
]
setnames(sample_counts_by_type, c("type_grp", "sample_grp"), c(type_col, sample_col))
setorderv(sample_counts_by_type, cols = c(type_col, "n_cells"), order = c(1L, -1L))

fwrite(sample_counts_by_type, file.path(out_dir, "cells_per_sample_by_type.csv"))

eligible_samples <- sample_counts_by_type[n_cells >= min_cells_per_sample, get(sample_col)]
meta_eligible <- meta_all[get(sample_col) %in% eligible_samples]

# ------------------------------------------------------------------------------
# 4. PRE-SUBSET SEURAT OBJECT TO ELIGIBLE SAMPLES & SELECTED LOCUS FEATURES
# ------------------------------------------------------------------------------
genes_avail_all <- rownames(seu[[gene_assay_name]])
peaks_avail_all <- rownames(seu[[peak_assay_name]])
peak_map_all <- data.table(
  peak_assay = peaks_avail_all,
  peak_key = norm_peak_key(peaks_avail_all)
)[!duplicated(peak_key)]

links_selected_loci <- map_peak_to_rsid(links_all[locus_id %in% target_loci])
links_selected_loci[, peak_key := norm_peak_key(peak)]

links_tested_all <- merge(
  links_selected_loci[gene %in% genes_avail_all],
  peak_map_all,
  by = "peak_key",
  nomatch = 0L
)
stopifnot(nrow(links_tested_all) > 0L)

keep_cells <- intersect(unique(meta_eligible$cell_id), colnames(seu))
keep_genes <- intersect(unique(links_tested_all$gene), genes_avail_all)
keep_peaks <- intersect(unique(links_tested_all$peak_assay), peaks_avail_all)

seu_subset_all <- subset(seu, cells = keep_cells)
seu_subset_all[[gene_assay_name]] <- subset(seu_subset_all[[gene_assay_name]], features = keep_genes)
seu_subset_all[[peak_assay_name]] <- subset(seu_subset_all[[peak_assay_name]], features = keep_peaks)

rm(seu)
gc(verbose = FALSE)

meta_sub <- meta_eligible[cell_id %in% colnames(seu_subset_all)]

fetal_pool <- unique(meta_sub[type_lower == "fetal", get(sample_col)])
adult_pool <- unique(meta_sub[type_lower == "adult", get(sample_col)])
stopifnot(length(fetal_pool) >= n_fetal_samples, length(adult_pool) >= n_adult_samples)

conditions_cfg <- list(
  list(label = "Fetal", pool = fetal_pool, n_samples = n_fetal_samples, offset = 1000000L),
  list(label = "Adult", pool = adult_pool, n_samples = n_adult_samples, offset = 2000000L)
)

# ------------------------------------------------------------------------------
# 5. REPLICATE SAMPLING & scMultiMap RUNNER
# ------------------------------------------------------------------------------
sample_cells_with_batch <- function(meta_dt, sample_ids, n_per_sample, seed) {
  set.seed(seed)
  rbindlist(lapply(sample_ids, function(sid) {
    s_cells <- meta_dt[get(sample_col) == sid, cell_id]
    chosen <- sample(s_cells, size = min(length(s_cells), n_per_sample), replace = FALSE)
    data.table(cell_id = chosen, batch = as.character(sid))
  }))
}

run_single_replicate <- function(
    seu_obj,
    meta_dt,
    locus_links_dt,
    sample_pool,
    n_samples,
    n_cells,
    sample_type_label,
    rep_num,
    seed_base
) {
  set.seed(seed_base)
  chosen_samples <- sample(sample_pool, size = n_samples, replace = FALSE)
  
  cb_dt <- sample_cells_with_batch(
    meta_dt = meta_dt,
    sample_ids = chosen_samples,
    n_per_sample = n_cells,
    seed = seed_base + 20L
  )
  
  seu_sub <- subset(seu_obj, cells = cb_dt$cell_id)
  bsample_vec <- cb_dt$batch[match(colnames(seu_sub), cb_dt$cell_id)]
  
  pairs_df <- as.data.frame(unique(locus_links_dt[, .(gene = gene, peak = peak_assay)]))
  
  scmm_res <- tryCatch({
    scMultiMap(
      obj = seu_sub,
      pairs_df = pairs_df,
      bsample = bsample_vec,
      gene_assay = gene_assay_name,
      peak_assay = peak_assay_name,
      p.adjust.method = "BH",
      verbose = FALSE
    )
  }, error = function(e) {
    warning("scMultiMap failed (", sample_type_label, " rep ", rep_num, "): ", conditionMessage(e))
    NULL
  })
  
  rm(seu_sub)
  gc(verbose = FALSE)
  
  out_dt <- copy(locus_links_dt[, .(locus_id, cs_id, peak, gene, rsid, peak_key)])
  out_dt[, `:=`(
    test_score = NA_real_,
    p_adj = NA_real_,
    covar = NA_character_,
    sample_type = sample_type_label,
    replicate = as.integer(rep_num)
  )]
  
  out_cols <- c(
    "locus_id", "cs_id", "peak", "gene", "rsid",
    "test_score", "p_adj", "covar", "sample_type", "replicate"
  )
  
  if (is.null(scmm_res)) {
    return(out_dt[, ..out_cols])
  }
  
  mm_dt <- as.data.table(scmm_res)
  if ("peak" %in% names(mm_dt)) {
    mm_dt[, peak_key := norm_peak_key(peak)]
  } else if ("peak_assay" %in% names(mm_dt)) {
    mm_dt[, peak_key := norm_peak_key(peak_assay)]
  }
  
  mm_dt[, covar_str := as.character(covar)]
  mm_clean <- unique(
    mm_dt[, .(gene, peak_key, test_stat, padj, covar_str)],
    by = c("gene", "peak_key")
  )
  
  merged_dt <- merge(out_dt, mm_clean, by = c("gene", "peak_key"), all.x = TRUE)
  merged_dt[, `:=`(
    test_score = as.numeric(test_stat),
    p_adj = as.numeric(padj),
    covar = covar_str
  )]
  
  merged_dt[, ..out_cols]
}

# ------------------------------------------------------------------------------
# 6. RUN EACH SELECTED LOCUS INTO ITS OWN CSV FILE
# ------------------------------------------------------------------------------
for (locus_idx in seq_along(target_loci)) {
  cur_locus <- target_loci[locus_idx]
  locus_links <- links_tested_all[locus_id == cur_locus]
  if (nrow(locus_links) == 0L) next
  
  message("[", locus_idx, "/", length(target_loci), "] Running locus: ", cur_locus)
  
  locus_dt <- rbindlist(lapply(conditions_cfg, function(cfg) {
    rbindlist(lapply(seq_len(n_reps), function(r) {
      rep_seed <- seed_val + (locus_idx + 10L) + cfg$offset + (r * 10L)
      run_single_replicate(
        seu_obj = seu_subset_all,
        meta_dt = meta_sub,
        locus_links_dt = locus_links,
        sample_pool = cfg$pool,
        n_samples = cfg$n_samples,
        n_cells = n_cells_per_sample,
        sample_type_label = cfg$label,
        rep_num = r,
        seed_base = rep_seed
      )
    }))
  }))
  
  locus_file <- file.path(
    out_dir,
    paste0("scmultimap_locus_", sanitize_filename(cur_locus), "_", n_reps, "_reps.csv")
  )
  fwrite(locus_dt, locus_file)
  message("  -> Saved ", nrow(locus_dt), " rows to ", locus_file)
}
