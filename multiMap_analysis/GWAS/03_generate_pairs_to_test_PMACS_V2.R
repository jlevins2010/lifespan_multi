#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Seurat)
  library(Matrix)
})

# ==============================================================================
# 1. CONFIGURATION
# ==============================================================================
cs_file        <- "/home/levinsj/MultiOme/Analysis/GWAS/credible_set/highly_credible_hg38.csv"
peaks_file     <- "/home/levinsj/MultiOme/MergedObjects/R_objects/conversion_files/human_ATAC/var_names_multi_only_adata.csv"
genes_gtf      <- "/home/levinsj/MultiOme/genes.gtf"
seurat_path    <- "/home/levinsj/MultiOme/MergedObjects/R_objects/GWAS_paired_multiOme.rds"

gene_id_attr   <- "gene_name"    
min_gene_cnts  <- 50             

out_base_dir   <- "/home/levinsj/MultiOme/Analysis/GWAS/credible_set/link_tests/"
dir_snp_ovlp   <- file.path(out_base_dir, "01_snp_overlap_peaks")
dir_snp_1kb    <- file.path(out_base_dir, "02_snp_plus_1kb_peaks")
dir_cs_span    <- file.path(out_base_dir, "03_cs_region_peaks")
dir_gwas_loci  <- file.path(out_base_dir, "04_merged_gwas_loci_peaks")

flank_bp       <- 1000L        # 1 kb buffer on each side around each SNP
cs_flank_bp    <- 1000L        # 1 kb buffer added to each edge of each CS region
cis_window_bp  <- 500000L      # 1 Mb window around genes
use_tss_only   <- TRUE         # TRUE = anchor at gene TSS; FALSE = test gene body within +/- 1 Mb
peak_0based    <- TRUE         # TRUE if chr:start-end uses 0-based half-open start

dir.create(dir_snp_ovlp,  recursive = TRUE, showWarnings = FALSE)
dir.create(dir_snp_1kb,   recursive = TRUE, showWarnings = FALSE)
dir.create(dir_cs_span,   recursive = TRUE, showWarnings = FALSE)
dir.create(dir_gwas_loci, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 2. LOAD CREDIBLE SETS & MERGED GWAS LOCI (hg38)
# ==============================================================================
raw_lines <- readLines(cs_file, warn = FALSE)
raw_lines <- gsub("\r", "", raw_lines, fixed = TRUE)
raw_lines <- trimws(raw_lines)
raw_lines <- raw_lines[nzchar(raw_lines)]

record_start_re <- "^(Merged GWAS loci[[:space:]]*,|chr[0-9XYM]+_[0-9]+_[0-9]+[[:space:]]*,)"
has_record_starts <- any(grepl(record_start_re, raw_lines, ignore.case = TRUE))

if (has_record_starts) {
  merged_lines <- character()
  for (ln in raw_lines) {
    if (length(merged_lines) == 0L || grepl(record_start_re, ln, ignore.case = TRUE)) {
      merged_lines <- c(merged_lines, ln)
    } else {
      idx <- length(merged_lines)
      sep_str <- if (grepl("[A-Za-z]$", merged_lines[idx]) && grepl("^[A-Za-z]", ln)) " " else ""
      merged_lines[idx] <- paste0(merged_lines[idx], sep_str, ln)
    }
  }
} else {
  merged_lines <- raw_lines
}

has_header <- length(merged_lines) > 0L && grepl("^Merged GWAS loci[[:space:]]*,", merged_lines[1], ignore.case = TRUE)
data_lines <- if (has_header) merged_lines[-1L] else merged_lines

locus_vec <- ifelse(
  grepl("^[^,]+,", data_lines),
  trimws(sub("^([^,]+),.*$", "\\1", data_lines)),
  NA_character_
)

cs_vec <- ifelse(
  grepl("[^,]*-CS-[^,]*", data_lines),
  trimws(sub("^.*?(chr[0-9XYM]+_[0-9]+_[0-9]+-CS-[^,]+).*$", "\\1", data_lines, ignore.case = TRUE)),
  NA_character_
)

tail_re <- "^.*,(chr[0-9XYM]+|[0-9XYM]+)[[:space:]]*,[[:space:]]*([0-9]+)[[:space:]]*$"
chr_vec <- ifelse(
  grepl(tail_re, data_lines, ignore.case = TRUE),
  trimws(sub(tail_re, "\\1", data_lines, ignore.case = TRUE)),
  NA_character_
)
pos_str_vec <- ifelse(
  grepl(tail_re, data_lines, ignore.case = TRUE),
  trimws(sub(tail_re, "\\2", data_lines, ignore.case = TRUE)),
  NA_character_
)

cs_dt <- data.table(
  locus_id = locus_vec,
  cs_id    = cs_vec,
  chr_raw  = chr_vec,
  pos_raw  = pos_str_vec
)

if (any(is.na(cs_dt$chr_raw) | is.na(cs_dt$pos_raw))) {
  dt_try <- tryCatch(
    fread(text = paste(merged_lines, collapse = "\n"), sep = ",", fill = TRUE),
    error = function(e) NULL
  )
  if (!is.null(dt_try) && nrow(dt_try) == nrow(cs_dt)) {
    setnames(dt_try, gsub("[[:space:]]+", " ", trimws(names(dt_try))))
    chr_col <- intersect(c("chr_hg38", "Chromosome", "chr"), names(dt_try))[1]
    pos_col <- intersect(c("pos_hg38", "Position", "pos"), names(dt_try))[1]
    v14_col <- intersect(c("V14", "CARMA Credible Set", "CARMA_Credible_Set"), names(dt_try))[1]
    if (!is.na(chr_col)) {
      cs_dt[is.na(chr_raw), chr_raw := trimws(as.character(dt_try[[chr_col]])[is.na(chr_raw)])]
    }
    if (!is.na(pos_col)) {
      cs_dt[is.na(pos_raw), pos_raw := gsub("[^0-9]", "", as.character(dt_try[[pos_col]])[is.na(pos_raw)])]
    }
    if (!is.na(v14_col)) {
      cs_dt[is.na(cs_id) | !nzchar(cs_id), cs_id := trimws(as.character(dt_try[[v14_col]])[is.na(cs_id) | !nzchar(cs_id)])]
    }
  }
}

cs_dt[, chr := ifelse(
  is.na(chr_raw) | !nzchar(chr_raw),
  NA_character_,
  ifelse(grepl("^chr", chr_raw, ignore.case = TRUE), chr_raw, paste0("chr", chr_raw))
)]
cs_dt[, pos := suppressWarnings(as.integer(pos_raw))]
cs_dt[is.na(cs_id) | !nzchar(cs_id), cs_id := paste0(locus_id, "_row", .I)]

cs_dt <- cs_dt[!is.na(chr) & nzchar(chr) & !is.na(pos) & !is.na(cs_id) & nzchar(cs_id)]
if (nrow(cs_dt) == 0L) {
  stop("No valid SNPs parsed from ", cs_file, ". First 3 data_lines: ",
       paste(head(data_lines, 3), collapse = " || "))
}

message("Loaded ", nrow(cs_dt), " valid SNPs across ", uniqueN(cs_dt$cs_id),
        " credible sets and ", uniqueN(cs_dt$locus_id), " merged GWAS loci.")

# 2A. SNP- and credible-set-based GRanges objects (CS span padded by +/- cs_flank_bp)
snp_gr <- GRanges(
  seqnames  = cs_dt$chr,
  ranges    = IRanges(start = cs_dt$pos, end = cs_dt$pos),
  region_id = cs_dt$cs_id
)

snp_1kb_gr <- GRanges(
  seqnames  = cs_dt$chr,
  ranges    = IRanges(
    start = pmax(1L, cs_dt$pos - flank_bp),
    end   = cs_dt$pos + flank_bp
  ),
  region_id = cs_dt$cs_id
)

cs_bounds <- cs_dt[, .(
  chr      = chr[1],
  cs_start = pmax(1L, min(pos) - cs_flank_bp),
  cs_end   = max(pos) + cs_flank_bp,
  n_snps   = .N
), by = cs_id]

cs_span_gr <- GRanges(
  seqnames  = cs_bounds$chr,
  ranges    = IRanges(start = cs_bounds$cs_start, end = cs_bounds$cs_end),
  region_id = cs_bounds$cs_id
)

# 2B. Merged GWAS loci GRanges parsed from "<chr>_<start>_<end>"
loci_dt <- unique(cs_dt[!is.na(locus_id) & nzchar(locus_id), .(locus_id)])
loci_dt[, c("l_chr", "l_start_str", "l_end_str") := tstrsplit(locus_id, "_", fixed = TRUE)]
loci_dt[, l_start := suppressWarnings(as.integer(gsub("[^0-9]", "", l_start_str)))]
loci_dt[, l_end   := suppressWarnings(as.integer(gsub("[^0-9]", "", l_end_str)))]
loci_dt[!is.na(l_chr) & nzchar(l_chr) & !grepl("^chr", l_chr, ignore.case = TRUE),
        l_chr := paste0("chr", l_chr)]

bad_loci <- loci_dt[is.na(l_chr) | is.na(l_start) | is.na(l_end) | l_end < l_start, locus_id]
if (length(bad_loci) > 0L) {
  fallback_dt <- cs_dt[locus_id %in% bad_loci, .(
    f_chr   = chr[1],
    f_start = min(pos),
    f_end   = max(pos)
  ), by = locus_id]
  loci_dt[fallback_dt, on = "locus_id", `:=`(
    l_chr   = fifelse(is.na(l_chr), f_chr, l_chr),
    l_start = fifelse(is.na(l_start), f_start, l_start),
    l_end   = fifelse(is.na(l_end), f_end, l_end)
  )]
}

loci_dt <- loci_dt[!is.na(l_chr) & !is.na(l_start) & !is.na(l_end) & l_end >= l_start]

gwas_loci_gr <- GRanges(
  seqnames  = loci_dt$l_chr,
  ranges    = IRanges(start = loci_dt$l_start, end = loci_dt$l_end),
  region_id = loci_dt$locus_id
)

# ==============================================================================
# 3. LOAD PEAKS FROM var_names_multi_only_adata.csv (chr:start-end)
# ==============================================================================
peaks_raw <- fread(peaks_file)
peak_col  <- names(peaks_raw)[1]
peaks_dt  <- data.table(peak_id = trimws(as.character(peaks_raw[[peak_col]])))
peaks_dt  <- peaks_dt[!is.na(peak_id) & nzchar(peak_id)]

peaks_dt[, c("chr", "coords") := tstrsplit(peak_id, ":", fixed = TRUE)]
peaks_dt[, c("start_raw", "end_raw") := tstrsplit(coords, "-", fixed = TRUE)]
peaks_dt[, start := as.integer(start_raw) + if (peak_0based) 1L else 0L]
peaks_dt[, end   := as.integer(end_raw)]
peaks_dt[!grepl("^chr", chr, ignore.case = TRUE), chr := paste0("chr", chr)]
peaks_dt <- peaks_dt[!is.na(chr) & !is.na(start) & !is.na(end)]

peaks_gr <- GRanges(
  seqnames = peaks_dt$chr,
  ranges   = IRanges(start = peaks_dt$start, end = peaks_dt$end),
  peak_id  = peaks_dt$peak_id
)

# ==============================================================================
# 4. LOAD GENES FROM GTF & SUBSET BY SEURAT TOTAL COUNTS (>= 50)
# ==============================================================================
extract_gtf_attr <- function(attr_vec, key) {
  pattern <- paste0(".*", key, "[[:space:]]+\"([^\"]+)\".*")
  matched <- grepl(pattern, attr_vec)
  out <- rep(NA_character_, length(attr_vec))
  out[matched] <- sub(pattern, "\\1", attr_vec[matched])
  out
}

get_gene_total_counts <- function(seu_obj, assay_name = "RNA") {
  target_assay <- if (assay_name %in% Assays(seu_obj)) assay_name else DefaultAssay(seu_obj)
  assay_obj <- seu_obj[[target_assay]]
  
  if (inherits(assay_obj, "Assay5")) {
    cnt_layers <- grep("^counts", Layers(assay_obj), value = TRUE)
    if (length(cnt_layers) == 0L) {
      stop("No counts layer found in Assay5 '", target_assay, "'.")
    }
    totals <- NULL
    for (lyr in cnt_layers) {
      mat <- LayerData(seu_obj, assay = target_assay, layer = lyr)
      rs  <- Matrix::rowSums(mat)
      totals <- if (is.null(totals)) rs else totals + rs[names(totals)]
    }
    return(totals)
  } else {
    mat <- GetAssayData(seu_obj, assay = target_assay, slot = "counts")
    return(Matrix::rowSums(mat))
  }
}

seu_obj <- readRDS(seurat_path)
gene_totals <- get_gene_total_counts(seu_obj, assay_name = "RNA")
keep_genes  <- names(gene_totals)[!is.na(gene_totals) & gene_totals >= min_gene_cnts]
rm(seu_obj)
gc(verbose = FALSE)

message("Genes in Seurat with >= ", min_gene_cnts, " total counts: ", length(keep_genes))

gtf_raw <- fread(
  genes_gtf,
  sep       = "\t",
  skip      = "##",
  header    = FALSE,
  quote     = "",
  col.names = c("seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attribute")
)

genes_dt <- gtf_raw[feature == "gene", .(
  chr     = as.character(seqname),
  start   = as.integer(start),
  end     = as.integer(end),
  strand  = as.character(strand),
  gene_id = extract_gtf_attr(attribute, gene_id_attr)
)]

genes_dt[!grepl("^chr", chr, ignore.case = TRUE), chr := paste0("chr", chr)]
genes_dt <- genes_dt[
  !is.na(chr) & !is.na(start) & !is.na(end) &
    !is.na(gene_id) & nzchar(gene_id) &
    gene_id %in% keep_genes
]

message("GTF genes retained after count filter: ", uniqueN(genes_dt$gene_id))

if (use_tss_only) {
  genes_dt[, anchor_pos := ifelse(strand == "-", end, start)]
  genes_gr <- GRanges(
    seqnames = genes_dt$chr,
    ranges   = IRanges(start = genes_dt$anchor_pos, end = genes_dt$anchor_pos),
    gene_id  = genes_dt$gene_id,
    strand   = genes_dt$strand
  )
} else {
  genes_gr <- GRanges(
    seqnames = genes_dt$chr,
    ranges   = IRanges(start = genes_dt$start, end = genes_dt$end),
    gene_id  = genes_dt$gene_id,
    strand   = genes_dt$strand
  )
}

# ==============================================================================
# 5. HELPER FUNCTION: REGIONS -> PEAKS -> GENES WITHIN 1 MB
# ==============================================================================
build_region_gene_peak_links <- function(regions_gr, peaks_gr, genes_gr,
                                         id_col = "cs_id", window_bp = 1000000L) {
  if (length(regions_gr) == 0L) {
    out <- data.table(x = character(), peak_id = character(), gene_id = character())
    setnames(out, "x", id_col)
    return(out)
  }
  
  ov_rp <- findOverlaps(regions_gr, peaks_gr, ignore.strand = TRUE)
  if (length(ov_rp) == 0L) {
    out <- data.table(x = character(), peak_id = character(), gene_id = character())
    setnames(out, "x", id_col)
    return(out)
  }
  
  rp_dt <- data.table(
    region_val = mcols(regions_gr)$region_id[queryHits(ov_rp)],
    peak_idx   = subjectHits(ov_rp),
    peak_id    = mcols(peaks_gr)$peak_id[subjectHits(ov_rp)]
  )
  setnames(rp_dt, "region_val", id_col)
  rp_dt <- unique(rp_dt, by = c(id_col, "peak_idx", "peak_id"))
  
  unique_peak_idx <- sort(unique(rp_dt$peak_idx))
  sel_peaks_gr    <- peaks_gr[unique_peak_idx]
  
  ov_pg <- findOverlaps(
    sel_peaks_gr,
    genes_gr,
    maxgap        = window_bp,
    ignore.strand = TRUE
  )
  if (length(ov_pg) == 0L) {
    out <- data.table(x = character(), peak_id = character(), gene_id = character())
    setnames(out, "x", id_col)
    return(out)
  }
  
  pg_dt <- data.table(
    peak_idx = unique_peak_idx[queryHits(ov_pg)],
    gene_id  = mcols(genes_gr)$gene_id[subjectHits(ov_pg)]
  )
  pg_dt <- unique(pg_dt, by = c("peak_idx", "gene_id"))
  
  links_dt <- merge(rp_dt, pg_dt, by = "peak_idx", allow.cartesian = TRUE)
  links_dt <- unique(links_dt[, .SD, .SDcols = c(id_col, "peak_id", "gene_id")])
  setorderv(links_dt, c(id_col, "gene_id", "peak_id"))
  links_dt[]
}

# ==============================================================================
# 6. GENERATE AND WRITE ALL 4 SETS TO SEPARATE FOLDERS
# ==============================================================================
links_snp_ovlp  <- build_region_gene_peak_links(snp_gr,       peaks_gr, genes_gr, "cs_id",    cis_window_bp)
links_snp_1kb   <- build_region_gene_peak_links(snp_1kb_gr,   peaks_gr, genes_gr, "cs_id",    cis_window_bp)
links_cs_span   <- build_region_gene_peak_links(cs_span_gr,   peaks_gr, genes_gr, "cs_id",    cis_window_bp)
links_gwas_loci <- build_region_gene_peak_links(gwas_loci_gr, peaks_gr, genes_gr, "locus_id", cis_window_bp)

fwrite(links_snp_ovlp,  file.path(dir_snp_ovlp,  "gene_peak_links_snp_overlap.tsv"),     sep = "\t")
fwrite(links_snp_1kb,   file.path(dir_snp_1kb,   "gene_peak_links_snp_plus_1kb.tsv"),    sep = "\t")
fwrite(links_cs_span,   file.path(dir_cs_span,   "gene_peak_links_cs_region.tsv"),      sep = "\t")
fwrite(links_gwas_loci, file.path(dir_gwas_loci, "gene_peak_links_merged_gwas_loci.tsv"), sep = "\t")

message("Done. Link counts: ",
        "SNP-overlap = ", nrow(links_snp_ovlp),
        ", SNP+1kb = ", nrow(links_snp_1kb),
        ", CS-region (+1kb edges) = ", nrow(links_cs_span),
        ", Merged-GWAS-loci = ", nrow(links_gwas_loci))
