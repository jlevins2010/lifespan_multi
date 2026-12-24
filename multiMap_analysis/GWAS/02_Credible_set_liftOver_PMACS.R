library(data.table)
library(GenomicRanges)
library(GenomeInfoDb)
library(rtracklayer)

chain_path  <- "/home/levinsj/MultiOme/Analysis/GWAS/hg19ToHg38.over.chain"
input_file  <- "/home/levinsj/MultiOme/Analysis/GWAS/credible_set/highly_credible_hg19.csv"
output_file <- "/home/levinsj/MultiOme/Analysis/GWAS/credible_set/highly_credible_hg38.csv"

normalize_chr <- function(x) {
  out <- as.character(x)
  out[out %in% c("23", "chr23")] <- "chrX"
  out[out %in% c("24", "chr24")] <- "chrY"
  out[out %in% c("25", "MT", "chrMT")] <- "chrM"
  out[!grepl("^chr", out)] <- paste0("chr", out[!grepl("^chr", out)])
  out
}

df <- fread(input_file)
df[, row_id := .I]
df[, locus_hg19 := `Merged GWAS loci`]

# 1. Normalize variant Chromosome to UCSC style (hg19) and lift variant Position
df[, chr_ucsc := normalize_chr(Chromosome)]

hg19_var_gr <- makeGRangesFromDataFrame(
  df,
  seqnames.field = "chr_ucsc",
  start.field = "Position",
  end.field = "Position",
  keep.extra.columns = FALSE,
  starts.in.df.are.0based = FALSE
)
mcols(hg19_var_gr)$row_id <- df$row_id

chain <- import.chain(chain_path)
var_lifted_list <- liftOver(hg19_var_gr, chain)
var_n <- elementNROWS(var_lifted_list)

cat(sprintf(
  "Variants -> Total: %d | 1-to-1: %d | Unmapped: %d | Multi-mapped: %d\n",
  length(var_lifted_list), sum(var_n == 1), sum(var_n == 0), sum(var_n > 1)
))

var_1to1 <- unlist(var_lifted_list[var_n == 1], use.names = FALSE)
matched_ids <- mcols(var_1to1)$row_id

df_hg38 <- df[matched_ids]
df_hg38[, `:=`(
  Chromosome = as.character(seqnames(var_1to1)),
  Position   = start(var_1to1)
)]

# 2. Lift unique locus endpoints (start and end as individual 1-bp positions)
loci_dt <- unique(df_hg38[, .(locus_hg19)])
loci_dt[, c("l_chr", "l_start", "l_end") := tstrsplit(locus_hg19, "_", fixed = TRUE)]
loci_dt[, `:=`(
  l_chr   = normalize_chr(l_chr),
  l_start = as.integer(l_start),
  l_end   = as.integer(l_end)
)]

endpoints_dt <- rbindlist(list(
  loci_dt[, .(locus_hg19, endpoint = "start", chr = l_chr, pos = l_start)],
  loci_dt[, .(locus_hg19, endpoint = "end",   chr = l_chr, pos = l_end)]
))

hg19_ep_gr <- GRanges(
  seqnames   = endpoints_dt$chr,
  ranges     = IRanges(start = endpoints_dt$pos, end = endpoints_dt$pos),
  locus_hg19 = endpoints_dt$locus_hg19,
  endpoint   = endpoints_dt$endpoint
)

ep_lifted_list <- liftOver(hg19_ep_gr, chain)
ep_n <- elementNROWS(ep_lifted_list)

cat(sprintf(
  "Locus endpoints -> Total: %d | 1-to-1: %d | Unmapped: %d | Multi-mapped: %d\n",
  length(ep_lifted_list), sum(ep_n == 1), sum(ep_n == 0), sum(ep_n > 1)
))

ep_1to1 <- unlist(ep_lifted_list[ep_n == 1], use.names = FALSE)
ep_mapped_dt <- data.table(
  locus_hg19 = mcols(ep_1to1)$locus_hg19,
  endpoint   = mcols(ep_1to1)$endpoint,
  chr_38     = as.character(seqnames(ep_1to1)),
  pos_38     = start(ep_1to1)
)

starts_38 <- ep_mapped_dt[endpoint == "start", .(locus_hg19, start_chr = chr_38, start_pos = pos_38)]
ends_38   <- ep_mapped_dt[endpoint == "end",   .(locus_hg19, end_chr   = chr_38, end_pos   = pos_38)]

loci_endpoints_38 <- merge(starts_38, ends_38, by = "locus_hg19")

# Require both endpoints on the same hg38 chromosome and ordered start <= end
loci_endpoints_38[
  start_chr == end_chr & start_pos <= end_pos,
  locus_hg38 := paste0(start_chr, "_", start_pos, "_", end_pos)
]

loci_dt <- loci_endpoints_38[, .(locus_hg19, locus_hg38)][loci_dt, on = "locus_hg19"]
loci_dt[is.na(locus_hg38), locus_hg38 := locus_hg19]

cat(sprintf(
  "Loci reconstructed from 1-to-1 endpoints -> %d / %d\n",
  sum(loci_dt$locus_hg38 != loci_dt$locus_hg19), nrow(loci_dt)
))

# Update `Merged GWAS loci` in place and drop helper / hg19 columns
df_hg38[loci_dt, on = "locus_hg19", `Merged GWAS loci` := i.locus_hg38]
df_hg38[, c("row_id", "chr_ucsc", "locus_hg19") := NULL]

print(head(df_hg38[, .(`Merged GWAS loci`, Chromosome, Position)]))

# 3. Save hg38 table
fwrite(df_hg38, output_file, sep = ",")
