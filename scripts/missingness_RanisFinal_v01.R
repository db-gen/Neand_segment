# missingness_RanisFinal_v01.R
# Missing-genotype report for the PLINK dataset RanisFinal_v01.
# The source folder is only ever read; everything is written to out_dir.
#
# Run in RStudio, or:  Rscript D:/AI/R_Studio/Neand_segment/scripts/missingness_RanisFinal_v01.R

# ---- Settings -----------------------------------------------------------
work_dir  <- "D:/AI/R_Studio"
geno_file <- "D:/Documents/TEMP1/temp/CentralData/Central_8Msnp/RanisFinal/RanisFinal_v01"
out_dir   <- file.path(work_dir, "RanisFinal_v01_missingness")
plink_exe <- file.path(work_dir, "plink.exe")   # PLINK 1.9, not PuTTY's plink
memory_mb <- 4000
n_workers <- 4          # chromosomes processed at the same time
min_tail  <- 1000       # trailing no-calls in a row that count as a cut-off chromosome

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
raw_dir <- file.path(out_dir, "plink")
dir.create(raw_dir, showWarnings = FALSE)
src <- paste0(geno_file, c(".bed", ".bim", ".fam"))
stopifnot(file.exists(plink_exe), file.exists(src))
src_before <- file.info(src)[, c("size", "mtime")]

run_plink <- function(out, ..., mem = memory_mb) {
  status <- system2(plink_exe, c("--bfile", shQuote(geno_file), "--allow-no-sex",
                                 "--memory", mem, "--threads", 1, ...,
                                 "--out", shQuote(out)), stdout = FALSE)
  if (status != 0) stop("PLINK failed, see ", out, ".log")
}
read_imiss <- function(f) {
  read.table(f, header = TRUE, quote = "", comment.char = "",
             colClasses = c(FID = "character", IID = "character"),
             na.strings = c("NA", "nan", "NaN"))
}
save_csv <- function(x, name) {
  write.csv(x, file.path(out_dir, name), row.names = FALSE, quote = TRUE)
}

# ---- 1. Whole dataset ---------------------------------------------------
all_out <- file.path(raw_dir, "all")
run_plink(all_out, "--missing")
samples <- read_imiss(paste0(all_out, ".imiss"))[, c("FID", "IID", "N_MISS", "N_GENO", "F_MISS")]
stopifnot(!anyNA(samples$F_MISS), !anyDuplicated(samples$IID))
samples$F_MISS <- samples$N_MISS / samples$N_GENO      # full precision

# Groups come from the ID naming only:
#   IID ending .DG = high-coverage ancient genome; FID .DG otherwise = present-day
samples$group <- with(samples, ifelse(
  grepl("Chimp|Gorilla", FID),            "Ape outgroup", ifelse(
  grepl("Neanderthal|Denisova", FID),     "Archaic human", ifelse(
  grepl("\\.SG$", FID),                   "Shotgun (.SG)", ifelse(
  grepl("\\.DG$", IID),                   "Ancient diploid (.DG)",
                                          "Present-day (.DG)")))))
samples <- samples[order(samples$F_MISS), ]
save_csv(samples, "sample_missingness.csv")

pops <- do.call(rbind, lapply(split(samples, samples$FID), function(d) data.frame(
  FID = d$FID[1], group = d$group[1], n = nrow(d),
  mean_F_MISS = mean(d$F_MISS), min_F_MISS = min(d$F_MISS), max_F_MISS = max(d$F_MISS))))
save_csv(pops[order(-pops$mean_F_MISS), ], "population_missingness.csv")

groups <- do.call(rbind, lapply(split(samples, samples$group), function(d) data.frame(
  group = d$group[1], n = nrow(d), mean = mean(d$F_MISS), median = median(d$F_MISS),
  min = min(d$F_MISS), max = max(d$F_MISS), share_of_missing = sum(d$N_MISS))))
groups$share_of_missing <- groups$share_of_missing / sum(samples$N_MISS)
save_csv(groups[order(groups$median), ], "group_missingness.csv")

# ---- 2. Variants --------------------------------------------------------
v <- scan(paste0(all_out, ".lmiss"), skip = 1, quiet = TRUE,
          what = list(CHR = 0L, SNP = NULL, N_MISS = 0L, N_GENO = 0L, F = NULL))
stopifnot(length(v$CHR) == samples$N_GENO[1], all(v$N_GENO == nrow(samples)),
          sum(as.numeric(v$N_MISS)) == sum(as.numeric(samples$N_MISS)))
n_miss_tab <- tabulate(v$N_MISS + 1L, nbins = nrow(samples) + 1L)
variant_hist <- data.frame(n_samples_missing = 0:nrow(samples), n_variants = n_miss_tab)
save_csv(variant_hist, "variant_missingness_distribution.csv")

chr <- data.frame(CHR = sort(unique(v$CHR)))
chr$n_variants <- as.integer(table(v$CHR))
chr$F_MISS     <- as.numeric(tapply(v$N_MISS, v$CHR, mean)) / nrow(samples)
chr$pct_variants_over_10pct <- as.numeric(tapply(v$N_MISS / nrow(samples) > 0.10, v$CHR, mean)) * 100
save_csv(chr, "chromosome_missingness.csv")

# ---- 3. Every sample on every chromosome --------------------------------
cl <- parallel::makeCluster(n_workers)
parallel::clusterExport(cl, c("run_plink", "read_imiss", "raw_dir", "plink_exe", "geno_file",
                              "memory_mb", "samples", "min_tail"))
by_chr <- parallel::parSapplyLB(cl, chr$CHR, function(k) {
  out <- file.path(raw_dir, paste0("chr", k))
  run_plink(out, "--chr", k, "--missing", mem = 1000)
  unlink(paste0(out, ".lmiss"))                         # only .imiss is needed
  m <- read_imiss(paste0(out, ".imiss"))
  (m$N_MISS / m$N_GENO)[match(samples$IID, m$IID)]
})
colnames(by_chr) <- paste0("chr", chr$CHR)
stopifnot(!anyNA(by_chr))
save_csv(data.frame(samples[, c("FID", "IID", "group", "F_MISS")], by_chr),
         "sample_by_chromosome.csv")

# ---- 3b. 1 Mb windows ---------------------------------------------------
bim <- scan(paste0(geno_file, ".bim"), quiet = TRUE,
            what = list(0L, NULL, NULL, BP = 0L, NULL, NULL))
stopifnot(identical(bim[[1]], v$CHR))
key <- v$CHR * 1000L + bim$BP %/% 1000000L
win <- data.frame(key = sort(unique(key)))
win$chr <- win$key %/% 1000L
win$mb  <- win$key %% 1000L
win$n_variants <- as.integer(table(key))
win$F_MISS <- as.numeric(rowsum(as.numeric(v$N_MISS), key)) / win$n_variants / nrow(samples)
save_csv(win[, -1], "window_1Mb_missingness.csv")

# ---- 3c. Chromosomes that stop early ------------------------------------
# Reads the .bed bytes from each chromosome's end and finds, per sample, the
# last genotype that was called. Long all-missing tails mean a cut-off file.
fam <- read.table(paste0(geno_file, ".fam"), quote = "", comment.char = "",
                  colClasses = "character")
jobs <- lapply(chr$CHR, function(k) {
  i <- which(v$CHR == k)
  list(k = k, first = i[1], n = length(i), bp = bim$BP[i])
})
tails <- do.call(rbind, parallel::parLapplyLB(cl, jobs, function(j, iid) {
  bpv <- ceiling(length(iid) / 4)
  con <- file(paste0(geno_file, ".bed"), "rb"); on.exit(close(con))
  stopifnot(identical(readBin(con, "raw", 3), as.raw(c(0x6c, 0x1b, 0x01))))
  seek(con, 3 + (j$first - 1) * bpv)
  m <- matrix(readBin(con, "raw", bpv * j$n), nrow = bpv)
  open <- seq_along(iid); hi <- j$n; last <- integer(length(iid))   # 0 = never called
  while (hi > 0 && length(open)) {                      # walk back in blocks
    lo <- max(1, hi - 4999)
    for (s in open) {
      g <- (as.integer(m[(s - 1) %/% 4 + 1, lo:hi]) %/% 4^((s - 1) %% 4)) %% 4
      ok <- which(g != 1)                               # code 01 = missing
      if (length(ok)) last[s] <- lo - 1L + max(ok)
    }
    open <- open[last[open] == 0]; hi <- lo - 1
  }
  t <- j$n - last; keep <- which(t >= min_tail)
  if (!length(keep)) return(NULL)
  data.frame(IID = iid[keep], CHR = j$k, last_called_bp = ifelse(last[keep] > 0,
             j$bp[pmax(last[keep], 1)], NA), chr_last_bp = j$bp[j$n],
             tail_variants = t[keep], chr_variants = j$n)
}, iid = fam$V2))
parallel::stopCluster(cl)
if (!is.null(tails)) {
  tails <- merge(samples[, c("FID", "IID", "group", "N_MISS")], tails, by = "IID")
  tails$share_of_sample_missing <- tails$tail_variants / tails$N_MISS
  save_csv(tails[order(tails$CHR, -tails$tail_variants), ], "chromosome_tails.csv")
}

# ---- 4. What common cut-offs would keep ---------------------------------
cuts <- c(0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50)
save_csv(data.frame(
  max_missing   = cuts,
  samples_kept  = sapply(cuts, function(x) sum(samples$F_MISS <= x)),
  variants_kept = sapply(cuts, function(x) sum(n_miss_tab[(0:nrow(samples)) / nrow(samples) <= x]))
), "threshold_table.csv")

# ---- Source files must be untouched -------------------------------------
stopifnot(identical(src_before, file.info(src)[, c("size", "mtime")]))
cat("Samples:", nrow(samples), " Variants:", length(v$CHR),
    "\nOverall missing:", sum(as.numeric(samples$N_MISS)) / sum(as.numeric(samples$N_GENO)),
    "\nOutput:", out_dir, "\n")
print(groups, digits = 4, row.names = FALSE)
