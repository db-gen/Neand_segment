# pca_chr1_RanisFinal_v01.R - extract chromosome 1 and run two PCAs.
# The source folder is only read; everything is written to out_dir.
work_dir  <- "D:/AI/R_Studio"
geno_file <- "D:/Documents/TEMP1/temp/CentralData/Central_8Msnp/RanisFinal/RanisFinal_v01"
out_dir   <- file.path(work_dir, "RanisFinal_v01_chr1_PCA")
CHR <- 1; n_pc <- 10
min_maf <- 0.01; max_geno <- 0.05                # variant filters
prune   <- c("200", "25", "0.2")                 # LD pruning: window, step, r2
ld_region <- c(48000000L, 52000000L)                      # known long-range LD block on chr1 (hg19)

dir.create(out_dir, showWarnings = FALSE)
f <- function(x) file.path(out_dir, x)
src <- paste0(geno_file, c(".bed", ".bim", ".fam")); before <- file.info(src)[, c("size", "mtime")]
plink <- function(exe, ...) {
  if (system2(file.path(work_dir, exe), c(..., "--memory 4000 --threads 4"), stdout = FALSE) != 0)
    stop("PLINK failed: ", paste(..., collapse = " "))
}
# ---- 1. Extract chromosome 1 --------------------------------------------
chr1 <- f("RanisFinal_v01_chr1")
plink("plink.exe", "--bfile", shQuote(geno_file), "--chr", CHR, "--allow-no-sex --make-bed --out", chr1)
fam <- read.table(paste0(chr1, ".fam"), quote = "", comment.char = "", colClasses = "character")[, 1:2]
names(fam) <- c("FID", "IID")
fam$group <- with(fam, ifelse(grepl("Chimp|Gorilla", FID), "Ape outgroup",
  ifelse(grepl("Neanderthal|Denisova", FID), "Archaic human",
  ifelse(grepl("\\.SG$", FID), "Shotgun (.SG)",
  ifelse(grepl("\\.DG$", IID), "Ancient diploid (.DG)", "Present-day (.DG)")))))
write.table(fam[fam$group == "Present-day (.DG)", 1:2], f("present_day.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(data.frame(CHR, ld_region[1], ld_region[2], "LD"), f("ld_region.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)

# ---- 2. Filter + LD-prune, then PCA -------------------------------------
filt <- function(keep, out) plink("plink2.exe", "--bfile", chr1, keep, "--maf", min_maf, "--geno", max_geno,
  "--exclude range", f("ld_region.txt"), "--indep-pairwise", prune, "--out", out)
kp <- paste("--keep", f("present_day.txt"))
# A: axes from present-day genomes, everyone scored on them
filt(kp, f("A_prune"))
plink("plink2.exe", "--bfile", chr1, kp, "--extract", f("A_prune.prune.in"),
      "--freq counts --pca", n_pc, "allele-wts --out", f("A_present_day"))
h <- strsplit(readLines(f("A_present_day.eigenvec.allele"), 1), "\t")[[1]]
pc1 <- match("PC1", h)
plink("plink2.exe", "--bfile", chr1, "--read-freq", f("A_present_day.acount"),
      "--score", f("A_present_day.eigenvec.allele"), match("ID", h), match("A1", h),
      "header-read no-mean-imputation variance-standardize --score-col-nums", paste0(pc1, "-", pc1 + n_pc - 1),
      "--out", f("A_projected"))
plink("plink2.exe", "--bfile", chr1, kp, "--extract", f("A_prune.prune.in"), "--pca 344 --out", f("A_all_eigenvalues"))
# B: all samples together
filt("", f("B_prune"))
plink("plink2.exe", "--bfile", chr1, "--extract", f("B_prune.prune.in"), "--pca", n_pc, "--out", f("B_all_samples"))
plink("plink2.exe", "--bfile", chr1, "--extract", f("B_prune.prune.in"), "--pca 555 --out", f("B_all_eigenvalues"))
unlink(f(c("A_all_eigenvalues.eigenvec", "B_all_eigenvalues.eigenvec")))   # only the variance totals are needed
stopifnot(identical(before, file.info(src)[, c("size", "mtime")]))
cat("chr1 variants:", length(readLines(paste0(chr1, ".bim"))), " A pruned:", length(readLines(f("A_prune.prune.in"))),
    " B pruned:", length(readLines(f("B_prune.prune.in"))), "\n")
