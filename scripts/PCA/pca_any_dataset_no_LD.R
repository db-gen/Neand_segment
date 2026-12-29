# pca_any_dataset_no_LD.R - PCA of one chromosome, or part of it, for ANY PLINK dataset (.bed/.bim/.fam),
# without LD pruning. General version of pca_any_chromosome_no_LD.R.
#
# In RStudio:       change the settings below, then Source.
# From a terminal:  Rscript pca_any_dataset_no_LD.R data=D:/my/dataset chr=11 from=48 to=57 groups=D:/my/groups.txt
#                   (any of: data groups chr from to label build out; from/to in Mb; settings not given
#                   on the command line are taken from below, except groups, from, to and label, which are then empty)
# The dataset is only read. Results go to <out_root>/<dataset>_chr<...>_PCA_no_LD
#
# Groups file (optional): tab-separated, with this header line:   name <tab> group <tab> role
#   name  = sample ID or population (family) ID; a sample ID wins if both fit
#   group = name shown in the plots; groups are coloured in the order of the file
#   role  = axes      the sample shapes the axes (for example present-day genomes)
#           place     the sample is only placed on those axes (for example ancient genomes)
#           together  the sample is only shown in the plot of all samples (for example apes)
# Without a groups file every sample shapes the axes, and groups are the family IDs of the .fam file.
# Each run saves groups_used.txt in the results folder: copy and edit it to make your own groups file.

# ---- Settings -----------------------------------------------------------
geno_file   <- "D:/Documents/TEMP1/temp/CentralData/Central_8Msnp/RanisFinal/RanisFinal_v02"   # without .bed/.bim/.fam
groups_file <- "D:/AI/R_Studio/Neand_segment/scripts/PCA/groups_RanisFinal_v02.txt"                          # "" = no groups file
CHR     <- 11                       # chromosome number
FROM_MB <- 48                       # NA = start of the chromosome
TO_MB   <- 57                       # NA = end of the chromosome
label_id <- c(Ranis = "RNI013.DG")  # samples named on the plots; character() = none
build    <- "hg19"                  # "hg19", or "other": the note about long-range LD regions is only for human hg19
autosomes <- 22                     # number of autosomes: 22 = human
work_dir  <- "D:/AI/R_Studio"       # folder with plink.exe and plink2.exe
out_root  <- work_dir               # results folders are made here
page_script <- file.path(work_dir, "Neand_segment", "scripts", "PCA", "build_pca_page_any_dataset.py")
min_maf <- 0.01; max_geno <- 0.05   # variant filters
max_sample_missing <- 0.5           # samples with more missing data than this are left out
plink_memory <- 3000                # MB

# To start a groups file for a NEW dataset, run these lines once (without the #), then edit the group and role columns:
# every population gets the role "axes", so change ancient samples to "place", and archaic humans and apes to "together".
# fam = read.table(paste0(geno_file, ".fam"), colClasses = "character", quote = "", comment.char = "")
# G = data.frame(name = unique(fam$V1), group = unique(fam$V1), role = "axes")
# write.table(G, "D:/AI/R_Studio/Neand_segment/scripts/PCA/groups_my_dataset.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Command line -------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  key <- sub("=.*", "", args); val <- sub("^[^=]*=", "", args)
  if (!all(grepl("=", args)) || anyDuplicated(key) ||
      !all(key %in% c("data", "groups", "chr", "from", "to", "label", "build", "out")))
    stop("Use: data=... chr=... [from=... to=... groups=... label=ID1,ID2 build=hg19|other out=...]")
  arg <- function(k, default) if (k %in% key) val[key == k] else default
  number <- function(k, default) { x <- suppressWarnings(as.numeric(arg(k, default)))
    if (k %in% key && is.na(x)) stop(k, " must be a number"); x }
  geno_file <- arg("data", geno_file); groups_file <- arg("groups", ""); build <- arg("build", build)
  out_root <- arg("out", out_root); CHR <- number("chr", CHR); FROM_MB <- number("from", NA); TO_MB <- number("to", NA)
  label_id <- strsplit(arg("label", ""), ",")[[1]]
}

# ---- Check the inputs ---------------------------------------------------
if (!CHR %in% seq_len(autosomes)) stop("CHR must be a number from 1 to ", autosomes)
if (is.na(FROM_MB) != is.na(TO_MB)) stop("Give both FROM_MB and TO_MB, or neither")
region <- !is.na(FROM_MB)
if (region && (FROM_MB < 0 || FROM_MB >= TO_MB)) stop("FROM_MB must be 0 or more, and lower than TO_MB")
if (!build %in% c("hg19", "other")) stop("build must be hg19 or other")
geno_file <- sub("\\.(bed|bim|fam)$", "", geno_file)
src <- paste0(geno_file, c(".bed", ".bim", ".fam"))
exe <- file.path(work_dir, c("plink.exe", "plink2.exe"))
for (x in c(src, exe, if (nzchar(groups_file)) groups_file)) if (!file.exists(x)) stop("File not found: ", x)
before <- file.info(src)[, c("size", "mtime")]

n_pc <- 10
name <- basename(geno_file)
int <- function(x) format(x, scientific = FALSE, trim = TRUE)     # never write 4.8e+07
tag   <- paste0("chr", CHR, if (region) paste0("_", FROM_MB, "-", TO_MB, "Mb"))
title <- paste0("Chromosome ", CHR, if (region) paste0(", ", FROM_MB, "-", TO_MB, " Mb"), ", no LD pruning")
out_dir <- file.path(out_root, paste0(name, "_", tag, "_PCA_no_LD"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
f <- function(x) file.path(out_dir, x)
q <- function(x) shQuote(f(x))

# Known long-range LD regions (approximate, human hg19, Mb). Nothing is removed here: the list is
# only used to add a note to the web page when the data include such a region.
ld <- read.table(text = "1 48 52
2 86 100.5
2 134.5 138
2 183 190
3 47.5 50
3 83.5 87
3 89 97.5
5 44.5 50.5
5 98 100.5
5 129 132
5 135.5 138.5
6 25 35
6 57 64
6 140 142.5
7 55 66
8 7 13
8 43 50
8 112 115
10 37 43
11 46 57
11 87.5 90.5
12 33 40
12 109.5 112
20 32 34.5", col.names = c("chr", "from", "to"))
ld <- ld[ld$chr == CHR, ]
ld_overlap <- build == "hg19" && nrow(ld) > 0 && (!region || any(ld$from < TO_MB & ld$to > FROM_MB))

# ---- Helpers ------------------------------------------------------------
few <- FALSE                           # TRUE = fewer than 50 samples shape the axes
plink <- function(program, ...) {
  a <- c(..., "--memory", plink_memory, "--threads 2", if (autosomes != 22) c("--chr-set", autosomes),
         if (few && program == exe[2]) "--bad-freqs")
  if (system2(program, a, stdout = FALSE) != 0) stop("PLINK failed: ", paste(a, collapse = " "))
}
key_of <- function(d) paste(d$FID, d$IID)
rd <- function(x) {                    # PLINK 2 table; sample names stay text, and FID is added when PLINK leaves it out
  d <- read.table(f(x), header = TRUE, comment.char = "", quote = "", check.names = FALSE, colClasses = "character")
  names(d) <- sub("^#", "", names(d))
  if (!"FID" %in% names(d)) d <- cbind(FID = "0", d)
  num <- setdiff(names(d), c("FID", "IID")); d[num] <- lapply(d[num], function(v) suppressWarnings(as.numeric(v)))
  d
}
count <- function(x) length(readLines(f(x)))
write_ids <- function(d, x) write.table(d[, c("FID", "IID")], f(x), quote = FALSE, row.names = FALSE, col.names = FALSE)

# ---- 1. Extract ---------------------------------------------------------
ext_name <- paste0("data_", tag); ext <- f(ext_name)
bfile <- c("--bfile", shQuote(ext))
plink(exe[1], "--bfile", shQuote(geno_file), "--chr", CHR,
      if (region) c("--from-bp", int(FROM_MB * 1e6), "--to-bp", int(TO_MB * 1e6)),
      "--allow-no-sex --allow-extra-chr --make-bed --out", shQuote(ext))
ids <- read.table(paste0(ext, ".bim"), quote = "", comment.char = "", colClasses = "character")[[2]]
if (any(ids == ".") || anyDuplicated(ids)) {      # the PCA needs a different name for every variant
  message("Some variants have no name, or the same name: using chromosome:position:alleles instead")
  plink(exe[2], bfile, "--set-all-var-ids @:#:$r:$a --new-id-max-allele-len 40 truncate --rm-dup force-first",
        "--make-bed --out", q("renamed"))
  for (e in c(".bed", ".bim", ".fam")) file.rename(f(paste0("renamed", e)), paste0(ext, e))
}
fam <- read.table(paste0(ext, ".fam"), quote = "", comment.char = "", colClasses = "character")[, 1:2]
names(fam) <- c("FID", "IID")

# ---- 2. Groups and roles ------------------------------------------------
if (nzchar(groups_file)) {
  G <- read.delim(groups_file, quote = "", comment.char = "", colClasses = "character", fileEncoding = "UTF-8-BOM",
                  strip.white = TRUE, na.strings = character())
  if (!all(c("name", "group") %in% names(G))) stop("The groups file needs a header line: name <tab> group <tab> role")
  if (is.null(G$role)) G$role <- "axes"
  G <- G[nzchar(G$name), ]
  if (any(!nzchar(G$group))) stop("Groups file: no group given for ", paste(G$name[!nzchar(G$group)], collapse = ", "))
  bad <- setdiff(G$role, c("axes", "place", "together"))
  if (length(bad)) stop("Groups file: role must be axes, place or together, not: ", paste(bad, collapse = ", "))
  if (anyDuplicated(G$name)) stop("Groups file: listed twice: ", paste(unique(G$name[duplicated(G$name)]), collapse = ", "))
  i <- match(fam$IID, G$name); i <- ifelse(is.na(i), match(fam$FID, G$name), i)
  if (all(is.na(i))) stop("None of the names in the groups file are in the dataset")
  fam$set <- ifelse(is.na(i), "Not listed", G$group[i]); fam$role <- ifelse(is.na(i), "place", G$role[i])
  if (anyNA(i)) message(sum(is.na(i)), " samples are not in the groups file: they are only placed on the axes, as 'Not listed'")
  group_order <- unique(c(G$group, "Not listed"))
} else {
  n_fid <- length(unique(fam$FID))     # family IDs are only useful as groups if they are shared by samples
  fam$set <- if (n_fid == 1 || n_fid > 0.8 * nrow(fam)) "All samples" else fam$FID
  fam$role <- "axes"; group_order <- sort(unique(fam$set))
}
# Too many groups can't be told apart: the smallest ones share one colour
for (r in list("axes", c("place", "together"))) {
  only <- if (r[1] == "axes") unique(fam$set[fam$role == "axes"]) else setdiff(fam$set, fam$set[fam$role == "axes"])
  if (length(only) > 24) {
    big <- names(sort(table(fam$set[fam$set %in% only]), decreasing = TRUE))[1:23]
    other <- if (r[1] == "axes") "Other groups" else "Other placed groups"
    fam$set[fam$set %in% setdiff(only, big)] <- other; group_order <- c(group_order, other)
    message(length(only), " groups: the 23 largest have their own colour, the others are shown as '", other, "'")
  }
}
write.table(data.frame(name = fam$IID, group = fam$set, role = fam$role), f("groups_used.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

plink(exe[2], bfile, "--missing sample-only --out", q("samples"))
sm <- rd("samples.smiss"); miss <- sm$F_MISS[match(key_of(fam), key_of(sm))]
fam$drop <- is.na(miss) | miss > max_sample_missing
if (any(fam$drop)) message("Left out, too little data here: ", paste(fam$IID[fam$drop], collapse = ", "))
present <- fam$role == "axes" & !fam$drop
n_ref <- sum(present); n_all <- sum(!fam$drop); has_B <- n_all > n_ref     # B = extra analysis of all samples together
if (n_ref < 20) stop("Only ", n_ref, " samples can shape the axes: at least 20 are needed")
few <- n_ref < 50
if (few) message("Only ", n_ref, " samples shape the axes: read the result with care")
write_ids(fam[!fam$drop, ], "used_samples.txt")
write_ids(fam[present, ], "axes_samples.txt")
write_ids(fam[present, ][c(TRUE, FALSE), ], "half.txt")
kp <- c("--keep", q("axes_samples.txt")); ka <- c("--keep", q("used_samples.txt"))

# ---- 3. Filter, PCA (no LD pruning) -------------------------------------
filt <- function(keep, out) {
  plink(exe[2], bfile, keep, "--nonfounders --maf", min_maf, "--geno", max_geno, "--write-snplist --out", q(out))
  x <- f(paste0(out, ".snplist")); n <- if (file.exists(x)) length(readLines(x)) else 0
  if (n < 100) stop("Only ", n, " variants left after the filters: too few for a PCA")
  n
}
pca <- function(n) c("--pca", n_pc, if (n > 5000) "approx")
project <- function(ref, out) {        # place every used sample on the axes of `ref`
  h <- strsplit(readLines(f(paste0(ref, ".eigenvec.allele")), 1), "\t")[[1]]; p <- grep("^PC[0-9]+$", h)
  plink(exe[2], bfile, ka, "--read-freq", q(paste0(ref, ".acount")),
        "--score", q(paste0(ref, ".eigenvec.allele")), match("ID", h), match("A1", h),
        "header-read no-mean-imputation variance-standardize --score-col-nums", paste0(min(p), "-", max(p)),
        "--out", q(out))
}
unlink(Sys.glob(f("[AB]_*")))             # nothing left from an earlier run
nA <- filt(kp, "A_variants")              # A: axes from the samples with role "axes"
plink(exe[2], bfile, kp, "--extract", q("A_variants.snplist"), "--nonfounders --freq counts", pca(n_ref),
      "allele-wts --out", q("A_axes"))
project("A_axes", "A_projected")
if (has_B) {                              # B: all samples together
  nB <- filt(ka, "B_variants")
  plink(exe[2], bfile, ka, "--extract", q("B_variants.snplist"), "--nonfounders", pca(n_all), "--out", q("B_all_samples"))
} else nB <- NA
pct <- function(keep, set, n) {        # % of variance from the full list of eigenvalues; too slow for large datasets
  if (n > 3000) return(rep(NA_real_, n_pc))
  plink(exe[2], bfile, keep, "--extract", q(set), "--nonfounders --pca", n - 1, "--out", q("tmp_eig"))
  e <- pmax(scan(f("tmp_eig.eigenval"), quiet = TRUE), 0); unlink(Sys.glob(f("tmp_eig.*"))); 100 * e / sum(e)
}
pa <- pct(kp, "A_variants.snplist", n_ref)
pb <- if (has_B) pct(ka, "B_variants.snplist", n_all) else rep(NA_real_, n_pc)

# ---- 4. Coordinates -----------------------------------------------------
A <- rd("A_projected.sscore"); E <- rd("A_axes.eigenvec")
lost <- is.na(A$PC1_AVG)
if (any(lost)) { message("Left out, no data at the variants used: ", paste(A$IID[lost], collapse = ", ")); A <- A[!lost, ] }
i <- match(key_of(A), key_of(fam)); A$set <- fam$set[i]; A$role <- fam$role[i]
on_axes <- key_of(A) %in% key_of(E)
for (k in 1:4) {                       # projected scores on the scale of the original PCA
  s <- A[[paste0("PC", k, "_AVG")]]
  A[[paste0("A", k)]] <- s * coef(lm(E[[paste0("PC", k)]] ~ s[match(key_of(E), key_of(A))] - 1))[1]
}
# PCA signs are arbitrary: show the first group on the right of PC1, and the second group above on PC2
shown <- intersect(group_order, A$set[on_axes])
for (k in seq_len(min(2, length(shown)))) {
  x <- A[[paste0("A", k)]]; if (length(shown) > 1 && mean(x[A$set == shown[k] & on_axes]) < 0) A[[paste0("A", k)]] <- -x
}
B <- if (has_B) { b <- rd("B_all_samples.eigenvec"); b[match(key_of(A), key_of(b)), ] } else data.frame(PC1 = rep(NA, nrow(A)), PC2 = NA)
D <- data.frame(IID = A$IID, FID = A$FID, set = A$set, role = A$role, A_PC1 = A$A1, A_PC2 = A$A2, A_PC3 = A$A3, A_PC4 = A$A4,
                B_PC1 = B$PC1, B_PC2 = B$PC2, called_pct = 100 * A$ALLELE_CT / (2 * nA))
write.csv(D, f("pca_coordinates.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(data.frame(PC = 1:n_pc, A_pct = pa[1:n_pc], B_pct = pb[1:n_pc]), f("pca_variance.csv"), row.names = FALSE)

# ---- 5. Checks ----------------------------------------------------------
# Build axes from half of the samples, place the other half on them, and compare with the full analysis
half_ok <- n_ref >= 40                 # with fewer samples the halves are too small
if (half_ok) {
  few <- n_ref < 100                   # the half itself may have fewer than 50 samples
  plink(exe[2], bfile, "--keep", q("half.txt"), "--extract", q("A_variants.snplist"), "--nonfounders --maf", min_maf,
        "--freq counts", pca(ceiling(n_ref / 2)), "allele-wts --out", q("tmp_half"))
  project("tmp_half", "tmp_half_all"); Q <- rd("tmp_half_all.sscore"); Q <- Q[match(key_of(A), key_of(Q)), ]
  half <- key_of(A) %in% key_of(rd("tmp_half.eigenvec")); held <- on_axes & !half
}
unlink(Sys.glob(f("tmp_half*"))); unlink(f("half.txt"))
n_groups <- length(unique(A$set[on_axes]))
chk <- do.call(rbind, lapply(1:4, function(k) {
  x <- A[[paste0("A", k)]]; y <- if (half_ok) Q[[paste0("PC", k, "_AVG")]]
  data.frame(PC = k, heldout_r = if (half_ok) abs(cor(x[held], y[held])) else NA,
             heldout_scale = if (half_ok) unname(coef(lm(y[held] ~ x[held]))[2] / coef(lm(y[half] ~ x[half]))[2]) else NA,
             # share of the spread explained by the groups: means little when the groups are very small
             group_r2 = if (n_groups > 1 && n_groups <= n_ref / 5) summary(lm(x[on_axes] ~ A$set[on_axes]))$r.squared else NA)
}))
write.csv(chk, f("pca_checks.csv"), row.names = FALSE)

# ---- 6. Colours and 2D plots --------------------------------------------
colours <- c("#257de0", "#f47230", "#6a4ce2", "#d28e05", "#00a888", "#e24d8b", "#ec4647", "#008a17")
axes_sets <- shown; placed_sets <- setdiff(intersect(group_order, A$set), axes_sets)
i <- seq_along(axes_sets) - 1; j <- seq_along(placed_sets) - 1; m <- pmax(j - 3, 0)
style <- data.frame(set = c(axes_sets, placed_sets), kind = rep(c("axes", "placed"), c(length(i), length(j))),
  colour = c(i %% 8, ifelse(j < 3, -1, m %% 8)),                 # number in `colours`, -1 = black
  shape  = c((i %% 8 + i %/% 8) %% 3, 3 + ifelse(j < 3, j, (m %% 8 + m %/% 8) %% 3)))
style$col <- ifelse(style$colour < 0, "#191919", colours[pmax(style$colour, 0) + 1])
style$pch <- c(19, 15, 17, 5, 8, 4)[style$shape + 1]
write.csv(style[, c("set", "kind", "colour", "shape")], f("groups.csv"), row.names = FALSE, fileEncoding = "UTF-8")

missing_labels <- setdiff(label_id, D$IID)
if (length(missing_labels)) message("Samples to name on the plots were not found: ", paste(missing_labels, collapse = ", "))
label_id <- label_id[label_id %in% D$IID]
if (is.null(names(label_id))) names(label_id) <- label_id
draw <- function(file, x, y, xl, yl, main, keep) {
  d <- D[keep, ]; st <- style[match(d$set, style$set), ]
  legend_sets <- style[style$set %in% d$set, ]
  png(f(file), 2000, max(1500, 60 * nrow(legend_sets) + 200), res = 200, type = "cairo"); on.exit(dev.off())
  par(mar = c(4.2, 4.2, 3, 13), las = 1, col.axis = "#666666", fg = "#c2c2c2")
  plot(d[[x]], d[[y]], type = "n", xlab = xl, ylab = yl, main = main, bty = "n", cex.main = 1.05)
  grid(col = "#e7e7e7", lty = 1)
  o <- order(st$kind == "placed")
  points(d[[x]][o], d[[y]][o], col = st$col[o], pch = st$pch[o], cex = .85)
  i <- match(label_id, d$IID); lab <- names(label_id)[!is.na(i)]; i <- i[!is.na(i)]
  if (length(i)) text(d[[x]][i], d[[y]][i], lab,
    pos = ifelse(d[[x]][i] > par("usr")[1] + .85 * diff(par("usr")[1:2]), 2, 4), cex = .8, font = 2, col = "#191919")
  legend(par("usr")[2], par("usr")[4], substr(legend_sets$set, 1, 30), col = legend_sets$col, pch = legend_sets$pch,
         bty = "n", xpd = NA, cex = .85, text.col = "#191919")
}
l <- function(k, p) if (is.na(p[k])) paste0("PC", k) else sprintf("PC%d (%.1f%% of variance)", k, p[k])
in_A <- D$role != "together"
main <- paste0(name, ", chr ", CHR, if (region) paste0(": ", FROM_MB, "-", TO_MB, " Mb"))
draw("pca_A_PC1_PC2.png", "A_PC1", "A_PC2", l(1, pa), l(2, pa), paste0(main, ": PC1 and PC2"), in_A)
draw("pca_A_PC3_PC4.png", "A_PC3", "A_PC4", l(3, pa), l(4, pa), paste0(main, ": PC3 and PC4"), in_A)
unlink(f("pca_B_PC1_PC2.png"))
if (has_B) draw("pca_B_PC1_PC2.png", "B_PC1", "B_PC2", l(1, pb), l(2, pb), paste0(main, ": all samples together"), rep(TRUE, nrow(D)))

# ---- 7. Web page --------------------------------------------------------
info <- c(name = name, title = title, bim = paste0(ext_name, ".bim"), extracted = count(paste0(ext_name, ".bim")),
          nA = nA, nB = nB, ref = n_ref, samples = nrow(D), dropped = paste(setdiff(fam$IID, D$IID), collapse = ", "),
          region = region, ld_overlap = ld_overlap, has_B = has_B, maf = min_maf, geno = max_geno,
          sample_missing = max_sample_missing, label = paste(label_id, collapse = "\t"),
          label_name = paste(names(label_id), collapse = "\t"))
write.csv(data.frame(key = names(info), value = info), f("run_info.csv"), row.names = FALSE, fileEncoding = "UTF-8")
stopifnot(identical(before, file.info(src)[, c("size", "mtime")]))          # dataset untouched
unlink(f("index.html")); py <- Sys.which("python")
if (nzchar(py)) system2(py, c(shQuote(page_script), shQuote(out_dir)))
print(chk, digits = 3, row.names = FALSE)
if (file.exists(f("index.html"))) message("Done. Open ", f("index.html")) else
  warning("The tables and PNG plots are in ", out_dir, ", but the web page was not made (needs Python and ", page_script, ")")
