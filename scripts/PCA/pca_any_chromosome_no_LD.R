# pca_any_chromosome_no_LD.R - same as pca_any_chromosome.R, but WITHOUT LD pruning:
# every variant that passes the frequency and missingness filters goes into the PCA,
# including those in known long-range LD regions.
#
# From a terminal:   Rscript pca_any_chromosome_no_LD.R 11 48 58     chromosome 11, 48-58 Mb
#                    Rscript pca_any_chromosome_no_LD.R 22           all of chromosome 22
# In RStudio:        set CHR, FROM_MB and TO_MB below, then Source.
# The dataset folder is only read. Results go to <work_dir>/<dataset>_chr<...>_noLDprune_PCA

CHR     <- 11        # 1-22
FROM_MB <- 48        # NA = start of the chromosome
TO_MB   <- 57        # NA = end of the chromosome

# ---- Settings -----------------------------------------------------------
work_dir  <- "D:/AI/R_Studio"
geno_file <- "D:/Documents/TEMP1/temp/CentralData/Central_8Msnp/RanisFinal/RanisFinal_v02"
label_id  <- c(Ranis = "RNI013.DG")              # sample named on the plots
min_maf <- 0.01; max_geno <- 0.05                # variant filters
max_sample_missing <- 0.5                        # samples with less data than this are left out
n_pc <- 10

args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  num <- suppressWarnings(as.numeric(args))
  if (anyNA(num) || !length(num) %in% c(1, 3)) stop("Use: pca_any_chromosome_no_LD.R CHR [FROM_MB TO_MB]")
  CHR <- num[1]; FROM_MB <- num[2]; TO_MB <- num[3]
}
stopifnot(CHR %in% 1:22, is.na(FROM_MB) == is.na(TO_MB), is.na(FROM_MB) || (FROM_MB >= 0 && FROM_MB < TO_MB))
region <- !is.na(FROM_MB)
int <- function(x) format(x, scientific = FALSE, trim = TRUE)     # never write 4.8e+07
tag   <- paste0("chr", CHR, if (region) paste0("_", FROM_MB, "-", TO_MB, "Mb"))
title <- paste0("Chromosome ", CHR, if (region) paste0(", ", FROM_MB, "-", TO_MB, " Mb"), ", no LD pruning")
out_dir <- file.path(Sys.getenv("PCA_OUT", work_dir), paste0(basename(geno_file), "_", tag, "_noLDprune_PCA"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
f <- function(x) file.path(out_dir, x)

# Known long-range LD regions (approximate, hg19, Mb). Nothing is removed here: the list is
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
ld_overlap <- nrow(ld) > 0 && (!region || any(ld$from < TO_MB & ld$to > FROM_MB))

src <- paste0(geno_file, c(".bed", ".bim", ".fam")); before <- file.info(src)[, c("size", "mtime")]
plink <- function(exe, ...) {
  if (system2(file.path(work_dir, exe), c(..., "--memory 3000 --threads 2"), stdout = FALSE) != 0)
    stop("PLINK failed: ", paste(..., collapse = " "))
}
rd <- function(x) { d <- read.table(f(x), header = TRUE, comment.char = "", quote = "", check.names = FALSE)
                    names(d)[1] <- "FID"; d$IID <- as.character(d$IID); d }
w  <- function(x) strsplit(trimws(gsub("\\s+", " ", x)), " ")[[1]]
count <- function(x) length(readLines(f(x)))
write_ids <- function(d, x) write.table(d[, 1:2], f(x), quote = FALSE, row.names = FALSE, col.names = FALSE)

# ---- 1. Extract ---------------------------------------------------------
ext <- f(paste0(basename(geno_file), "_", tag))
plink("plink.exe", "--bfile", shQuote(geno_file), "--chr", CHR,
      if (region) c("--from-bp", int(FROM_MB * 1e6), "--to-bp", int(TO_MB * 1e6)),
      "--allow-no-sex --make-bed --out", ext)
fam <- read.table(paste0(ext, ".fam"), quote = "", comment.char = "", colClasses = "character")[, 1:2]
names(fam) <- c("FID", "IID")
plink("plink2.exe", "--bfile", ext, "--missing sample-only --out", f("samples"))
sm <- rd("samples.smiss"); drop <- fam$IID %in% sm$IID[sm$F_MISS > max_sample_missing]
write_ids(fam[!drop, ], "used_samples.txt")
if (any(drop)) message("Left out, too little data here: ", paste(fam$IID[drop], collapse = ", "))
present <- !grepl("Chimp|Gorilla|Neanderthal|Denisova", fam$FID) & !grepl("\\.SG$", fam$FID) &
           !grepl("\\.DG$", fam$IID) & !drop
write_ids(fam[present, ], "present_day.txt")
write_ids(fam[present, ][c(TRUE, FALSE), ], "half.txt")
kp <- c("--keep", f("present_day.txt")); ka <- c("--keep", f("used_samples.txt"))

# ---- 2. Filter, PCA (no LD pruning) -------------------------------------
filt <- function(keep, out) {
  plink("plink2.exe", "--bfile", ext, keep, "--maf", min_maf, "--geno", max_geno,
        "--write-snplist --out", f(out))
  n <- count(paste0(out, ".snplist")); if (n < 100) stop("Only ", n, " variants left: region too small for a PCA")
  n
}
project <- function(ref, out) {        # place every used sample on the axes of `ref`
  h <- strsplit(readLines(f(paste0(ref, ".eigenvec.allele")), 1), "\t")[[1]]; p <- match("PC1", h)
  plink("plink2.exe", "--bfile", ext, ka, "--read-freq", f(paste0(ref, ".acount")),
        "--score", f(paste0(ref, ".eigenvec.allele")), match("ID", h), match("A1", h),
        "header-read no-mean-imputation variance-standardize --score-col-nums", paste0(p, "-", p + n_pc - 1),
        "--out", f(out))
}
nA <- filt(kp, "A_variants")              # A: axes from present-day genomes
plink("plink2.exe", "--bfile", ext, kp, "--extract", f("A_variants.snplist"), "--freq counts --pca", n_pc,
      "allele-wts --out", f("A_present_day"))
project("A_present_day", "A_projected")
nB <- filt(ka, "B_variants")              # B: all samples together
plink("plink2.exe", "--bfile", ext, ka, "--extract", f("B_variants.snplist"), "--pca", n_pc, "--out", f("B_all_samples"))
pct <- function(keep, set, n) {        # % of variance from the full list of eigenvalues
  plink("plink2.exe", "--bfile", ext, keep, "--extract", f(set), "--pca", n - 1, "--out", f("tmp_eig"))
  e <- pmax(scan(f("tmp_eig.eigenval"), quiet = TRUE), 0); unlink(Sys.glob(f("tmp_eig.*"))); 100 * e / sum(e)
}
pa <- pct(kp, "A_variants.snplist", sum(present)); pb <- pct(ka, "B_variants.snplist", sum(!drop))

# ---- 3. Colours and coordinates -----------------------------------------
# Region of each present-day population (assigned by hand)
regions <- list(
 "Sub-Saharan Africa" = w("Aari Agaw Amhara Baka Bakola BantuHerero BantuKenya BantuTswana Bedzan Biaka Bulala Dinka Elmolo Esan Fulani Gambian Hadza Igbo Iraqw Ju_hoan_North Kaba Khomani_San Kikuyu Kongo Laka Lemande Luhya Luo Mada Mandenka Masai Mbuti Mende Mursi Ngumba Ogiek Rendille Sandawe Sengwer Somali Tikar_South Yoruba"),
 "West Asia & N. Africa" = w("Abkhasian Adygei Armenian BedouinB Chechen Druze Georgian Iranian Iraqi_Jew Jordanian Lezgin Mozabite North_Ossetian Palestinian Saharawi Samaritan Turkish Yemenite_Jew"),
 "Europe" = w("Albanian Basque Bergamo Bulgarian Crete Czech English Estonian Finnish French Greek Hungarian Icelandic Norwegian Orcadian Polish Russian Saami Sardinian Spanish Tuscan"),
 "Central & South Asia" = w("Balochi Bengali Brahmin Brahui Burusho Hazara Irula Kalash Kapu Kashmiri_Pandit Kharia Khonda_Dora Kurumba Kusunda Kyrgyz Madiga Makrani Mala Onge Pathan Punjabi Relli Sindhi Tajik Uygur Yadava"),
 "East & SE Asia" = w("Ami Atayal Burmese Cambodian Dai Daur Dusun Han Hezhen Igorot Japanese Kinh Korean Lahu Miao Mongol Naxi Oroqen She Sherpa Thai Tibetan Tu Tujia Xibo Yi"),
 "Siberia & Arctic" = w("Aleut Altaian Chukchi Eskimo_Chaplin Eskimo_Naukan Eskimo_Sireniki Even Itelman Mansi Tubalar Ulchi Yakut"),
 "Americas" = w("Chane Chipewyan Cree Karitiana Mayan Mixe Mixtec Nahua Piapoco Pima Quechua Surui Tlingit Zapotec"),
 "Oceania" = w("Australian Bougainville Hawaiian Maori Papuan Papuan_lowestAustronesian"))
style <- data.frame(row.names = c(names(regions), "Ancient human", "Archaic human", "Ape"),
  col = c("#257de0","#f47230","#6a4ce2","#d28e05","#00a888","#e24d8b","#ec4647","#008a17","#191919","#191919","#191919"),
  pch = c(19, 15, 17, 19, 15, 17, 19, 15, 5, 8, 4))
A <- rd("A_projected.sscore"); B <- rd("B_all_samples.eigenvec"); E <- rd("A_present_day.eigenvec")
B <- B[match(A$IID, B$IID), ]
look <- setNames(rep(names(regions), lengths(regions)), unlist(regions))
modern <- A$IID %in% E$IID
A$set <- ifelse(grepl("Chimp|Gorilla", A$FID), "Ape", ifelse(grepl("Neanderthal|Denisova", A$FID), "Archaic human",
         ifelse(modern, look[sub("\\.DG$", "", A$FID)], "Ancient human")))
A$set[A$FID == "Onge.SG"] <- "Central & South Asia"      # present-day people, shotgun data (projected)
stopifnot(!anyNA(A$set))
for (k in 1:4) {                       # projected scores on the scale of the original PCA
  s <- A[[paste0("PC", k, "_AVG")]]
  A[[paste0("A", k)]] <- s * coef(lm(E[[paste0("PC", k)]] ~ s[match(E$IID, A$IID)] - 1))[1]
}
# PCA signs are arbitrary: show Africa on the right of PC1, Europe above on PC2
if (mean(A$A1[A$set == "Sub-Saharan Africa"]) < 0) A$A1 <- -A$A1
if (mean(A$A2[A$set == "Europe"]) < 0) A$A2 <- -A$A2
D <- data.frame(IID = A$IID, FID = A$FID, set = A$set, A_PC1 = A$A1, A_PC2 = A$A2, A_PC3 = A$A3, A_PC4 = A$A4,
                B_PC1 = B$PC1, B_PC2 = B$PC2, called_pct = 100 * A$ALLELE_CT / (2 * nA))
write.csv(D, f("pca_coordinates.csv"), row.names = FALSE)
write.csv(data.frame(PC = 1:10, A_pct = pa[1:10], B_pct = pb[1:10]), f("pca_variance.csv"), row.names = FALSE)

# ---- 4. Checks ----------------------------------------------------------
# a) build axes from half of the present-day genomes, place the other half on them
plink("plink2.exe", "--bfile", ext, "--keep", f("half.txt"), "--extract", f("A_variants.snplist"), "--maf", min_maf,
      "--freq counts --pca", n_pc, "allele-wts --out", f("tmp_half"))
project("tmp_half", "tmp_half_all"); Q <- rd("tmp_half_all.sscore"); Q <- Q[match(A$IID, Q$IID), ]
half <- A$IID %in% rd("tmp_half.eigenvec")$IID; held <- modern & !half
unlink(Sys.glob(f("tmp_half*"))); unlink(f("half.txt"))
# b) the same person present as .DG and .SG; distance as % of the present-day range
base <- sub("\\.(DG|SG)$", "", A$IID); typ <- sub(".*\\.", "", A$IID)
tw <- intersect(base[grepl("\\.DG$", A$IID)], base[grepl("\\.SG$", A$IID)])
chk <- do.call(rbind, lapply(1:4, function(k) {
  x <- A[[paste0("A", k)]]; y <- Q[[paste0("PC", k, "_AVG")]]
  i <- match(paste0(tw, ".DG"), A$IID); j <- match(paste0(tw, ".SG"), A$IID)
  data.frame(PC = k, heldout_r = abs(cor(x[held], y[held])),
             heldout_scale = unname(coef(lm(y[held] ~ x[held]))[2] / coef(lm(y[half] ~ x[half]))[2]),
             twin_max_pct = max(abs(x[i] - x[j])) / diff(range(x[modern])) * 100,
             region_r2 = summary(lm(x[modern] ~ A$set[modern]))$r.squared)
}))
write.csv(chk, f("pca_checks.csv"), row.names = FALSE)

# ---- 5. 2D plots --------------------------------------------------------
draw <- function(file, x, y, xl, yl, main, keep, ids = character()) {
  d <- D[keep, ]; png(f(file), 2000, 1500, res = 200, type = "cairo"); on.exit(dev.off())
  par(mar = c(4.2, 4.2, 3, 12), las = 1, col.axis = "#666666", fg = "#c2c2c2")
  plot(d[[x]], d[[y]], type = "n", xlab = xl, ylab = yl, main = main, bty = "n", cex.main = 1.05)
  grid(col = "#e7e7e7", lty = 1)
  d <- d[order(d$set %in% c("Ancient human", "Archaic human", "Ape")), ]
  points(d[[x]], d[[y]], col = style[d$set, "col"], pch = style[d$set, "pch"], cex = .85)
  i <- match(ids, d$IID); if (length(i)) text(d[[x]][i], d[[y]][i], names(ids),
    pos = ifelse(d[[x]][i] > par("usr")[1] + .85 * diff(par("usr")[1:2]), 2, 4), cex = .8, font = 2, col = "#191919")
  s <- rownames(style)[rownames(style) %in% d$set]
  legend(par("usr")[2], par("usr")[4], s, col = style[s, "col"], pch = style[s, "pch"], bty = "n", xpd = NA, cex = .85, text.col = "#191919")
}
l <- function(k, p) sprintf("PC%d (%.1f%% of variance)", k, p[k])
human <- !D$set %in% c("Archaic human", "Ape")
draw("pca_A_PC1_PC2.png", "A_PC1", "A_PC2", l(1, pa), l(2, pa), paste0(title, ": PC1 and PC2"), human, label_id)
draw("pca_A_PC3_PC4.png", "A_PC3", "A_PC4", l(3, pa), l(4, pa), paste0(title, ": PC3 and PC4"), human, label_id)
draw("pca_B_PC1_PC2.png", "B_PC1", "B_PC2", l(1, pb), l(2, pb), paste0(title, ": all samples together"), rep(TRUE, nrow(D)),
     c(Chimps = "Chimp", Gorilla = "East_Gorilla" , label_id))

info <- c(title = title, extracted = count(basename(paste0(ext, ".bim"))), nA = nA, nB = nB, ref = sum(present),
          samples = nrow(D), dropped = paste(fam$IID[drop], collapse = ", "), region = region, ld_overlap = ld_overlap,
          ld_removed = FALSE, ld_pruned = FALSE, label = unname(label_id), label_name = names(label_id))
write.csv(data.frame(key = names(info), value = info), f("run_info.csv"), row.names = FALSE)
stopifnot(identical(before, file.info(src)[, c("size", "mtime")]))          # dataset untouched
py <- Sys.which("python"); site <- file.path(work_dir, "Neand_segment", "scripts", "PCA", "build_pca_page.py")
if (nzchar(py)) system2(py, c(site, shQuote(out_dir))) else message("Python not found: PNG plots made, no web page")
print(info); print(chk, digits = 3, row.names = FALSE); print(pa[1:4], digits = 3)
