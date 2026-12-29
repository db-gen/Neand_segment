# 1_segments_chr11_centromere.R - finds Neanderthal segments around the chromosome 11 centromere in every sample.
# Gives the segment limits, the carriers by group and the comparison with reference genomes.
#
# In RStudio:       source("D:/AI/R_Studio/Neand_segment/scripts/segments/1_segments_chr11_centromere.R")
# From a terminal:  Rscript 1_segments_chr11_centromere.R [out=D:/my/folder]
# Settings are in settings_segments.R. The dataset is only read.
#
# Results, in <out_root>/<dataset>_chr11_segments:
#   segments.csv         every segment found; type = spanning (both sides of the centromere), right_part, left_part or other
#   carrier_groups.csv   individuals with the spanning segment, by group, with exact 95% intervals
#   differences.csv      homozygous differences between two-copy carriers and reference genomes
#   tests.txt            European Mesolithic against present-day Europe (Fisher's exact test)

script_dir <- "D:/AI/R_Studio/Neand_segment/scripts/segments"
source(file.path(script_dir, "settings_segments.R"))
source(file.path(script_dir, "segment_functions.R"))
args <- read_args("out"); if (!is.null(args$out)) out_root <- args$out

CHR <- 11; from_mb <- 35; to_mb <- 75        # part of the chromosome that is scanned
compare_mb <- c(48.0, 56.63)                 # part used for differences.csv
two_copies <- c("Utsa22", "hoe003.DG", "hoe005.SG", "I4596.SG", "Chan.SG")
compare_with <- c("Vindija33.19.DG", "Altai.DG", "Chagyrskaya8.DG", "Denisova.DG", "Denisova25.DG", "HG03100", "RNI013.DG", "Chimp")
right_part_before <- 56.5e6                  # a right_part segment starts between the centromere gap and here
mesolithic <- "_Meso|_WHG"; not_european <- "Russia|Morocco|Georgia"     # population names

# ---- Data ---------------------------------------------------------------
fam <- load_samples()
african <- fam$V2[fam$V1 %in% african_populations]
out_dir <- file.path(out_root, paste0(basename(geno_file), "_chr", CHR, "_segments"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
tmp <- tempfile("seg_")
run_plink2(c("--chr", CHR, "--from-mb", from_mb, "--to-mb", to_mb, "--export A-transpose"), tmp)
x <- read_genotypes(tmp, fam); unlink(paste0(tmp, "*"))
G <- x$g; pos <- x$pos; D <- derived_copies(G, G[, outgroup_id])
i <- which.max(diff(pos)); gap <- pos[c(i, i + 1)]        # the longest stretch without variants = the centromere
message("Centromere gap: ", gap[1], " to ", gap[2])

# ---- Segments -----------------------------------------------------------
inf <- find_informative(D, G[, outgroup_id])
message(length(african), " African reference genomes, ", length(inf), " informative variants")
diploid <- colMeans(G == 1, na.rm = TRUE) > 0.02          # pseudo-haploid samples have almost no heterozygous sites
scan <- which(!fam$group %in% c("Archaic human", "Ape"))
seg <- do.call(rbind, lapply(scan, function(s) {
  r <- find_segments(D[inf, s], pos[inf], diploid[s])
  if (!is.null(r)) data.frame(sample = fam$V2[s], population = fam$V1[s], group = fam$group[s], diploid = diploid[[s]], r)
}))
seg$length_mb <- (seg$to - seg$from) / 1e6
seg$type <- "other"
seg$type[seg$from > gap[2] & seg$from < right_part_before & seg$to > 55.5e6 & seg$variants > 40] <- "right_part"
seg$type[seg$from > 47.9e6 & seg$from <= gap[1] & seg$to > 48.3e6 & seg$to <= gap[1]] <- "left_part"
seg$type[seg$from <= gap[1] & seg$to >= gap[2]] <- "spanning"
seg <- seg[order(match(seg$type, c("spanning", "right_part", "left_part", "other")), -seg$length_mb), ]
write.csv(seg, file.path(out_dir, "segments.csv"), row.names = FALSE)

# ---- Carriers by group: two genomes of one individual (.DG and .SG) count once --------
human <- fam[scan, ]
human$person <- sub("\\.(DG|SG)$", "", human$V2)
human$carrier <- human$person %in% human$person[human$V2 %in% seg$sample[seg$type == "spanning"]]
human <- human[!duplicated(human$person), ]
meso <- human$group == "Ancient human" & grepl(mesolithic, human$V1) & !grepl(not_european, human$V1)
human$group[human$group == "Ancient human"] <- "Other ancient"; human$group[meso] <- "European Mesolithic"
freq <- aggregate(cbind(carriers = carrier, individuals = 1) ~ group, human, sum)
ci <- t(mapply(function(k, n) binom.test(k, n)$conf.int, freq$carriers, freq$individuals))
freq <- data.frame(freq, percent = round(100 * freq$carriers / freq$individuals, 1), low95 = round(100 * ci[, 1], 1),
                   high95 = round(100 * ci[, 2], 1))
write.csv(freq, file.path(out_dir, "carrier_groups.csv"), row.names = FALSE)

compare <- function(rows) {
  k <- human[rows | human$group == "Europe", ]
  p <- fisher.test(table(k$group, k$carrier))$p.value
  m <- k$group != "Europe"
  paste0(sum(k$carrier[m]), " of ", sum(m), " European Mesolithic, ", sum(k$carrier[!m]), " of ", sum(!m),
         " present-day Europe, P = ", signif(p, 2))
}
tests <- c(paste("All:", compare(meso)),
           paste("Without Hoedic (hoe...):", compare(human$group == "European Mesolithic" & !grepl("^hoe", human$V2))))
writeLines(tests, file.path(out_dir, "tests.txt"))

# ---- Homozygous differences ----------------------------------------------
w <- pos > compare_mb[1] * 1e6 & pos < compare_mb[2] * 1e6
pairs <- expand.grid(reference = compare_with, sample = two_copies, stringsAsFactors = FALSE)[, 2:1]
n <- t(mapply(function(a, b) {
  p <- G[w, a]; q <- G[w, b]; h <- !is.na(p) & !is.na(q) & p != 1 & q != 1
  c(sites = sum(h), different = sum(p[h] != q[h]))
}, pairs$sample, pairs$reference))
pairs <- data.frame(pairs, n, percent = round(100 * n[, "different"] / n[, "sites"], 2))
write.csv(pairs, file.path(out_dir, "differences.csv"), row.names = FALSE)

print(freq, row.names = FALSE); writeLines(tests)
one <- seg[seg$type == "spanning", ]; one <- one[!duplicated(sub("\\.(DG|SG)$", "", one$sample)), ]
message(nrow(one), " individuals with the spanning segment, median length ", round(median(one$length_mb), 2), " Mb")
message("Results: ", out_dir)
