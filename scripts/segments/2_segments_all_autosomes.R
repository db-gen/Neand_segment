# 2_segments_all_autosomes.R - finds Neanderthal segments on all autosomes of the present-day genomes that are not in the
# African reference panel, and ranks the chromosome 11 centromere segment among them. Takes several minutes.
#
# In RStudio:       source("D:/AI/R_Studio/Neand_segment/scripts/segments/2_segments_all_autosomes.R")
# From a terminal:  Rscript 2_segments_all_autosomes.R [chr=1,2,3] [out=D:/my/folder]
# Settings are in settings_segments.R. The dataset is only read. Do not run other large analyses at the same time (memory).
#
# Results, in <out_root>/<dataset>_autosome_segments:
#   segments.csv   every segment, longest first; length_no_gaps_mb = without stretches of more than 1 Mb that have no variants
#   summary.txt    where the chromosome 11 segment ranks

script_dir <- "D:/AI/R_Studio/Neand_segment/scripts/segments"
source(file.path(script_dir, "settings_segments.R"))
source(file.path(script_dir, "segment_functions.R"))
args <- read_args(c("chr", "out")); if (!is.null(args$out)) out_root <- args$out
chromosomes <- if (is.null(args$chr)) 1:22 else as.integer(strsplit(args$chr, ",")[[1]])
if (anyNA(chromosomes) || !all(chromosomes %in% 1:22)) stop("chr must be numbers from 1 to 22, such as chr=7,11")
min_gap <- 1e6

# ---- Samples ------------------------------------------------------------
fam <- load_samples()
african <- fam$V2[fam$V1 %in% african_populations]
people  <- fam$V2[fam$role == "axes" & !fam$V2 %in% african]          # present-day genomes
out_dir <- file.path(out_root, paste0(basename(geno_file), "_autosome_segments"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
tmp <- tempfile("seg_")
ref <- fam[fam$V2 %in% c(outgroup_id, neanderthals, african), ]
use <- fam[fam$V2 %in% people, ]
write.table(ref[, 1:2], paste0(tmp, "_ref.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(use[, 1:2], paste0(tmp, "_use.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)
message(length(people), " genomes, ", length(african), " African reference genomes")

# ---- One chromosome at a time -------------------------------------------
seg <- do.call(rbind, lapply(chromosomes, function(chr) {
  # reference samples first: they show which variants are informative
  run_plink2(c("--chr", chr, "--keep", shQuote(paste0(tmp, "_ref.txt")), "--export A-transpose"), paste0(tmp, "_r"))
  x <- read_genotypes(paste0(tmp, "_r"), ref)
  chimp <- x$g[, outgroup_id]
  inf <- find_informative(derived_copies(x$g, chimp), chimp)
  writeLines(x$id[inf], paste0(tmp, "_inf.txt"))
  run_plink2(c("--extract", shQuote(paste0(tmp, "_inf.txt")), "--keep", shQuote(paste0(tmp, "_use.txt")),
               "--export A-transpose"), paste0(tmp, "_u"))
  y <- read_genotypes(paste0(tmp, "_u"), use)
  if (!identical(y$id, x$id[inf])) stop("Variants are not in the expected order")
  d <- derived_copies(y$g, chimp[inf])
  s <- do.call(rbind, lapply(people, function(p) {
    r <- find_segments(d[, p], y$pos, TRUE)
    if (!is.null(r)) data.frame(sample = p, chr = chr, r)
  }))
  i <- which(diff(x$pos) > min_gap)
  gap <- rep(0, nrow(s))
  for (k in i) { over <- s$from <= x$pos[k] & s$to >= x$pos[k + 1]; gap[over] <- gap[over] + x$pos[k + 1] - x$pos[k] }
  s$length_mb <- (s$to - s$from) / 1e6
  s$length_no_gaps_mb <- s$length_mb - gap / 1e6
  message("chromosome ", chr, ": ", length(inf), " informative variants, ", nrow(s), " segments")
  s
}))
unlink(paste0(tmp, "*"))
seg <- data.frame(population = fam$V1[match(seg$sample, fam$V2)], seg)[, c("sample", "population", names(seg)[-1])]
seg <- seg[order(-seg$length_mb), ]
write.csv(seg, file.path(out_dir, "segments.csv"), row.names = FALSE)

# ---- The chromosome 11 centromere segment among all segments ------------
is11 <- seg$chr == 11 & seg$from < 50.4e6 & seg$to > 55.1e6
lines <- paste(nrow(seg), "segments in", length(unique(seg$sample)), "genomes, chromosomes", paste(chromosomes, collapse = " "))
if (any(is11)) {
  who <- seg$sample[is11]
  longest <- tapply(seg$length_mb, seg$sample, max)
  top <- order(-seg$length_no_gaps_mb)[1:min(15, nrow(seg))]
  lines <- c(lines,
    paste(sum(is11), "genomes with the chromosome 11 segment; it is the longest segment in",
          sum(seg$length_mb[is11] == longest[who]), "of them"),
    paste("Median longest segment in the other genomes:", round(median(longest[!names(longest) %in% who]), 2), "Mb"),
    paste("Median length without gaps:", round(median(seg$length_no_gaps_mb[is11]), 2), "Mb"),
    paste("Among the", length(top), "longest without gaps:", sum(is11[top])))
}
writeLines(lines, file.path(out_dir, "summary.txt")); writeLines(lines)
message("Results: ", out_dir)
