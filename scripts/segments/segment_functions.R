# segment_functions.R - functions shared by the two segment scripts in this folder. Nothing to run here.

# Run PLINK 2 and stop with its message if it fails. PLINK can hang when it runs out of memory, so there is a time limit.
run_plink2 <- function(args, out, minutes = 10) {
  text <- suppressWarnings(system2(plink2_exe, c("--bfile", shQuote(geno_file), args, "--threads 2",
            "--memory", plink_memory, "--out", shQuote(out)), stdout = TRUE, stderr = TRUE, timeout = 60 * minutes))
  if (!is.null(attr(text, "status")))
    stop("PLINK 2 failed:\n", paste(tail(text, 5), collapse = "\n"), call. = FALSE)
}

# Genotypes as a table: one row per variant, one column per sample (0, 1, 2 or NA).
# samples = rows of the .fam file that were extracted, in the same order
read_genotypes <- function(out, samples) {
  x <- data.table::fread(paste0(out, ".traw"), data.table = FALSE)
  g <- as.matrix(x[, -(1:6), drop = FALSE])
  if (!identical(colnames(g), paste(samples$V1, samples$V2, sep = "_"))) stop("Samples are not in the expected order")
  colnames(g) <- samples$V2
  list(id = x$SNP, pos = x$POS, g = g)
}

# Count copies of the derived allele: the one the outgroup (chimp) does not have
derived_copies <- function(g, outgroup) {
  flip <- which(outgroup == 2)
  g[flip, ] <- 2 - g[flip, ]
  g
}

# Informative variants: derived allele with 2 copies in every Neanderthal, and rare in the African reference panel
find_informative <- function(d, outgroup) {
  which(!is.na(outgroup) & outgroup != 1 &
        rowSums(d[, neanderthals] == 2, na.rm = TRUE) == length(neanderthals) &
        rowSums(d[, african], na.rm = TRUE) <= max_african_copies &
        rowSums(!is.na(d[, african])) >= min_african_called)
}

# Find the segments of one sample. copies = derived copies at the informative variants, pos = their positions.
# Each variant adds log(probability with a Neanderthal copy / probability without one).
# A segment is kept when its score is above min_score, and it ends when the score falls by more than min_score.
find_segments <- function(copies, pos, diploid) {
  k <- which(!is.na(copies))
  has <- copies[k] > 0
  p1 <- if (diploid) 0.97 else 0.50        # derived allele seen when there is a Neanderthal copy
  p0 <- 0.02                               # derived allele seen when there is none
  L <- ifelse(has, log(p1 / p0), log((1 - p1) / (1 - p0)))
  found <- list(); score <- 0; first <- 1; best <- 0; last <- 1
  keep <- function() if (best > min_score) found[[length(found) + 1]] <<- c(first, last, best)
  for (i in seq_along(L)) {
    if (score <= 0) { keep(); score <- 0; first <- i; best <- 0 }
    score <- score + L[i]
    if (score > best) { best <- score; last <- i }
    if (best - score > min_score) { keep(); score <- 0; best <- 0; first <- i + 1 }
  }
  keep()
  if (!length(found)) return(NULL)
  r <- do.call(rbind, found)
  data.frame(from = pos[k[r[, 1]]], to = pos[k[r[, 2]]], variants = r[, 2] - r[, 1] + 1, score = round(r[, 3], 1),
             mean_dose = mapply(function(a, b) mean(copies[k[a:b]]) / 2, r[, 1], r[, 2]))
}

# Read the .fam file and the groups file (same format as for the PCA), and check the reference samples
load_samples <- function() {
  for (x in c(paste0(geno_file, c(".bed", ".bim", ".fam")), plink2_exe, groups_file))
    if (!file.exists(x)) stop("File not found: ", x)
  fam <- read.table(paste0(geno_file, ".fam"), colClasses = "character")
  if (anyDuplicated(fam$V2)) stop("Sample IDs in the .fam file must be unique")
  groups <- read.delim(groups_file, colClasses = "character", quote = "")
  row <- match(fam$V2, groups$name); row <- ifelse(is.na(row), match(fam$V1, groups$name), row)
  if (anyNA(row)) stop("Not in the groups file: ", paste(head(fam$V2[is.na(row)]), collapse = ", "))
  fam$group <- groups$group[row]; fam$role <- groups$role[row]
  missing <- setdiff(c(outgroup_id, neanderthals), fam$V2)
  if (length(missing)) stop("Not in the dataset: ", paste(missing, collapse = ", "))
  fam
}

# Settings on the command line, as name=value
read_args <- function(allowed) {
  args <- commandArgs(trailingOnly = TRUE)
  key <- sub("=.*", "", args)
  if (!all(grepl("=", args)) || !all(key %in% allowed)) stop("Use only: ", paste0(allowed, "=...", collapse = " "))
  setNames(as.list(sub("^[^=]*=", "", args)), key)
}
