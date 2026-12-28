# Prepares one chromosome: genotypes of the samples in keep_file, plus a copy of the chromosome for all samples.
# Change the inputs below, then:  source("D:/AI/R_Studio/Neand_segment/scripts/interconnectors/interconnectors_corrected.R")

########## inputs
geno_file      = "D:/Documents/TEMP1/temp/CentralData/Central_8Msnp/RanisFinal/RanisFinal_v01"   # full dataset, only read
CHR            = 11
keep_file      = "D:/AI/R_Studio/Neand_segment/to.keep_4.txt"   # samples to extract; lines starting with # are skipped
Direct_Path_hp = "D:/AI/R_Studio/Direct_Path_hp"           # results folder
plink_exe      = "D:/AI/R_Studio/plink.exe"
plink_memory   = 4000                                      # MB

########## checks
for (f in c(paste0(geno_file, c(".bed", ".bim", ".fam")), keep_file, plink_exe)) {
  if (!file.exists(f)) stop("File not found: ", f)
}
dir.create(Direct_Path_hp, showWarnings = FALSE, recursive = TRUE)
out_file = paste0(Direct_Path_hp, "/direct_pca")
if (normalizePath(geno_file, "/", FALSE) == normalizePath(out_file, "/", FALSE)) {
  stop("geno_file must be the full dataset, not the chromosome copy made by this script.")
}

# Runs PLINK and stops if it fails. Old results are removed first, so they can't be loaded by mistake.
run_plink = function(options, results) {
  results = paste0(out_file, results)
  unlink(results)
  status = system(paste(shQuote(plink_exe), "--memory", plink_memory, "--threads 2",
                        "--bfile", shQuote(geno_file), "--chr", CHR, "--chr-set 27",
                        options, "--out", shQuote(out_file)))
  if (status != 0 || !all(file.exists(results))) stop("PLINK failed, see ", out_file, ".log")
}

List.fam = read.table(paste0(geno_file, ".fam"), fileEncoding = "UTF-8-BOM", header = FALSE)

########## genotypes of the samples in keep_file
run_plink(paste("--keep", shQuote(keep_file), "--recode 12 transpose"), c(".tped", ".tfam"))

tped4 <- read.table(paste0(out_file, ".tped"))
tfam4 <- read.table(paste0(out_file, ".tfam"))

# samples listed in keep_file but not in the dataset
keep_list = read.table(keep_file, header = FALSE, fill = TRUE)          # skips the # lines
not_found = !paste(keep_list$V1, keep_list$V2) %in% paste(tfam4$V1, tfam4$V2)
if (any(not_found)) warning("Not in the dataset: ", paste(keep_list$V2[not_found], collapse = ", "))

# alleles only: 1 = less common allele in these samples, -1 = more common allele, 0 = missing
alleles = as.matrix(tped4[, -(1:4)])
alleles[alleles == 2] <- -1
tped4[, -(1:4)] <- alleles

# ttped4: numbers only, one column per variant.
# Rows 1-4 = chromosome, name, cM, position; sample i is in rows 2*i+3 and 2*i+4.
# The name row is NA, because names are not numbers: use colnames(ttped4) or tped4$V2.
ttped4 = rbind(tped4$V1, NA, tped4$V3, tped4$V4, t(alleles))
rownames(ttped4) = c("chromosome", "name", "cM", "position", paste0(rep(tfam4$V2, each = 2), c("_1", "_2")))
colnames(ttped4) = tped4$V2
rm(alleles)

print(ttped4[, 1:min(5, ncol(ttped4)), drop = FALSE])

########## the same chromosome for all samples
run_plink("--make-bed", c(".bed", ".bim", ".fam"))

# From here on geno_file is the chromosome copy. The inputs above set it back at the next run.
geno_file = out_file

bim4 <- read.table(paste0(out_file, ".bim"), header = FALSE)
if (!identical(tped4$V2, bim4$V2)) stop("tped4 and bim4 do not have the same variants.")
bim4_full = bim4

########## sample numbers: ind01 = first sample in tfam4, ind02 = second, ...
rm(list = ls(pattern = "^ind[0-9]{2}$"))                 # numbers left from an earlier run
for (i in 1:max(24, nrow(tfam4))) assign(sprintf("ind%02d", i), i)   # numbers above nrow(tfam4) have no sample
if (nrow(tfam4) < 25) ind25 = 13                          # as in the original script
ind_num = 1

print(data.frame(number = 1:nrow(tfam4), sample = tfam4$V2))
message("Done: chromosome ", CHR, ", ", nrow(tped4), " variants, ", nrow(tfam4), " samples. Results in ", Direct_Path_hp)
