# Fills list_snips.txt with every variant between two positions on one chromosome.
#
# In RStudio:   change the three inputs, then  source("D:/AI/R_Studio/Neand_segment/scripts/8_Update_list_snips.R")
# geno_file comes from run_all_steps.R; to run this script alone, turn on its geno_file line below

########## inputs
# CHR        = 11
# 
# lower_snip = 55259844      # lowest position (build 37), included. In 11_110078888 it is the part after "_"
# upper_snip = 55821610      # highest position, included

# CHR        = 6
# 
# lower_snip = 25500000      # lowest position (build 37), included. In 11_110078888 it is the part after "_"
# upper_snip = 33500000      # highest position, included
# 
# CHR        = 8
# lower_snip = 112000000  
# upper_snip = 115000000  


CHR        =11
lower_snip = 45000000 
upper_snip = 57000000


list_file  = "Direct_Path_hp/list_snips.txt"
# geno_file  = "D:/Documents/TEMP1/temp/CentralData/Central_8Msnp/RanisFinal/RanisFinal_v01"      # only read
plink2_exe = "D:/AI/R_Studio/plink2.exe"

# Values given on the command line replace the inputs above
args = commandArgs(trailingOnly = TRUE)
if (length(args) == 3) {
  CHR        = suppressWarnings(as.numeric(args[1]))
  lower_snip = suppressWarnings(as.numeric(args[2]))
  upper_snip = suppressWarnings(as.numeric(args[3]))
} else if (length(args) > 0) {
  stop("Give exactly three values: CHR LOWER UPPER")
}

########## check the inputs
if (!CHR %in% 1:22) stop("CHR must be a number from 1 to 22.")
for (v in list(lower_snip, upper_snip)) {
  if (!is.numeric(v) || length(v) != 1 || is.na(v) || v < 1 || v > 3e8 || v != round(v)) {
    stop("lower_snip and upper_snip must be whole positions, such as 110078888.")
  }
}
if (lower_snip > upper_snip) stop("lower_snip is higher than upper_snip.")
if (!file.exists(plink2_exe)) stop("PLINK 2 not found: ", plink2_exe)

########## find the variants
as_position = function(x) format(x, scientific = FALSE, trim = TRUE)
tmp_out = tempfile("snips_")
plink_text = suppressWarnings(system2(plink2_exe,
  c("--bfile", shQuote(geno_file), "--chr", CHR,
    "--from-bp", as_position(lower_snip), "--to-bp", as_position(upper_snip),
    "--write-snplist", "--out", shQuote(tmp_out)),
  stdout = TRUE, stderr = TRUE))
tmp_list = paste0(tmp_out, ".snplist")
if (!is.null(attr(plink_text, "status")) || !file.exists(tmp_list)) {
  stop("No list was made and ", basename(list_file), " was not changed. PLINK said:\n",
       paste(grep("^Error", plink_text, value = TRUE), collapse = "\n"))
}
new_snips = readLines(tmp_list)
unlink(paste0(tmp_out, "*"))

########## keep the old list as list_snips_previous.txt, then write the new one
if (file.exists(list_file)) {
  if (!file.copy(list_file, sub("\\.txt$", "_previous.txt", list_file), overwrite = TRUE)) {
    stop("Could not back up ", list_file, ", so it was not changed.")
  }
}
write.table(new_snips, file = list_file, col.names = F, row.names = F, quote = F)

message(length(new_snips), " variants written to ", list_file, " (chromosome ", CHR, ", ",
        as_position(lower_snip), " to ", as_position(upper_snip), ")")
message("First: ", new_snips[1], "   Last: ", new_snips[length(new_snips)])
