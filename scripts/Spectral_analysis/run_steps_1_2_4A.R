# Runs step 1, step 2 and step 4A together, in one R session.
# Change the inputs below, then:  source("D:/AI/R_Studio/Neand_segment/scripts/Spectral_analysis/run_steps_1_2_4A.R")

########## inputs
scripts_dir = "D:/AI/R_Studio/Neand_segment/scripts/Spectral_analysis"      # folder with the step scripts
work_dir    = "D:/AI/R_Studio"                                # results folders are made here
geno_file   = "D:/Documents/TEMP1/temp/CentralData/Central_8Msnp/RanisFinal/RanisFinal_v01"
CHR         = 11
snp_file    = "D:/AI/R_Studio/list_snips.txt"      # variant names, one per line, such as 11_110078888

# Results go to their own folder, so snp_file is not overwritten
Direct_Path_hp = paste0(work_dir, "/steps_1_2_4A_chr", CHR)
Path_hp        = Direct_Path_hp

########## variant list (V1 = chromosome, V2 = variant name)
snp_names = trimws(readLines(snp_file))
snp_names = snp_names[ !snp_names %in% c("", "NA") ]
snp_list_report = data.frame(V1 = sub("_.*", "", snp_names), V2 = snp_names)
if (!any(snp_list_report$V1 == CHR)) stop("No chromosome ", CHR, " variants in ", snp_file)
dir.create(Direct_Path_hp, showWarnings = FALSE)

########## step 1: extract and recode
source(paste0(scripts_dir, "/step_1_tped_A_corrected.R"))

########## step 2: align to the reference (chimp)
source(paste0(scripts_dir, "/Step2_Main_realignment.R"))

########## names used by steps 4A and 4B for the PDF file (same as in All_8_steps)
out_dir = paste0(Path_hp, "/html/PDF")
region  = paste(format(range(tped4_A[, 4]), scientific = FALSE, trim = TRUE), collapse = "-")

########## sample order: an order already in this R session is kept, otherwise it is made from this region
if (exists("sum_of_the_row_t4_saved")) {
  message("Using the sample order already saved in this R session.")
} else {
  message("No saved sample order: making one from this region.")
  sum_of_the_row_t4_saved = colSums(tped4_A[, 2*(1:nrow(tfam4_A)) + 4])
}

########## step 4A: table and heatmap
source(paste0(scripts_dir, "/Step4A_MajorAl_dataframe_Keep_order_corrected.R"))

message("Done: ", nrow(tped4_A), " variants, ", nrow(tfam4_A), " samples. Results in ", Direct_Path_hp)
