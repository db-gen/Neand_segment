# Runs the numbered scripts one after another, in one R session. Stops at the first error.
# In RStudio:  source("D:/AI/R_Studio/Neand_segment/scripts/run_all_steps.R")
# The inputs (chromosome, dataset, samples, results folder) are set below; the region for the second report is set in script 8.
# A new numbered script must be added here by hand.



########## inputs
rm(list = ls())
setwd("D:/AI/R_Studio")
geno_file      = "D:/Documents/TEMP1/temp/CentralData/Central_8Msnp/RanisFinal/RanisFinal_v01"   # full dataset, only read
CHR            = 11
keep_file      = "D:/AI/R_Studio/Neand_segment/to.keep_4.txt"            # samples to extract; lines starting with # are skipped
Direct_Path_hp = "D:/AI/R_Studio/Direct_Path_hp"           # results folder
plink_exe      = "D:/AI/R_Studio/plink.exe"
plink_memory   = 4000                                      # MB

#####


# 1. Load one chromosome: genotypes of the samples in to.keep_4.txt, and a copy of the chromosome for all samples
message("\n===== 1_Load_CHR_data_interconnectors.R")
source("D:/AI/R_Studio/Neand_segment/scripts/1_Load_CHR_data_interconnectors.R")

# Scripts 5, 6 and 7 save their results in Path_hp: use the results folder set above
Path_hp = Direct_Path_hp

# 2. Choose the variants where the selected samples differ (now Altai.DG and Chimp), and keep every 10th
message("\n===== 2_Step1_Super_interconnectors.R")
source("D:/AI/R_Studio/Neand_segment/scripts/2_Step1_Super_interconnectors.R")

# 3. Extract the chosen variants for all samples, and set the reference sample (Chimp)
message("\n===== 3_tped_A_corrected.R")
source("D:/AI/R_Studio/Neand_segment/scripts/3_tped_A_corrected.R")

# 4. Align the alleles of all samples to the reference
message("\n===== 4_Step2_Main_realignment.R")
source("D:/AI/R_Studio/Neand_segment/scripts/4_Step2_Main_realignment.R")

# 5. Compare every sample with 9 reference samples: charts and tables for the major and minor allele.
#    Also makes the sample order used in scripts 6 and 7
message("\n===== 5_Comp_8_Major_Minor_same_order.R")
source("D:/AI/R_Studio/Neand_segment/scripts/5_Comp_8_Major_Minor_same_order.R")

# 6. Heatmap of the major alleles (PDF)
message("\n===== 6_Step4A_MajorAl_dataframe_Keep_order_corrected.R")
source("D:/AI/R_Studio/Neand_segment/scripts/6_Step4A_MajorAl_dataframe_Keep_order_corrected.R")

# 7. Heatmap of the minor alleles (PDF), same sample order
message("\n===== 7_Step4B_MinorAl_dataframe_Keep_order_corrected.R")
source("D:/AI/R_Studio/Neand_segment/scripts/7_Step4B_MinorAl_dataframe_Keep_order_corrected.R")

# 8. Write all variants of one region to Direct_Path_hp/list_snips.txt, for the second report below.
#    The chromosome and positions are set in script 8
message("\n===== 8_Update_list_snips.R")
source("D:/AI/R_Studio/Neand_segment/scripts/8_Update_list_snips.R")

message("\nDone. Charts and tables are in ", Path_hp, "/html/PDF")


#### Neanderthal  Segment report 




# 3. Extract the chosen variants in list_snips.txt for all samples
message("\n===== 3_tped_A_corrected.R")
source("D:/AI/R_Studio/Neand_segment/scripts/3_tped_A_corrected.R")

# 4. Align the alleles of all samples to the reference "Chimp"
message("\n===== 4_Step2_Main_realignment.R")
source("D:/AI/R_Studio/Neand_segment/scripts/4_Step2_Main_realignment.R")

# 5. Compare every sample with 9 reference samples: charts and tables for the major and minor allele.
#    Also makes the sample order used in scripts 6 and 7
message("\n===== 5_Comp_8_Major_Minor_same_order.R")
source("D:/AI/R_Studio/Neand_segment/scripts/5_Comp_8_Major_Minor_same_order.R")

# 6. Heatmap of the major alleles (PDF)
message("\n===== 6_Step4A_MajorAl_dataframe_Keep_order_corrected.R")
source("D:/AI/R_Studio/Neand_segment/scripts/6_Step4A_MajorAl_dataframe_Keep_order_corrected.R")

# 7. Heatmap of the minor alleles (PDF), same sample order
message("\n===== 7_Step4B_MinorAl_dataframe_Keep_order_corrected.R")
source("D:/AI/R_Studio/Neand_segment/scripts/7_Step4B_MinorAl_dataframe_Keep_order_corrected.R")

