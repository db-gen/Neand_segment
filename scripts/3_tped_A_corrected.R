# library(tidyverse)
# library(circlize)
# library(vegan) # for reorder.hclust
# library(dendextend) # for color_branches
# library(admixtools)
# 
# library(phylogram)
# library(ape)
# 
# library(pheatmap)
# 
# library(plotly)



########################### sum of the rows on dataframe / matrix  === required function
# dataframe = t4
# sum_of_the_row = function(dataframe ){
#   ncol(dataframe )
#   nrow(dataframe )   
#   i =2
#   sum_nrow = NULL 
#   sum_nrow[1] = 0
#   for (i in  1:  nrow(dataframe )   ) {
#     sum (dataframe[i,]) 
#     sum_nrow [i] =  sum (dataframe[i,]) 
#   }
#   return(sum_nrow)
# }


########################### inputs: create these BEFORE running this script
# snp_list_report : table with the chromosome in V1 and the variant name in V2
# Direct_Path_hp  : folder for list_snips.txt and the CHR_24_tmp files
# geno_file       : PLINK dataset, path without .bed / .bim / .fam
# CHR             : chromosome number
for (needed in c("snp_list_report", "Direct_Path_hp", "geno_file", "CHR")) {
  if (!exists(needed)) stop("Create '", needed, "' before running this script.")
}

# Keep using PLINK 2: PLINK 1.9 gives the opposite 1 / 2 allele codes.
plink2_exe = "D:/AI/R_Studio/plink2.exe"
if (!file.exists(plink2_exe)) stop("PLINK 2 not found: ", plink2_exe)

# snp_list_report1 = snp_list_report
# snp_list_report = snp_list_report[(1:6000)*10 , ]
# snp_list_report = snp_list_report [snp_list_report$V1 == CHR,  ]

# list_chr0 = snp_list_report$V2
# 
# list_chr1 =list_chr0[!is.na(list_chr0)]     # drop empty (NA) names
# if (length(list_chr1) == 0) stop("snp_list_report has no variant names in V2.")
# ############# from file:
# write.table(list_chr1,  file = paste0(      Direct_Path_hp , "/list_snips.txt"), col.names =  F, row.names = F, quote = F)

# geno_file =  paste0(  Direct_Path_hp , "/all_17k_CHR_temp_pca")


plink_status = system(paste0(shQuote(plink2_exe), " --memory 12000 --threads 2 --bfile  ",  shQuote(geno_file),
              #  "  --merge 35D/temp123 --geno 0.5  --mind 0.5 --maf 0.005 --nonfounders ",
              " --chr ",CHR," --extract  " ,  shQuote(paste0(Direct_Path_hp , "/list_snips.txt")) ,
            #  " --keep ",    shQuote(paste0(Direct_Path_hp ,"/to.keep2.txt")),
              #  " --keep ",    shQuote(paste0(Direct_Path_hp ,"/to.keep_Pap.txt")),
              " --allow-no-sex ",
              # " --recode --out " ,
              " --recode 12  transpose ",
              " --out " ,   shQuote(paste0(Direct_Path_hp , "/CHR_24_tmp")) ) )

# Stop here if PLINK failed, so an old CHR_24_tmp.tped is never read by mistake
if (plink_status != 0) stop("PLINK failed (code ", plink_status, "). See ", Direct_Path_hp, "/CHR_24_tmp.log")


# system(paste0("plink2 --memory 12000 --threads 2 --bfile  ",  geno_file,                       
#               #  "  --merge 35D/temp123 --geno 0.5  --mind 0.5 --maf 0.005 --nonfounders ",
#               " --chr ",CHR," --extract  " ,  Direct_Path_hp , "/list_snips.txt" ,
#               " --keep ",    Direct_Path_hp ,"/to.keep2.txt ",
#             #  " --keep ",    Direct_Path_hp ,"/to.keep_Pap.txt ",
#               #     " --allow-no-sex ",
#               # " --recode --out " ,
#               " --recode   transpose ",   
#               " --out " ,   Direct_Path_hp , "/CHR_24_tmp_fc ") )
# 
# 


# system(paste0("plink2 --memory 12000 --threads 2 --bfile  ",  geno_file,
#               #  "  --merge 35D/temp123 --geno 0.5  --mind 0.5 --maf 0.005 --nonfounders ",
#               " --chr ",CHR," --extract  " ,  Direct_Path_hp , "/list_snips.txt" ,
#               #     " --allow-no-sex ",
#               # " --recode --out " ,
#               " --make-bed ",
#               " --out " ,   Direct_Path_hp , "/CHR_24_tmp_bim ") )
# 
# bim4_A <- read.table(paste0( Direct_Path_hp ,"/CHR_24_tmp_bim.bim" ), header = F)  ##
# # ####################



tped4_A <- read.table(paste0( Direct_Path_hp ,"/CHR_24_tmp.tped") )
tfam4_A <- read.table(paste0( Direct_Path_hp ,"/CHR_24_tmp.tfam") )

# 
# tped4_fc <- read.table(paste0( Direct_Path_hp ,"/CHR_24_tmp_fc.tped") )
# tfam4_fc <- read.table(paste0( Direct_Path_hp ,"/CHR_24_tmp_fc.tfam") )


tped4_A [ (tped4_A) ==2]    <- -1
tped4_A$V1 [tped4_A$V1 == -1 ] <- 2     # chromosome 2 was changed to -1 by the line above


######################  Chimp re-alignement ############################################################### <---
ind25 =  which (tfam4_A$V2 ==  "Chimp"  )
# ind02_m = ind25     #    ind02_m = ind20    ### Realignement individual !!!
 # ind02_m =  which (tfam4_A$V2 ==  "Mota.SG"  )
 # ind02_m =  which (tfam4_A$V2 ==  "oub002.DG"  )
 # ind02_m =  which (tfam4_A$V2 ==  "Nea2.SG"  )
 # ind02_m =  which (tfam4_A$V2 ==  "flo003.SG"  )
 # ind02_m =  which (tfam4_A$V2 ==  "Ust_Ishim.DG"  )
 ind02_m =  which (tfam4_A$V2 ==  "Chimp"  )
# ind02_m =  which (tfam4_A$V2 ==  "ONG-9.SG"  )
# ind02_m =  which (tfam4_A$V2 ==  "flo018.SG"  )
 # ind02_m =  which (tfam4_A$V2 ==  "iran11"  )
 # ind02_m =  which (tfam4_A$V2 ==  "HGDP00932"  )
 # ind02_m =  which (tfam4_A$V2 ==  "HGDP01211"  ) # 
# ind02_m =  which (tfam4_A$V2 ==  "R7.SG"  )
# ind02_m =  which (tfam4_A$V2 ==  "HGDP00987"  ) 
# ind02_m =  which (tfam4_A$V2 ==  "Denisova25.DG" )
# ind02_m =  which (tfam4_A$V2 ==  "HGDP00932"  ) 
# ind02_m =  which (tfam4_A$V2 ==  "HGDP00474"  ) # Mbuti

# The reference must match exactly one sample
if (length(ind02_m) != 1) stop("The re-alignment individual matches ", length(ind02_m), " samples, expected 1.")

tfam4_A$V2 [ind25]
tfam4_A$V2 [ind02_m]
 
