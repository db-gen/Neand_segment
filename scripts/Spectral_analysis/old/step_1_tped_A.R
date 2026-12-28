library(tidyverse)
library(circlize)
library(vegan) # for reorder.hclust
library(dendextend) # for color_branches
library(admixtools)

library(phylogram)
library(ape)

library(dendextend)
library(pheatmap)

library(tidyverse)
library(plotly)



########################### sum of the rows on dataframe / matrix  === required function
# dataframe = t4
sum_of_the_row = function(dataframe ){
  ncol(dataframe )
  nrow(dataframe )   
  i =2
  sum_nrow = NULL 
  sum_nrow[1] = 0
  for (i in  1:  nrow(dataframe )   ) {
    sum (dataframe[i,]) 
    sum_nrow [i] =  sum (dataframe[i,]) 
  }
  return(sum_nrow)
}



snp_list_report

# snp_list_report1 = snp_list_report
# snp_list_report = snp_list_report[(1:6000)*10 , ]
# snp_list_report = snp_list_report [snp_list_report$V1 == CHR,  ]

list_chr0 = snp_list_report$V2

list_chr1 =list_chr0
############# from file:
write.table(list_chr1,  file = paste0(      Direct_Path_hp , "/list_snips.txt"), col.names =  F, row.names = F, quote = F)

geno_file
# geno_file =  paste0(  Direct_Path_hp , "/all_17k_CHR_temp_pca")


system(paste0("plink2 --memory 12000 --threads 2 --bfile  ",  geno_file,                       
              #  "  --merge 35D/temp123 --geno 0.5  --mind 0.5 --maf 0.005 --nonfounders ",
              " --chr ",CHR," --extract  " ,  Direct_Path_hp , "/list_snips.txt" ,
            #  " --keep ",    Direct_Path_hp ,"/to.keep2.txt ",
              #  " --keep ",    Direct_Path_hp ,"/to.keep_Pap.txt ",
              " --allow-no-sex ",
              # " --recode --out " ,
              " --recode 12  transpose ",   
              " --out " ,   Direct_Path_hp , "/CHR_24_tmp ") )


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
tped4_A$V1 [tped4_A$V1 == -1 ] <- 2


######################  Chimp re-alignement ############################################################### <---
# ind25 =  which (tfam4_A$V2 ==  "Chimp"  )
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

tfam4_A$V2 [ind25]
tfam4_A$V2 [ind02_m]
 
