 library(tidyverse)
# library(circlize)
# library(vegan) # for reorder.hclust
# library(dendextend) # for color_branches
# library(admixtools)
# 
# library(phylogram)
# library(ape)
# 
# library(dendextend)
# library(pheatmap)
# 
# library(tidyverse)
# library(plotly)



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


c(  tfam4$V2 [ind01] ,   tfam4$V2 [ind02],   tfam4$V2 [ind03],  tfam4$V2 [ind04],   tfam4$V2 [ind05],   tfam4$V2 [ind06]  ,   tfam4$V2 [ind07] ,   tfam4$V2 [ind08] ,  tfam4$V2 [ind09] ,  tfam4$V2 [ind10] , 
    tfam4$V2 [ind11] ,   tfam4$V2 [ind12], tfam4$V2 [ind13] , tfam4$V2 [ind14] , tfam4$V2 [ind15] ,
    tfam4$V2 [ind16] , tfam4$V2 [ind17], tfam4$V2 [ind18]  , tfam4$V2 [ind19] , tfam4$V2 [ind20],  tfam4$V2 [ind21] , 
    tfam4$V2 [ind22]  ,  tfam4$V2 [ind23],  tfam4$V2 [ind24] ,  tfam4$V2 [ind25])  

# # 
prime_count =  
  
#-           as.numeric( ttped4[ 2*ind01 + 3 ,  ]  )  +
-           as.numeric( ttped4[ 2*ind01 + 4 ,  ]  )  +
# # #    # # # 
#  as.numeric( ttped4[ 2*ind02 + 3 ,  ]  )  +  
#  as.numeric( ttped4[ 2*ind02 + 4 ,  ]  )  + #   as.numeric( ttped4[ 2*ind02 + 4 ,  ]  )  +
#  
#-  as.numeric( ttped4[ 2*ind03 + 3 ,  ]  )  +
   as.numeric( ttped4[ 2*ind03 + 4 ,  ]  )  +
# # # # #   
#-              as.numeric( ttped4[ 2*ind04 + 3 ,  ]  )  +   #
# -             as.numeric( ttped4[ 2*ind04 + 4 ,  ]  )  +
# # # #  #   
#         as.numeric( ttped4[2*ind05 + 3,    ]  )  +  ######   
#        as.numeric( ttped4[ 2*ind05 + 4 ,  ]  )  +  ### <-----------
# # 
#-     as.numeric( ttped4[ 2*ind06 + 3 ,  ]  )  +
#-    as.numeric( ttped4[ 2*ind06 + 4 ,  ]  )  +
# #
#-      as.numeric( ttped4[ 2*ind07 + 3 ,  ]  ) +
#      as.numeric( ttped4[ 2*ind07 + 4 ,  ]  ) +
# # #   
# -     as.numeric( ttped4[ 2*ind08 + 3 ,  ]  )   +
#     as.numeric( ttped4[ 2*ind08 + 4 ,  ]  )   +
# # # 
#-       as.numeric( ttped4[ 2*ind09 + 3 ,  ]  )  + #     as.numeric( ttped4[ 2*ind09 + 4 ,  ]  )  +
#       as.numeric( ttped4[ 2*ind09 + 4 ,  ]  )  + #

#-           as.numeric( ttped4[ 2*ind10 + 3 ,  ]  )  +
#            as.numeric( ttped4[ 2*ind10 + 4 ,  ]  )  +
# #   
#  -  ( as.numeric( ttped4[ 2*ind11 + 3 ,  ]  ))  +
#    ( as.numeric( ttped4[ 2*ind11 + 4 ,  ]  ))  +
# # 
#-       ( as.numeric( ttped4[2*ind12 +  3,  ]  )   ) +   ###
#        as.numeric( ttped4[ 2*ind12 + 4 ,  ]  )  +
#       ( as.numeric( ttped4[2*ind13 +  3,  ]  )   ) +  ##   - as.numeric( ttped4[ 2*ind13 + 4 ,  ]  ) +
#       ( as.numeric( ttped4[2*ind13 + 4,  ]  )   ) +
# #    
#-              ( as.numeric( ttped4[2*ind14 + 3,  ]  )   ) +
#             ( as.numeric( ttped4[2*ind14 + 4,  ]  )   ) +
#-                ( as.numeric( ttped4[2*ind15 + 3,  ]  )   ) +
# -              ( as.numeric( ttped4[2*ind15 + 4,  ]  )   ) +
#  
#-           ( as.numeric( ttped4[2*ind16 + 3,  ]  )   ) +
#-           ( as.numeric( ttped4[2*ind16 + 4,  ]  )   ) +
#   
#    ( as.numeric( ttped4[2*ind17 + 3,  ]  )   ) +    # "Ust_Ishim"
#     ( as.numeric( ttped4[2*ind17 + 4,  ]  )   ) +
#  
#         ( as.numeric( ttped4[2*ind18 + 3,  ]  )   ) +  # "S_Ju_hoan_North-2"
#         ( as.numeric( ttped4[2*ind18 + 4,  ]  )   ) +
#   
#-    ( as.numeric( ttped4[2*ind19 + 3,  ]  )   ) +
 #    ( as.numeric( ttped4[2*ind19 + 4,  ]  )   ) +
#
#   ( as.numeric( ttped4[2*ind20 + 3,  ]  )   ) +
#    ( as.numeric( ttped4[2*ind20 + 4,  ]  )   ) +
# 
#-      ( as.numeric( ttped4[2*ind21 + 3,  ]  )   ) +
#-      ( as.numeric( ttped4[2*ind21 + 4,  ]  )   ) +
#-   ( as.numeric( ttped4[2*ind22 + 3,  ]  )   ) +
#-   ( as.numeric( ttped4[2*ind22 + 4,  ]  )   ) +
# 
#    ( as.numeric( ttped4[2*ind23 + 3,  ]  )   ) +
#     ( as.numeric( ttped4[2*ind23 + 4,  ]  )   ) +
#  
#       ( as.numeric( ttped4[2*ind24 + 3,  ]  )   ) +
#       ( as.numeric( ttped4[2*ind24 + 4,  ]  )   ) +
#   # 
#-       ( as.numeric( ttped4[2*ind25 + 3,  ]  )   ) +
#-       ( as.numeric( ttped4[2*ind25 + 4,  ]  )   ) +
0


gr_count = prime_count; scaled_polarization = gr_count
unique(scaled_polarization ) 

temp_u = abs(unique(scaled_polarization ))
max(temp_u )

scaled_polarization [ abs ( scaled_polarization ) !=    max(temp_u ) ] <- 0  ### Positive side only !!!! <----- !!
#  scaled_polarization [  ( scaled_polarization ) !=    - max(temp_u ) ] <- 0 
#      scaled_polarization [  abs ( scaled_polarization ) !=    max(temp_u ) ] <- 0
##    scaled_polarization [scaled_polarization != 0 ] <- -1

# for MINUS only:
#   scaled_polarization [ - ( scaled_polarization ) !=    max(temp_u ) ] <- 0

unique(scaled_polarization ) 
length( scaled_polarization )
length( scaled_polarization [scaled_polarization == 0 ] ) 
length( scaled_polarization [scaled_polarization != 0 ] ) 
length( scaled_polarization [scaled_polarization ==  max(temp_u ) ] ) 

Summ1 = length( scaled_polarization [scaled_polarization != 0 ] )

########################################### proportional dataset 10 % only
total_max_num =
  length( scaled_polarization [scaled_polarization != 0 ] )
total_max_num

as.integer(total_max_num /10)
nmax =  as.integer(total_max_num /10)

############################################ 


CHR
############ PCA
new_file_snps_count_All =    bim4 # %>% filter(V1 == CHR)
#new_file_snps_count_All$V7 = polarization
new_file_snps_count_All$V7 = scaled_polarization
# new_file_snps_count_All$V7 = dif_polarization
# new_file_snps_count_All$V7 = scaled_dif_polarization

## fpr CHR1 only
## new_file_snps_count_All  =     new_file_snps_count_All %>% filter(V1 == CHR) 
# new_file_snps_count_All  =     new_file_snps_count_All %>% filter(V1 == CHR)  %>% filter(V4 < 5000000)


######################
new_file_snps =  new_file_snps_count_All  ### <--all snips
new_file_snps[1,]





# new_file_snps

snp_list_report   = new_file_snps %>% filter( V7 != 0 )
#snp_list_report = snp_list_report$V2
snp_list_report


snp_list_report = snp_list_report[seq_len(nrow(snp_list_report) %/% 10) * 10, ]
# snp_list_report = snp_list_report[(1:4150)*10 , ]

# snp_list_report1 = snp_list_report
# snp_list_report = snp_list_report[(1:6000)*10 , ]
# snp_list_report = snp_list_report [snp_list_report$V1 == CHR,  ]

list_chr0 = snp_list_report$V2

list_chr1 =list_chr0
############# from file:
write.table(list_chr1,  file = paste0(      Direct_Path_hp , "/list_snips.txt"), col.names =  F, row.names = F, quote = F)

geno_file
