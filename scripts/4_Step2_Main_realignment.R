

#tped4_A <- read.table(paste0( Direct_Path_hp ,"/CHR_24_tmp.tped") )
#tfam4_A <- read.table(paste0( Direct_Path_hp ,"/CHR_24_tmp.tfam") )
ind02_m
# 
# tped4_fc <- read.table(paste0( Direct_Path_hp ,"/CHR_24_tmp_fc.tped") )
# tfam4_fc <- read.table(paste0( Direct_Path_hp ,"/CHR_24_tmp_fc.tfam") )


tped4_A [ (tped4_A) ==2]    <- -1
tped4_A$V1 [tped4_A$V1 == -1 ] <- 2

tped4_A[1:20, 1:20]

######################  Chimp re-alignement ############################################################### <---
# ind25 =  which (tfam4_A$V2 ==  "Chimp"  ) #  ind02_m =4
# ind02_m = ind25     #    ind02_m = ind20    ### Realignement individual !!!
tfam4_A$V2 [ind25]
tfam4_A$V2 [ind02_m]


prime_count = as.numeric( tped4_A[ ,2*ind02_m + 4   ]  )  ## To realign by Major alleles !!
# prime_count = as.numeric( tped4_A[ ,2*ind02_m + 3   ]  )  ## To realign by minor al !!
#  - as.numeric( ttped4_A[ 2*ind25 + 4 ,  ]  )



gr_count = prime_count   ### +   reverse_count
gr_count
scaled_polarization = gr_count
temp_u = abs(unique(scaled_polarization ))
max(temp_u )

scaled_polarization [  ( scaled_polarization ) !=    max(temp_u ) ] <- 0
scaled_polarization
#scaled_polarization [  abs ( scaled_polarization ) !=    max(temp_u ) ] <- 0
##    scaled_polarization [scaled_polarization != 0 ] <- -1

# for MINUS only:
#   scaled_polarization [ - ( scaled_polarization ) !=    max(temp_u ) ] <- 0

unique(scaled_polarization ) 
length( scaled_polarization )
length( scaled_polarization [scaled_polarization == 0 ] ) 
length( scaled_polarization [scaled_polarization != 0 ] ) 
scaled_polarization = scaled_polarization /(abs(max(temp_u) ))
scaled_polarization


# ## Do not flip the Chimp Positive variants !!!   Skip !!
# Clint_polarization = as.numeric( tped4_A[ ,2*ind25 + 4   ]  )
# for ( ind_2 in 1:length(gr_count)) {
#   if (Clint_polarization[ind_2] > 0 ) {
#     scaled_polarization [ind_2] = 0
#   }}
# ### end Skip ##


plus_variants = which ( scaled_polarization == 1  )
plus_variants  
## these variants will be shifted !!!!!!


# polarization = rep(0, ncol(ttped4_A))
# 
# for ( ind2 in 1:length(gr_count)) {
#   if (gr_count[ind2] != 0 ) {
#     polarization [ind2] = gr_count[ind2] / abs (gr_count[ind2] )
#   }}
# 
# polarization
# scaled_polarization = polarization * abs (gr_count )
# scaled_polarization 

unique(scaled_polarization )

length( scaled_polarization [scaled_polarization == 0 ] ) 
length( scaled_polarization [scaled_polarization != 0 ] ) 
length( scaled_polarization [scaled_polarization == 1 ] ) 
length( scaled_polarization [scaled_polarization == -1 ] ) 





# #################################
# tfam4_A$V2 [ind03]
# YRI_1 =  as.numeric( ttped4_A[ 2*ind03 + 3 ,  ] )
# 
# for ( ind_2 in 1:length(scaled_polarization)) {
#   if (scaled_polarization[ind_2] > 0 ) {
#     YRI_1 [ind_2] = YRI_1[ind_2] *  scaled_polarization [ind_2] *(-1)
#   }}
# YRI_1
# 
# unique(YRI_1 )
# 
# length( YRI_1 [YRI_1 == 0 ] ) 
# length( YRI_1 [YRI_1 != 0 ] ) 
# length( YRI_1 [YRI_1 == 1 ] ) 
# length( YRI_1 [YRI_1 == -1 ] ) 
# 
# 
# ind03

################ functions 

Denisova_transformation = function(ind03 ) {
  YRI_1 =  as.numeric( tped4_A[ , 2*ind03 + 3   ] )
  
  for ( ind_2 in plus_variants ) {
    if (scaled_polarization[ind_2] > 0 ) {
      YRI_1 [ind_2] = YRI_1[ind_2] *  scaled_polarization [ind_2] *(-1)
    }}
  return(YRI_1)
}
#Denisova_transformation(ind03)



Denisova_transformation_major = function(ind03 ) {
  YRI_1 =  as.numeric( tped4_A[ ,2*ind03 + 4   ] )
  
  for ( ind_2 in plus_variants ) {
    if (scaled_polarization[ind_2] > 0 ) {
      YRI_1 [ind_2] = YRI_1[ind_2] *  scaled_polarization [ind_2] *(-1)
    }}
  return(YRI_1)
}
#Denisova_transformation_major(ind03)




for ( ind_3 in 1:length(tfam4_A$V2)) {
  tped4_A[, 2*ind_3 + 3   ] =    Denisova_transformation(ind_3)
  #  print(tfam4_A$V2[ind_3])
}




for ( ind_3 in 1:length(tfam4_A$V2)) {
  tped4_A[ ,2*ind_3 + 4   ] =    Denisova_transformation_major(ind_3)
  #  print(tfam4_A$V2[ind_3])
}


################################## End  re-alignement

