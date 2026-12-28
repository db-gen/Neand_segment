
### Step 0 ##############

################################## End  re-alignement  ######################################################################


major_m = "_Major"

str(tped4_A)
#str(tped4_fc)
t =  ( tped4_A[, 5: ncol(tped4_A) ] )
#t_fc =  ( tped4_fc[, 5:ncol(tped4_fc) ] )

t[1:5, 1:10]

ncol(t) 
nrow(t) 

tped4_A[1:10, 1:10]
position = tped4_A[,4]

## Major al.
t =   t[   ,  c( 2*(1: nrow(tfam4_A)  ) )  ]
# t_fc =   t_fc[  , c(  2*(1: nrow(tfam4_fc)))    ]

##     Minor
#  t =   t[   ,  c( 2*(1: nrow(tfam4_A)   )-1 )    ]
#t_fc =   t_fc[  , c(  2*(1: nrow(tfam4_fc)) -1 )    ]

t = as.matrix(t)
t = as.data.frame(t)
#t_fc = as.data.frame(t_fc)
# row.names(t) =  paste0( myData$famInd, "_", myData$Y_ch) 
# colnames(t)=  paste0( myData$famInd, "_", myData$Y_ch) 
colnames(t)=  paste0( tfam4_A$V2 ) 

rownames(t)

colnames(t) 
##################



t = t(t)
#t_fc = t(t_fc)


t[1:10, 1:10]
#t_fc[1:10, 1:10]

nrow(t)
ncol(t)
# 

print("stop here !!!")

#########

t3 = t
#t3_fc = t_fc



t4 =     t3
#t4_fc = t3_fc
position4 = position



############## minor
t4

t5 = t4


ind02_m = which( rownames(t4) == "Chimp" )
ind05_m = which( rownames(t4) == "flo023.SG" )
# ind04_m = which( rownames(t4) == "RNI013.DG" )
ind04_m = which( rownames(t4) == "Ust_Ishim.DG" )
ind03_m = which( rownames(t4) == "Vindija33.19.DG" )
ind06_m = which( rownames(t4) == "Mota.SG" )
ind07_m = which( rownames(t4) == "baa001.SG" )
ind08_m = which( rownames(t4) == "I4438.SG" )
ind09_m = which( rownames(t4) == "HGDP00474" )
ind10_m = which( rownames(t4) == "HG03100" )
# ind09_m = which( rownames(t4) == "HGDP01036" )

Ref_0 =ind02_m
Ref_1 =ind03_m
Ref_2 = ind04_m
Ref_3 = ind05_m
Ref_4 = ind06_m
Ref_5 = ind07_m
Ref_6 = ind08_m
Ref_7 = ind09_m
Ref_8 = ind10_m

tfam4_A$V2 [Ref_0]
tfam4_A$V2 [Ref_1]
tfam4_A$V2 [Ref_2]

tfam4_A$V2 [Ref_3]
tfam4_A$V2 [Ref_4]
tfam4_A$V2 [Ref_5]
tfam4_A$V2 [Ref_6]
tfam4_A$V2 [Ref_7]
tfam4_A$V2 [Ref_8]









######################################################
############## final calculations and printing

################################## End  re-alignement  ######################################################################

major_m = "_Major"
#major_m = "_Minor"

str(tped4_A)
#str(tped4_fc)
t =  ( tped4_A[, 5: ncol(tped4_A) ] )
#t_fc =  ( tped4_fc[, 5:ncol(tped4_fc) ] )

t[1:5, 1:10]

ncol(t) 
nrow(t) 

tped4_A[1:10, 1:10]
position = tped4_A[,4]

## Major al.
t =   t[   ,  c( 2*(1: nrow(tfam4_A)  ) )  ]
# t_fc =   t_fc[  , c(  2*(1: nrow(tfam4_fc)))    ]

##     Minor
#  t =   t[   ,  c( 2*(1: nrow(tfam4_A)   )-1 )    ]
#t_fc =   t_fc[  , c(  2*(1: nrow(tfam4_fc)) -1 )    ]

t = as.matrix(t)
t = as.data.frame(t)
#t_fc = as.data.frame(t_fc)
# row.names(t) =  paste0( myData$famInd, "_", myData$Y_ch) 
# colnames(t)=  paste0( myData$famInd, "_", myData$Y_ch) 
colnames(t)=  paste0( tfam4_A$V2 ) 

rownames(t)

colnames(t) 
##################



t = t(t)
#t_fc = t(t_fc)


t[1:10, 1:10]
#t_fc[1:10, 1:10]

nrow(t)
ncol(t)
# 

print("stop here !!!")

#########

t3 = t
#t3_fc = t_fc



t4 =     t3
#t4_fc = t3_fc
position4 = position



############## minor
t4




############ Next  step
## Validate for Ref.1  and Ref.2 !!!!!

# ind02_m = which( rownames(t4) == "Chimp" )
# ind03_m = which( rownames(t4) == "Altai" )
# ind04_m = which( rownames(t4) == "S_Tuscan-2" )

#AHUR_2064
# ind04_m = which( rownames(t4) == "S_Greek-1" )
# #S_Tlingit-2
# ind04_m = which( rownames(t4) == "S_Tlingit-2" )
# ind04_m = which( rownames(t4) == "S_Relli-2" )
# ind04_m = which( rownames(t4) == "S_Tujia-1" )
# 
# ind04_m = which( rownames(t4) == "S_Punjabi-3" )
# ind04_m = which( rownames(t4) == "S_Kyrgyz-2" )
# ind04_m = which( rownames(t4) == "S_Jordanian-2" )
# # ind04_m = which( rownames(t4) == "S_BantuTswana-2" )
# #ind03_m = which( rownames(t4) == "RNI013" )
# #  ind03_m = which( rownames(t4) == "Denisova" )
# ind04_m = which( rownames(t4) == "RNI013" )
# ind04_m = which( rownames(t4) == "S_Bergamo-1" )
# ind04_m = which( rownames(t4) == "S_Mala-2" )
# ind04_m = which( rownames(t4) == "S_Palestinian-1" )
# ind04_m = which( rownames(t4) == "S_Mixtec-1" )
# ind04_m = which( rownames(t4) == "S_Eskimo_Sireniki-2" )
# ind05_m = which( rownames(t4) == "B_Mbuti-4" )
# ind05_m = which( rownames(t4) == "S_Czech-2" )
# ind05_m = which( rownames(t4) == "S_Yoruba-2" )
# ind06_m = which( rownames(t4) == "S_Bulgarian-1" )
# ind08_m = which( rownames(t4) == "Nea2.SG" )


#Ref_6 =  which( rownames(t4) == "S_Jordanian-3" ) 

Ref_0 =ind02_m
Ref_1 =ind03_m
Ref_2 = ind04_m
Ref_3 = ind05_m
Ref_4 = ind06_m
Ref_5 = ind07_m
Ref_6 = ind08_m

tfam4_A$V2 [Ref_0]
tfam4_A$V2 [Ref_1]
tfam4_A$V2 [Ref_2]

tfam4_A$V2 [Ref_3]
tfam4_A$V2 [Ref_4]
tfam4_A$V2 [Ref_5]
tfam4_A$V2 [Ref_6]
tfam4_A$V2 [Ref_7]
tfam4_A$V2 [Ref_8]

my_title = paste( 
  tfam4_A$V2 [Ref_0],
  tfam4_A$V2 [Ref_1],
  tfam4_A$V2 [Ref_2],
  tfam4_A$V2 [Ref_3],
  tfam4_A$V2 [Ref_4],
  tfam4_A$V2 [Ref_5],
  tfam4_A$V2 [Ref_6],
  tfam4_A$V2 [Ref_7],
  tfam4_A$V2 [Ref_8]
)


###############
Chimp_score = function(individual) {
  test_ind = 
    which( rownames(t4) == individual ) 
  
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] +  t4 [Ref_3 , ] +  t4 [Ref_4 , ] +  t4 [Ref_5 , ] + t4 [Ref_6 , ]  + t4 [Ref_7 , ] +  t4 [Ref_8 , ] +  t4 [test_ind , ] )   ) 
  Shared =   length( Denisova_score1 [Denisova_score1 == 10 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] +  t4 [Ref_3 , ]  +  t4 [Ref_4 , ] +  t4 [Ref_5 , ] + t4 [Ref_6 , ] + t4 [Ref_7 , ] +  t4 [Ref_8 , ] -  t4 [test_ind , ]  )   ) 
  Non_Shared =   length( Denisova_score1 [Denisova_score1 == 10 ] )
  
  print (" Root_0  to MRCA_1_2" )
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] -  t4 [Ref_3 , ]   -  t4 [test_ind , ]  )   ) 
  African =   length( Denisova_score1 [Denisova_score1 == 5 ] )
  
  print (" Root_0  to MRCA_1_2" )
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] -  t4 [Ref_3 , ]   +  t4 [test_ind , ]  )   ) 
  Non_African =   length( Denisova_score1 [Denisova_score1 == 5 ] )
  
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] +  t4 [Ref_3 , ]   - t4 [Ref_4 , ]  -  t4 [test_ind , ]  )   ) 
  Asian_4 =   length( Denisova_score1 [Denisova_score1 == 6 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] +  t4 [Ref_3 , ]  - t4 [Ref_4 , ]  +  t4 [test_ind , ]  )   ) 
  Non_Asian_4 =   length( Denisova_score1 [Denisova_score1 == 6 ] )
  
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]   - t4 [Ref_5 , ]  -  t4 [test_ind , ]  )   ) 
  Comp_5 =   length( Denisova_score1 [Denisova_score1 == 7 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  - t4 [Ref_5 , ]  +  t4 [test_ind , ]  )   ) 
  Non_Comp_5 =   length( Denisova_score1 [Denisova_score1 == 7 ] )
  
  
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  + t4 [Ref_5 , ]   - t4 [Ref_6 , ]  -  t4 [test_ind , ]  )   ) 
  Comp_6 =   length( Denisova_score1 [Denisova_score1 == 8 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ]  + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  + t4 [Ref_5 , ]  - t4 [Ref_6 , ]  +  t4 [test_ind , ]  )   ) 
  Non_Comp_6 =   length( Denisova_score1 [Denisova_score1 == 8 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  + t4 [Ref_5 , ]   + t4 [Ref_6 , ]  - t4 [Ref_7 , ]  -  t4 [test_ind , ]  )   ) 
  Comp_7 =   length( Denisova_score1 [Denisova_score1 == 9 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ]  + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  + t4 [Ref_5 , ]  + t4 [Ref_6 , ]  - t4 [Ref_7 , ]  +  t4 [test_ind , ]  )   ) 
  Non_Comp_7 =   length( Denisova_score1 [Denisova_score1 == 9 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  + t4 [Ref_5 , ]   + t4 [Ref_6 , ]  + t4 [Ref_7 , ]  - t4 [Ref_8 , ]  -  t4 [test_ind , ]  )   ) 
  Comp_8 =   length( Denisova_score1 [Denisova_score1 == 10 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ]  + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  + t4 [Ref_5 , ]  + t4 [Ref_6 , ]  + t4 [Ref_7 , ]  - t4 [Ref_8 , ]  +  t4 [test_ind , ]  )   ) 
  Non_Comp_8 =   length( Denisova_score1 [Denisova_score1 == 10 ] )
  
  
  
  
  print (" Root_0  to MRCA_1_2" )
  Denisova_score1 =  ( abs (   t4 [Ref_0 , ]  - t4 [Ref_1 , ]  -  t4 [Ref_2 , ]  -  t4 [test_ind , ]  )   )
  MRCA =   length( Denisova_score1 [Denisova_score1 == 4 ] )
  
  
  print (" Root_0  to MRCA_1_2" )
  Denisova_score1 =  ( abs (   t4 [Ref_0 , ]  - t4 [Ref_1 , ]  -  t4 [Ref_2 , ]  +  t4 [test_ind , ]  )   )
  Non_MRCA =   length( Denisova_score1 [Denisova_score1 == 4 ] )
  
  
  
  print (" Root_0 + MRCA_1_2 vs Ref_2  + test_ind ")
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  -  t4 [Ref_2 , ] -  t4 [test_ind , ] )   )
  Ref2 =   length( Denisova_score1 [Denisova_score1 == 4 ] )
  
  
  
  print (" Root_0 + MRCA_1_2 vs Ref_2  + test_ind ")
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  -  t4 [Ref_2 , ] +  t4 [test_ind , ] )   )
  Non_Ref2 =   length( Denisova_score1 [Denisova_score1 == 4 ] )
  
  
  
  
  print (" Root_0 + MRCA_1_2 vs Ref_1  + test_ind ")
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  - t4 [Ref_1 , ]  +  t4 [Ref_2 , ]  -  t4 [test_ind , ] )   )
  Ref1 =   length( Denisova_score1 [Denisova_score1 == 4 ] )
  
  print (" Root_0 + MRCA_1_2 vs Ref_1  + test_ind ")
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  - t4 [Ref_1 , ]  +  t4 [Ref_2 , ]  +  t4 [test_ind , ] )   )
  Non_Ref1 =   length( Denisova_score1 [Denisova_score1 == 4 ] )
  
  
  
  print (" Root_0 + MRCA_1_2 vs Ref_1  + test_ind ")
  Denisova_score1 =  (abs(    t4 [Ref_1 , ]  -  t4 [Ref_2 , ]  -  t4 [test_ind , ] )   )
  Ref1_2_t =   length( Denisova_score1 [Denisova_score1 == 3 ] )
  
  print (" Root_0 + MRCA_1_2 vs Ref_1  + test_ind ")
  Denisova_score1 =  (abs(   - t4 [Ref_1 , ]  +  t4 [Ref_2 , ]  -  t4 [test_ind , ] )   )
  Ref2_1_t =   length( Denisova_score1 [Denisova_score1 == 3 ] )
  
  
  return((c(individual,Shared , Non_Shared,  African , Non_African, Asian_4, Non_Asian_4, Comp_5, Non_Comp_5,Comp_6, Non_Comp_6, Comp_7, Non_Comp_7,Comp_8, Non_Comp_8, MRCA, Non_MRCA,  Ref2 , Non_Ref2,    Ref1, Non_Ref1 , Ref1_2_t , Ref2_1_t )))  
}

Chimp_score ("Nea2.SG")
#iceman
Chimp_score ("iceman")




results_D = NULL
for (ind in tfam4_A$V2){  
  #  print( Denisova_score(ind) ) 
  results_D = rbind( results_D,Chimp_score (ind) )
}
# results_D
results_D = as.data.frame(results_D)
# results_D %>% arrange(- as.numeric(V2) ) 

results_D



# results_D=
# results_D %>% arrange(- percent ) 

results_D$V2 = as.numeric(results_D$V2)
results_D$V3 = as.numeric(results_D$V3)
results_D$V4 = as.numeric(results_D$V4)
results_D$V5 = as.numeric(results_D$V5)
results_D$V6 = as.numeric(results_D$V6)
results_D$V7 = as.numeric(results_D$V7)
results_D$V8 = as.numeric(results_D$V8)
results_D$V9 = as.numeric(results_D$V9)
results_D$V10 = as.numeric(results_D$V10)
results_D$V11 = as.numeric(results_D$V11)
results_D$V12 = as.numeric(results_D$V12)
results_D$V13 = as.numeric(results_D$V13)
results_D$V14 = as.numeric(results_D$V14)
results_D$V15 = as.numeric(results_D$V15)
results_D$V16 = as.numeric(results_D$V16)
results_D$V17 = as.numeric(results_D$V17)
results_D$V18 = as.numeric(results_D$V18)
results_D$V19 = as.numeric(results_D$V19)
results_D$V20 = as.numeric(results_D$V20)
results_D$V21 = as.numeric(results_D$V21)
results_D$V22 = as.numeric(results_D$V22)
results_D$V23 = as.numeric(results_D$V23)

colnames( results_D) = c("individuals","Shared" , "Non_Shared", "African", "Non_African", "Asian", "Non_Asian" , "Comp_5", "Non_Comp_5", "Comp_6", "Non_Comp_6", "Comp_7", "Non_Comp_7", "Comp_8", "Non_Comp_8" ,"MRCA", "Non_MRCA", "Ref2" , "Non_Ref2",    "Ref1", "Non_Ref1" , "Ref1_2_t" , "Ref2_1_t" )
###############################################################


results_D$total = results_D$Shared + results_D$Non_Shared +
  + results_D$African +   results_D$Non_African +
  + results_D$MRCA +   results_D$Non_MRCA +
  + results_D$Asian +   results_D$Non_Asian +
  + results_D$Comp_5 +   results_D$Non_Comp_5 +
  + results_D$Comp_6 +   results_D$Non_Comp_6 +
  + results_D$Comp_7 +   results_D$Non_Comp_7 +
  + results_D$Comp_8 +   results_D$Non_Comp_8 +
  results_D$Ref2 +   results_D$Non_Ref2 +
  + results_D$Ref1 + results_D$Non_Ref1 + 1 

results_D$total
ncol(t4)


results_D
results_D$individuals
results_D$famID = tfam4_A$V1

results_D1= results_D

# Basal_ratio = 1: length(rownames(results_D))
# 
# Non_Ref2 = results_D$Non_Ref2
# Ref1 = results_D$Non_Ref1
# Basal_ratio = Ref1
#Basal_ratio = Non_Ref2
  Basal_ratio =  results_D$Ref2 -  results_D$Ref1 
#     Basal_ratio =  results_D$Ref2 +  results_D$Non_Ref1 

# fig <- plot_ly(results_D, x = reorder(results_D$individuals, Basal_ratio )   , type = 'bar'  ,  y = rep(0, length(Basal_ratio )  ) , name = ' ', text = results_D$famID)
# 
# fig <- fig %>% add_trace(y = ~Shared, name = 'Shared')
# fig <- fig %>% add_trace(y = ~Non_Shared, name = 'Non_Shared')
# 
# fig <- fig %>% add_trace(y = ~African, name = 'African')
# fig <- fig %>% add_trace(y = ~Non_African, name = 'Non_African')
# 
# fig <- fig %>% add_trace(y = ~Asian, name = 'Asian')
# fig <- fig %>% add_trace(y = ~Non_Asian, name = 'Non_Asian')
# 
# fig <- fig %>% add_trace(y = ~Comp_5, name = 'Comp_5')
# fig <- fig %>% add_trace(y = ~Non_Comp_5, name = 'Non_Comp_5')
# 
# fig <- fig %>% add_trace(y = ~Comp_6, name = 'Comp_6')
# fig <- fig %>% add_trace(y = ~Non_Comp_6, name = 'Non_Comp_6')
# 
# fig <- fig %>% add_trace(y = ~Comp_7, name = 'Comp_7')
# fig <- fig %>% add_trace(y = ~Non_Comp_7, name = 'Non_Comp_7')
# 
# fig <- fig %>% add_trace(y = ~Comp_8, name = 'Comp_8')
# fig <- fig %>% add_trace(y = ~Non_Comp_8, name = 'Non_Comp_8')
# 
# fig <- fig %>% add_trace(y = ~MRCA, name = 'MRCA')
# fig <- fig %>% add_trace(y = ~Non_MRCA, name = 'Non_MRCA')
# 
# # fig <- fig %>% add_trace(y = ~MRCA1, name = 'MRCA1')
# # fig <- fig %>% add_trace(y = ~Non_MRCA1, name = 'Non_MRCA1')
# # fig <- fig %>% add_trace(y = ~MRCA2, name = ' MRCA2')
# # fig <- fig %>% add_trace(y = ~Non_MRCA2, name = 'Non_MRCA2')
# fig <- fig %>% add_trace(y = ~Ref2, name = ' Ref2')
# fig <- fig %>% add_trace(y = ~Non_Ref2, name = ' Non_Ref2')
# 
# fig <- fig %>% add_trace(y = ~Ref1, name = 'Ref1')
# fig <- fig %>% add_trace(y = ~Non_Ref1, name = 'Non_Ref1')
# 
# fig <- fig %>% layout(title = my_title, plot_bgcolor='#e5ecf6')
# fig <- fig %>% layout(yaxis = list(title = 'Count'), barmode = 'stack'   )
# #  fig
# 
# fig2N = fig
# fig2N
# #   
# 
# 



# Ref1A = results_D$Ref1A


fig <- plot_ly(results_D, x = reorder(results_D$individuals, Basal_ratio)   , type = 'bar'  ,  y = rep(0, length(Basal_ratio )  ) ,
               colors =  "Set1"  , color =  "1" ,
               name = ' ' , text = results_D$famID)

fig <- fig %>% add_trace(y = ~Ref2, name = ' Ref2'  , color =  "1")
fig <- fig %>% add_trace(y = ~Non_Ref2, name = ' Non_Ref2'  , color =  "2")

fig <- fig %>% add_trace(y = ~African, name = 'African' , color =  "7" )
fig <- fig %>% add_trace(y = ~Non_African, name = 'Non_African' , color =  "8")

fig <- fig %>% add_trace(y = ~Asian, name = 'Asian', color =  "5")
fig <- fig %>% add_trace(y = ~Non_Asian, name = 'Non_Asian', color =  "6" )

fig <- fig %>% add_trace(y = ~Comp_5, name = 'Comp_5'  , color =  "1" )
fig <- fig %>% add_trace(y = ~Non_Comp_5, name = 'Non_Comp_5' , color =  "2")

fig <- fig %>% add_trace(y = ~Comp_6, name = 'Comp_6'  , color =  "7" )
fig <- fig %>% add_trace(y = ~Non_Comp_6, name = 'Non_Comp_6' , color =  "8")

fig <- fig %>% add_trace(y = ~Comp_7, name = 'Comp_7'  , color =  "1" )
fig <- fig %>% add_trace(y = ~Non_Comp_7, name = 'Non_Comp_7' , color =  "2")

fig <- fig %>% add_trace(y = ~Comp_8, name = 'Comp_8'  , color =  "5" )
fig <- fig %>% add_trace(y = ~Non_Comp_8, name = 'Non_Comp_8' , color =  "6")


fig <- fig %>% add_trace(y = ~Shared, name = ' Shared'  , color =  "3")
fig <- fig %>% add_trace(y = ~Non_Shared, name = ' Non_Shared' , color =  "4" )

fig <- fig %>% add_trace(y = ~MRCA, name = ' MRCA'  , color =  "5" )
fig <- fig %>% add_trace(y = ~Non_MRCA, name = 'Non_MRCA'  , color =  "6")

fig <- fig %>% add_trace(y = ~Ref1, name = 'Ref1'  , color =  "7")
fig <- fig %>% add_trace(y = ~Non_Ref1, name = 'Non_Ref1'  , color =  "8")

fig <- fig %>% layout(title = my_title, plot_bgcolor='#e5ecf6')
fig <- fig %>% layout(yaxis = list(title = 'Count'), barmode = 'stack'   )
#  fig

fig2N = fig
fig2N

#   

#   
############################### Plot
filename =  paste0(  "Chimp_Score_",CHR, major_m , "_numbers.html" )
filename
htmlwidgets::saveWidget(as_widget(fig2N), filename )

# this function will save the file in the main working directory, we need to move the file !
# #####################################################

filename
#  plot_25_save(filename1.html)
 new_mapfilename =  paste0( Path_hp, "/html/PDF/Chimp_8_Comp_Score_CHR_",CHR, major_m , "_numbers.html")
# new_mapfilename

# new_mapfilename = paste0( Path_hp, "/html/PDF/Chr_",CHR,"_map_zone_", n_ind +1  ,  major_m, "_upper_snp_", upper_snp , ".html")
new_mapfilename

file.copy(  filename , new_mapfilename )
file.remove(filename)


















################################## End  re-alignement  ######################################################################

#major_m = "_Major"
major_m = "_Minor"

str(tped4_A)
#str(tped4_fc)
t =  ( tped4_A[, 5: ncol(tped4_A) ] )
#t_fc =  ( tped4_fc[, 5:ncol(tped4_fc) ] )

t[1:5, 1:10]

ncol(t) 
nrow(t) 

tped4_A[1:10, 1:10]
position = tped4_A[,4]

## Major al.
#t =   t[   ,  c( 2*(1: nrow(tfam4_A)  ) )  ]
# t_fc =   t_fc[  , c(  2*(1: nrow(tfam4_fc)))    ]

##     Minor
t =   t[   ,  c( 2*(1: nrow(tfam4_A)   )-1 )    ]
#t_fc =   t_fc[  , c(  2*(1: nrow(tfam4_fc)) -1 )    ]

t = as.matrix(t)
t = as.data.frame(t)
#t_fc = as.data.frame(t_fc)
# row.names(t) =  paste0( myData$famInd, "_", myData$Y_ch) 
# colnames(t)=  paste0( myData$famInd, "_", myData$Y_ch) 
colnames(t)=  paste0( tfam4_A$V2 ) 

rownames(t)

colnames(t) 
##################



t = t(t)
#t_fc = t(t_fc)


t[1:10, 1:10]
#t_fc[1:10, 1:10]

nrow(t)
ncol(t)
# 

print("stop here !!!")

#########

t3 = t
#t3_fc = t_fc



t4 =     t3
#t4_fc = t3_fc
position4 = position



############## minor
t4




############ Next  step
## Validate for Ref.1  and Ref.2 !!!!!

# ind02_m = which( rownames(t4) == "Chimp" ) 
# ind03_m = which( rownames(t4) == "Altai" ) 
# ind04_m = which( rownames(t4) == "S_Tuscan-2" ) 
# 
# #AHUR_2064
# ind04_m = which( rownames(t4) == "S_Greek-1" ) 
# #S_Tlingit-2
# ind04_m = which( rownames(t4) == "S_Tlingit-2" ) 
# ind04_m = which( rownames(t4) == "S_Relli-2" ) 
# ind04_m = which( rownames(t4) == "S_Tujia-1" ) 
# 
# ind04_m = which( rownames(t4) == "S_Punjabi-3" ) 
# ind04_m = which( rownames(t4) == "S_Kyrgyz-2" ) 
# ind04_m = which( rownames(t4) == "S_Jordanian-2" ) 
# # ind04_m = which( rownames(t4) == "S_BantuTswana-2" )
# #ind03_m = which( rownames(t4) == "RNI013" ) 
# #  ind03_m = which( rownames(t4) == "Denisova" ) 
# ind04_m = which( rownames(t4) == "RNI013" ) 
# ind04_m = which( rownames(t4) == "S_Bergamo-1" ) 
# ind04_m = which( rownames(t4) == "S_Mala-2" ) 
# ind04_m = which( rownames(t4) == "S_Palestinian-1" ) 

# ind04_m = which( rownames(t4) == "S_Mixtec-1" ) 
# ind04_m = which( rownames(t4) == "S_Eskimo_Sireniki-2" ) 
# ind05_m = which( rownames(t4) == "B_Mbuti-4" )
# ind05_m = which( rownames(t4) == "S_Czech-2" )
# ind05_m = which( rownames(t4) == "S_Yoruba-2" )
# ind06_m = which( rownames(t4) == "S_Bulgarian-1" )


#Ref_6 =  which( rownames(t4) == "S_Jordanian-3" ) 

Ref_0 =ind02_m
Ref_1 =ind03_m
Ref_2 = ind04_m
Ref_3 = ind05_m
Ref_4 = ind06_m

tfam4_A$V2 [Ref_0]
tfam4_A$V2 [Ref_1]
tfam4_A$V2 [Ref_2]

tfam4_A$V2 [Ref_3]
tfam4_A$V2 [Ref_4]
tfam4_A$V2 [Ref_5]
tfam4_A$V2 [Ref_6]
tfam4_A$V2 [Ref_7]
tfam4_A$V2 [Ref_8]

my_title = paste( 
  tfam4_A$V2 [Ref_0],
  tfam4_A$V2 [Ref_1],
  tfam4_A$V2 [Ref_2],
  tfam4_A$V2 [Ref_3],
  tfam4_A$V2 [Ref_4],
  tfam4_A$V2 [Ref_5],
  tfam4_A$V2 [Ref_6],
  tfam4_A$V2 [Ref_7],
  tfam4_A$V2 [Ref_8]
)


###############
Chimp_score = function(individual) {
  test_ind = 
    which( rownames(t4) == individual ) 
  
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] +  t4 [Ref_3 , ] +  t4 [Ref_4 , ] +  t4 [Ref_5 , ] + t4 [Ref_6 , ]  + t4 [Ref_7 , ] +  t4 [Ref_8 , ] +  t4 [test_ind , ] )   ) 
  Shared =   length( Denisova_score1 [Denisova_score1 == 10 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] +  t4 [Ref_3 , ]  +  t4 [Ref_4 , ] +  t4 [Ref_5 , ] + t4 [Ref_6 , ] + t4 [Ref_7 , ] +  t4 [Ref_8 , ] -  t4 [test_ind , ]  )   ) 
  Non_Shared =   length( Denisova_score1 [Denisova_score1 == 10 ] )
  
  print (" Root_0  to MRCA_1_2" )
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] -  t4 [Ref_3 , ]   -  t4 [test_ind , ]  )   ) 
  African =   length( Denisova_score1 [Denisova_score1 == 5 ] )
  
  print (" Root_0  to MRCA_1_2" )
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] -  t4 [Ref_3 , ]   +  t4 [test_ind , ]  )   ) 
  Non_African =   length( Denisova_score1 [Denisova_score1 == 5 ] )
  
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] +  t4 [Ref_3 , ]   - t4 [Ref_4 , ]  -  t4 [test_ind , ]  )   ) 
  Asian_4 =   length( Denisova_score1 [Denisova_score1 == 6 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] +  t4 [Ref_3 , ]  - t4 [Ref_4 , ]  +  t4 [test_ind , ]  )   ) 
  Non_Asian_4 =   length( Denisova_score1 [Denisova_score1 == 6 ] )
  
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]   - t4 [Ref_5 , ]  -  t4 [test_ind , ]  )   ) 
  Comp_5 =   length( Denisova_score1 [Denisova_score1 == 7 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  - t4 [Ref_5 , ]  +  t4 [test_ind , ]  )   ) 
  Non_Comp_5 =   length( Denisova_score1 [Denisova_score1 == 7 ] )
  
  
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  + t4 [Ref_5 , ]   - t4 [Ref_6 , ]  -  t4 [test_ind , ]  )   ) 
  Comp_6 =   length( Denisova_score1 [Denisova_score1 == 8 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ]  + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  + t4 [Ref_5 , ]  - t4 [Ref_6 , ]  +  t4 [test_ind , ]  )   ) 
  Non_Comp_6 =   length( Denisova_score1 [Denisova_score1 == 8 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  + t4 [Ref_5 , ]   + t4 [Ref_6 , ]  - t4 [Ref_7 , ]  -  t4 [test_ind , ]  )   ) 
  Comp_7 =   length( Denisova_score1 [Denisova_score1 == 9 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ]  + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  + t4 [Ref_5 , ]  + t4 [Ref_6 , ]  - t4 [Ref_7 , ]  +  t4 [test_ind , ]  )   ) 
  Non_Comp_7 =   length( Denisova_score1 [Denisova_score1 == 9 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ] + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  + t4 [Ref_5 , ]   + t4 [Ref_6 , ]  + t4 [Ref_7 , ]  - t4 [Ref_8 , ]  -  t4 [test_ind , ]  )   ) 
  Comp_8 =   length( Denisova_score1 [Denisova_score1 == 10 ] )
  
  
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  +  t4 [Ref_2 , ]  + t4 [Ref_3 , ]  +  t4 [Ref_4 , ]  + t4 [Ref_5 , ]  + t4 [Ref_6 , ]  + t4 [Ref_7 , ]  - t4 [Ref_8 , ]  +  t4 [test_ind , ]  )   ) 
  Non_Comp_8 =   length( Denisova_score1 [Denisova_score1 == 10 ] )
  
  
  
  
  print (" Root_0  to MRCA_1_2" )
  Denisova_score1 =  ( abs (   t4 [Ref_0 , ]  - t4 [Ref_1 , ]  -  t4 [Ref_2 , ]  -  t4 [test_ind , ]  )   )
  MRCA =   length( Denisova_score1 [Denisova_score1 == 4 ] )
  
  
  print (" Root_0  to MRCA_1_2" )
  Denisova_score1 =  ( abs (   t4 [Ref_0 , ]  - t4 [Ref_1 , ]  -  t4 [Ref_2 , ]  +  t4 [test_ind , ]  )   )
  Non_MRCA =   length( Denisova_score1 [Denisova_score1 == 4 ] )
  
  
  
  print (" Root_0 + MRCA_1_2 vs Ref_2  + test_ind ")
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  -  t4 [Ref_2 , ] -  t4 [test_ind , ] )   )
  Ref2 =   length( Denisova_score1 [Denisova_score1 == 4 ] )
  
  
  
  print (" Root_0 + MRCA_1_2 vs Ref_2  + test_ind ")
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  + t4 [Ref_1 , ]  -  t4 [Ref_2 , ] +  t4 [test_ind , ] )   )
  Non_Ref2 =   length( Denisova_score1 [Denisova_score1 == 4 ] )
  
  
  
  
  print (" Root_0 + MRCA_1_2 vs Ref_1  + test_ind ")
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  - t4 [Ref_1 , ]  +  t4 [Ref_2 , ]  -  t4 [test_ind , ] )   )
  Ref1 =   length( Denisova_score1 [Denisova_score1 == 4 ] )
  
  print (" Root_0 + MRCA_1_2 vs Ref_1  + test_ind ")
  Denisova_score1 =  (abs(   t4 [Ref_0 , ]  - t4 [Ref_1 , ]  +  t4 [Ref_2 , ]  +  t4 [test_ind , ] )   )
  Non_Ref1 =   length( Denisova_score1 [Denisova_score1 == 4 ] )
  
  
  
  print (" Root_0 + MRCA_1_2 vs Ref_1  + test_ind ")
  Denisova_score1 =  (abs(    t4 [Ref_1 , ]  -  t4 [Ref_2 , ]  -  t4 [test_ind , ] )   )
  Ref1_2_t =   length( Denisova_score1 [Denisova_score1 == 3 ] )
  
  print (" Root_0 + MRCA_1_2 vs Ref_1  + test_ind ")
  Denisova_score1 =  (abs(   - t4 [Ref_1 , ]  +  t4 [Ref_2 , ]  -  t4 [test_ind , ] )   )
  Ref2_1_t =   length( Denisova_score1 [Denisova_score1 == 3 ] )
  
  
  return((c(individual,Shared , Non_Shared,  African , Non_African, Asian_4, Non_Asian_4, Comp_5, Non_Comp_5,Comp_6, Non_Comp_6, Comp_7, Non_Comp_7,Comp_8, Non_Comp_8, MRCA, Non_MRCA,  Ref2 , Non_Ref2,    Ref1, Non_Ref1 , Ref1_2_t , Ref2_1_t )))  
}

Chimp_score ("Altai")
#iceman
Chimp_score ("iceman")




results_D = NULL
for (ind in tfam4_A$V2){  
  #  print( Denisova_score(ind) ) 
  results_D = rbind( results_D,Chimp_score (ind) )
}
# results_D
results_D = as.data.frame(results_D)
# results_D %>% arrange(- as.numeric(V2) ) 

results_D



# results_D=
# results_D %>% arrange(- percent ) 

results_D$V2 = as.numeric(results_D$V2)
results_D$V3 = as.numeric(results_D$V3)
results_D$V4 = as.numeric(results_D$V4)
results_D$V5 = as.numeric(results_D$V5)
results_D$V6 = as.numeric(results_D$V6)
results_D$V7 = as.numeric(results_D$V7)
results_D$V8 = as.numeric(results_D$V8)
results_D$V9 = as.numeric(results_D$V9)
results_D$V10 = as.numeric(results_D$V10)
results_D$V11 = as.numeric(results_D$V11)
results_D$V12 = as.numeric(results_D$V12)
results_D$V13 = as.numeric(results_D$V13)
results_D$V14 = as.numeric(results_D$V14)
results_D$V15 = as.numeric(results_D$V15)
results_D$V16 = as.numeric(results_D$V16)
results_D$V17 = as.numeric(results_D$V17)
results_D$V18 = as.numeric(results_D$V18)
results_D$V19 = as.numeric(results_D$V19)
results_D$V20 = as.numeric(results_D$V20)
results_D$V21 = as.numeric(results_D$V21)
results_D$V22 = as.numeric(results_D$V22)
results_D$V23 = as.numeric(results_D$V23)

colnames( results_D) = c("individuals","Shared" , "Non_Shared", "African", "Non_African", "Asian", "Non_Asian" , "Comp_5", "Non_Comp_5", "Comp_6", "Non_Comp_6", "Comp_7", "Non_Comp_7", "Comp_8", "Non_Comp_8" ,"MRCA", "Non_MRCA", "Ref2" , "Non_Ref2",    "Ref1", "Non_Ref1" , "Ref1_2_t" , "Ref2_1_t" )
###############################################################


results_D$total = results_D$Shared + results_D$Non_Shared +
  + results_D$African +   results_D$Non_African +
  + results_D$MRCA +   results_D$Non_MRCA +
  + results_D$Asian +   results_D$Non_Asian +
  + results_D$Comp_5 +   results_D$Non_Comp_5 +
  + results_D$Comp_6 +   results_D$Non_Comp_6 +
  + results_D$Comp_7 +   results_D$Non_Comp_7 +
  + results_D$Comp_8 +   results_D$Non_Comp_8 +
  results_D$Ref2 +   results_D$Non_Ref2 +
  + results_D$Ref1 + results_D$Non_Ref1 + 1 

results_D$total
ncol(t4)


results_D
results_D$individuals
results_D$famID = tfam4_A$V1

# Basal_ratio = 1: length(rownames(results_D))
# 
# Non_Ref2 = results_D$Non_Ref2
# Ref1 = results_D$Non_Ref1
# Basal_ratio = Ref1
#Basal_ratio = Non_Ref2
 Basal_ratio =  results_D$Ref2 -  results_D$Ref1 

# 
# fig <- plot_ly(results_D, x = reorder(results_D$individuals, Basal_ratio )   , type = 'bar'  ,  y = rep(0, length(Basal_ratio )  ) , name = ' ', text = results_D$famID )
# 
# fig <- fig %>% add_trace(y = ~Shared, name = 'Shared')
# fig <- fig %>% add_trace(y = ~Non_Shared, name = 'Non_Shared')
# 
# fig <- fig %>% add_trace(y = ~African, name = 'African')
# fig <- fig %>% add_trace(y = ~Non_African, name = 'Non_African')
# 
# fig <- fig %>% add_trace(y = ~Asian, name = 'Asian')
# fig <- fig %>% add_trace(y = ~Non_Asian, name = 'Non_Asian')
# 
# fig <- fig %>% add_trace(y = ~Comp_5, name = 'Comp_5')
# fig <- fig %>% add_trace(y = ~Non_Comp_5, name = 'Non_Comp_5')
# 
# fig <- fig %>% add_trace(y = ~Comp_6, name = 'Comp_6')
# fig <- fig %>% add_trace(y = ~Non_Comp_6, name = 'Non_Comp_6')
# 
# fig <- fig %>% add_trace(y = ~Comp_7, name = 'Comp_7')
# fig <- fig %>% add_trace(y = ~Non_Comp_7, name = 'Non_Comp_7')
# 
# fig <- fig %>% add_trace(y = ~Comp_8, name = 'Comp_8')
# fig <- fig %>% add_trace(y = ~Non_Comp_8, name = 'Non_Comp_8')
# 
# fig <- fig %>% add_trace(y = ~MRCA, name = 'MRCA')
# fig <- fig %>% add_trace(y = ~Non_MRCA, name = 'Non_MRCA')
# 
# # fig <- fig %>% add_trace(y = ~MRCA1, name = 'MRCA1')
# # fig <- fig %>% add_trace(y = ~Non_MRCA1, name = 'Non_MRCA1')
# # fig <- fig %>% add_trace(y = ~MRCA2, name = ' MRCA2')
# # fig <- fig %>% add_trace(y = ~Non_MRCA2, name = 'Non_MRCA2')
# fig <- fig %>% add_trace(y = ~Ref2, name = ' Ref2')
# fig <- fig %>% add_trace(y = ~Non_Ref2, name = ' Non_Ref2')
# 
# fig <- fig %>% add_trace(y = ~Ref1, name = 'Ref1')
# fig <- fig %>% add_trace(y = ~Non_Ref1, name = 'Non_Ref1')
# 
# fig <- fig %>% layout(title = my_title, plot_bgcolor='#e5ecf6')
# fig <- fig %>% layout(yaxis = list(title = 'Count'), barmode = 'stack'   )
# #  fig
# 
# fig2N = fig
# fig2N
# #   





# Ref1A = results_D$Ref1A


fig <- plot_ly(results_D, x = reorder(results_D$individuals, Basal_ratio)   , type = 'bar'  ,  y = rep(0, length(Basal_ratio )  ) ,
               colors =  "Set1"  , color =  "1" ,
               name = ' ' , text = results_D$famID)

fig <- fig %>% add_trace(y = ~Ref2, name = ' Ref2'  , color =  "1")
fig <- fig %>% add_trace(y = ~Non_Ref2, name = ' Non_Ref2'  , color =  "2")

fig <- fig %>% add_trace(y = ~African, name = 'African' , color =  "7" )
fig <- fig %>% add_trace(y = ~Non_African, name = 'Non_African' , color =  "8")

fig <- fig %>% add_trace(y = ~Asian, name = 'Asian', color =  "5")
fig <- fig %>% add_trace(y = ~Non_Asian, name = 'Non_Asian', color =  "6" )

fig <- fig %>% add_trace(y = ~Comp_5, name = 'Comp_5'  , color =  "1" )
fig <- fig %>% add_trace(y = ~Non_Comp_5, name = 'Non_Comp_5' , color =  "2")

fig <- fig %>% add_trace(y = ~Comp_6, name = 'Comp_6'  , color =  "7" )
fig <- fig %>% add_trace(y = ~Non_Comp_6, name = 'Non_Comp_6' , color =  "8")

fig <- fig %>% add_trace(y = ~Comp_7, name = 'Comp_7'  , color =  "1" )
fig <- fig %>% add_trace(y = ~Non_Comp_7, name = 'Non_Comp_7' , color =  "2")

fig <- fig %>% add_trace(y = ~Comp_8, name = 'Comp_8'  , color =  "5" )
fig <- fig %>% add_trace(y = ~Non_Comp_8, name = 'Non_Comp_8' , color =  "6")


fig <- fig %>% add_trace(y = ~Shared, name = ' Shared'  , color =  "3")
fig <- fig %>% add_trace(y = ~Non_Shared, name = ' Non_Shared' , color =  "4" )

fig <- fig %>% add_trace(y = ~MRCA, name = ' MRCA'  , color =  "5" )
fig <- fig %>% add_trace(y = ~Non_MRCA, name = 'Non_MRCA'  , color =  "6")

fig <- fig %>% add_trace(y = ~Ref1, name = 'Ref1'  , color =  "7")
fig <- fig %>% add_trace(y = ~Non_Ref1, name = 'Non_Ref1'  , color =  "8")

fig <- fig %>% layout(title = my_title, plot_bgcolor='#e5ecf6')
fig <- fig %>% layout(yaxis = list(title = 'Count'), barmode = 'stack'   )
#  fig

fig2N = fig
fig2N

#   

#   
############################### Plot
############################### Plot
filename =  paste0(  "Chimp_Score_",CHR, major_m , "_numbers.html" )
filename
htmlwidgets::saveWidget(as_widget(fig2N), filename )

# this function will save the file in the main working directory, we need to move the file !
# #####################################################

filename
#  plot_25_save(filename1.html)
 new_mapfilename =  paste0( Path_hp, "/html/PDF/Chimp_8_Comp_Score_CHR_",CHR, major_m , "_numbers.html")
# new_mapfilename

# new_mapfilename = paste0( Path_hp, "/html/PDF/Chr_",CHR,"_map_zone_", n_ind +1  ,  major_m, "_upper_snp_", upper_snp , ".html")
new_mapfilename

file.copy(  filename , new_mapfilename )
file.remove(filename)




my_title1 = c( 
  tfam4_A$V2 [Ref_0],
  tfam4_A$V2 [Ref_1],
  tfam4_A$V2 [Ref_2],
  tfam4_A$V2 [Ref_3],
  tfam4_A$V2 [Ref_4],
  tfam4_A$V2 [Ref_5],
  tfam4_A$V2 [Ref_6],
  tfam4_A$V2 [Ref_7],
  tfam4_A$V2 [Ref_8]
)
my_title1



