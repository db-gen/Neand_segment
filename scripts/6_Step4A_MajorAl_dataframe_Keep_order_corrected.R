

################################## End  re-alignement  ######################################################################




########################### inputs: create these BEFORE running this script
# tped4_A, tfam4_A, ind02_m : from steps 1 and 2
# CHR                       : chromosome number
# sum_of_the_row_t4_saved   : saved sample order, one value per sample in tfam4_A order
# Path_hp                   : output folder; the PDF goes to its html/PDF subfolder
for (needed in c("tped4_A", "tfam4_A", "ind02_m", "CHR", "Path_hp")) {
  if (!exists(needed)) stop("Create '", needed, "' before running this script.")
}
if (!exists("sum_of_the_row_t4_saved")) {
  stop("The saved sample order 'sum_of_the_row_t4_saved' is missing. Load it, or make a new one ",
       "from this region with: sum_of_the_row_t4_saved = colSums(tped4_A[, 2*(1:nrow(tfam4_A)) + 4])")
}
if (!dir.exists(Path_hp)) stop("Output folder not found: ", Path_hp)

str(tped4_A)
#str(tped4_fc)
t =  ( tped4_A[, 5: ncol(tped4_A) ] )
#t_fc =  ( tped4_fc[, 5:ncol(tped4_fc) ] )

t[1:min(5, nrow(t)), 1:10]

ncol(t) 
nrow(t) 

tped4_A[1:min(10, nrow(tped4_A)), 1:10]
position = tped4_A[,4]

## Major al.
t =   t[   ,  c( 2*(1: nrow(tfam4_A)  ) )  ]
# t_fc =   t_fc[  , c(  2*(1: nrow(tfam4_fc)))    ]

## Minor
# t =   t[   ,  c( 2*(1: nrow(tfam4_A)   )-1 )    ]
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



# #####################
# 
# 
#  sex <- c(rep("NA",length(tfam4_A$V2 ) ))
#  Y_ch <- c(rep("NA",length(tfam4_A$V2) ))
#  # mtDNA <- c(rep("NA",length(myData$famInd) ))
# # 
# # 
#  sex_id  # = sex_id_K
# # 
#  #tfam4_A$sex = "NA"
#  tfam4_A$Y_CHR = "NA"
#  for(i in 1:length(sex_id$Assembly_ID)) {
#    #  data$sex[( data$Pops  ==sex_id$Assembly_ID[i]   ) ]  <- "M" #   sex_id$Haplogroup [i]
#    tfam4_A$Y_CHR[( tfam4_A$V2  == sex_id$Assembly_ID[i]   ) ]  <- sex_id$Haplogroup [i]
#  }
# tfam4_A$Y_CHR
##  colnames(t) =  paste0( tfam4_A$V2 , "_", tfam4_A$Y_CHR ) 
# 
# colnames(t) 
# 
# 
# 
# 
# ############

t = t(t)
#t_fc = t(t_fc)


t[1:min(10, nrow(t)), 1:min(10, ncol(t))]
#t_fc[1:10, 1:10]

nrow(t)
ncol(t)
# 
# V5 V6 V7 V8 V9 V10 V11 V12 V13 V14
# Clint_New_Y_chr_NA    1  1  0  0  1   1   1   1   1   1
# Denisova4_Y_Karm1_NA  1  1  0  0  1   1   2   2   2   2

# > t_fc[1:5, 1:10] 
# V5 V6 V7 V8 V9 V10 V11 V12 V13 V14
# 2   T  T  0  0  T   T   T   T   T   T
# 4   C  C  0  0  C   C   T   T   T   T
# 6   C  C  0  0  0   0   C   C   C   C

##################################

#########

t3 = t
#t3_fc = t_fc

#####  subset selection
# 
# t4 =     t3 [ 1:10   ,  100:140  ]
# t4_fc = t3_fc [1:10  , 100:140 ]
# position4 = position [100:140]
# 
# t4 =     t3 [    ,  100:140  ]
# t4_fc = t3_fc [  , 100:140 ]
# position4 = position [100:140]
# nrow(t)
# selection  =   sample( nrow(t) ,229 )
# 
# t4 =     t3 [    ,  1:150  ]
# t4_fc = t3_fc [  , 1:150 ]
# position4 = position [1:150]
# 
# 

t4 =     t3
#t4_fc = t3_fc
position4 = position

########################################### proportional dataset 10 % only

(ncol(t) >1000 )

# if(   global_nmax >  2000 ){
#   
#   t4 =     t3 [    ,  1:nmax  ]
#   t4_fc = t3_fc [  , 1:nmax ]
#   position4 = position [1:nmax]
# 
# }

ncol(t4)

# first350 =   keep_order_y [1:400]
#first350 =   keep_order_y [c(1:200, 680:880)]
# t4 =     t3 [    ,  first350  ]
# t4_fc = t3_fc [  , first350  ]
# position4 = position [first350 ]


################### Sort by column !!!!
t5 = (t4)
#
## t5 =  cbind( t4,  sum_of_the_row(t4) )


########################################################## skip this step if you want to keep the previous row order !!!! #############
# sum_of_the_row_t4_saved = sum_of_the_row(t4) 
######################################################## <------------------------------- for Super_Archaic structure to be skipped !!!!

# The saved order must fit these samples
if (length(sum_of_the_row_t4_saved) != nrow(t4) || anyNA(sum_of_the_row_t4_saved)) {
  stop("sum_of_the_row_t4_saved must have one value for each of the ", nrow(t4), " samples; it has ",
       sum(!is.na(sum_of_the_row_t4_saved)), ".")
}
# If the saved order has sample names, they must match too
if (!is.null(names(sum_of_the_row_t4_saved)) &&
    !names(sum_of_the_row_t4_saved)[1] %in% colnames(tped4_A) &&
    !identical(names(sum_of_the_row_t4_saved), rownames(t4))) {
  stop("sum_of_the_row_t4_saved was made from different samples, or in a different order.")
}

sum_of_the_row_t4 = sum_of_the_row_t4_saved 

t5 =  cbind( t4,  sum_of_the_row_t4_saved  )

## sum_of_the_row_t4 = sum_of_the_row(t4)  ### Will need this for the color matrix !!

t5 =   cbind( t5, ( 1: nrow(t4) ) )
t5[1,]

t5 = as.data.frame(t5)
colnames(t5)
colnames(t5)  = c(colnames(t5)[1:ncol(t4)]  , "sum", "order") 

t4 =   t5  %>%    arrange( sum  )
keep_order = t4$order
t4 = as.matrix( t4)

t4 = t4 [, -ncol(t4), drop = FALSE ]
t4 = t4 [, -ncol(t4), drop = FALSE ]

# 
# ### color dataframe
# t5_fc = (t4_fc)
# t5_fc =  cbind( t4_fc,  sum_of_the_row_t4_saved )  ## sum from blue/dark matrix
# t5_fc =   cbind( t5_fc, ( 1: nrow(t4_fc) ) )
# t5_fc
# 
# t5_fc = as.data.frame(t5_fc)
# colnames(t5_fc)
# colnames(t5_fc)  = c(colnames(t5_fc)[1:ncol(t4_fc)]  , "sum", "order") 
# 
# t4_fc =   t5_fc  %>%    arrange(as.numeric( sum)  )
# keep_order_fc = t4_fc$order
# t4_fc = as.matrix( t4_fc)
# 
# t4_fc = t4_fc [, -ncol(t4_fc) ]
# t4_fc = t4_fc [, -ncol(t4_fc) ]
# 
# t4_fc


############# end sort  column

#################### Sort by row 

# 
# t6= t(t4)
# t6 = as.data.frame(t6)
# t6[1,]
# 
# # sum_of_the_row_t6_saved = t6$sum
# sum_of_the_row_t6  = sum_of_the_row(t6)
# sum_of_the_row_t6_saved = sum_of_the_row_t6
# # t6$sum  =   sum_of_the_row(t6) 
# 
#  t6$sum  =  sum_of_the_row_t6_saved
# 
#   #### 
# t6$order_y =  ( 1: nrow(t6) ) 
# 
# t4 =   t6  %>%   arrange( sum )
# t4[,"order_y"]
# keep_order_y = t4$order_y
# 
# t4 = t4[  , -( ncol(t4) ) ] 
# t4 = t4[  , -( ncol(t4) ) ] 
# 
# t4 = as.matrix( t4   ) 
# t4= t(t4)
# 
# ## color matrix
# t6_fc= t(t4_fc)
# t6_fc = as.data.frame(t6_fc)
# t6_fc[1,]
# 
# t6_fc$sum  =   sum_of_the_row_t6  ##  
# t6_fc$order_y =  ( 1: nrow(t6_fc) ) 
# 
# t4_fc =   t6_fc  %>%   arrange( sum )
# t4_fc[,"order_y"]
# keep_order_y_fc = t4_fc$order_y
# 
# t4_fc = t4_fc[  , -( ncol(t4_fc) ) ] 
# t4_fc = t4_fc[  , -( ncol(t4_fc) ) ] 
# 
# t4_fc = as.matrix( t4_fc   ) 
# t4_fc= t(t4_fc)
# 
# #################################### end sort row


# rownames (t4) 
# colnames (t4) 
# keep_order
# keep_order_fc
# 
# keep_order_y 
# keep_order_y_fc


keep_order_y = 1: ncol(t4)

rownames (t4) 
colnames (t4) 
keep_order
# keep_order_fc

keep_order_y 
#keep_order_y_fc

# position_1A = position4
#  keep_order_y_1A = keep_order_y 

# position_1A  [ keep_order_y_1A]
# 
# ncol_t4_1A = ncol(t4)








###################################################




################## Final and Tested !!!!!!  / Blue/ Dark



##### Dataframe  / Blue/ Dark

XX = rep( 1: ncol(t4), each = nrow(t4) )      # variant number


# df = data.frame(  
#   
#   X1 = XX,
#   Y1 =  rep(  1 :  nrow(t4) ,  ncol(t4)  ),
#   value = as.numeric ( t4 )
#   
# )
# df

XX_position4 = rep( position[keep_order_y], each = nrow(t4) )      # variant position


df = data.frame(  
  
  X1 = XX,
  Y1 =  rep(  1 :  nrow(t4) ,  ncol(t4)  ),
  value = as.numeric ( t4 ),
  positon4 = XX_position4 ,
  Name =  rep( rownames(t4) ,  ncol(t4)  )      # t4 is already sorted: do not apply keep_order again
)
# df

#df1 = df
# df_1A = df


# keep_order = 1: length(keep_order)
# keep_order_y = 1: ncol(t4)

########## Final and Tested !!!!!!  / Blue/ Dark



##### Dataframe  / Blue/ Dark
# 
# XX = NULL
# for (i in 1: ncol(t4) ){
#   
#   for (j in 1: nrow(t4) ) {
#     
#     X= rep(i,nrow(t4) )
#     
#   }
#   XX = c ( XX, X)
#   
# } 
# XX
# 
# # 
# # df = data.frame(  
# #   
# #   X1 = XX,
# #   Y1 =  rep(  1 :  nrow(t4) ,  ncol(t4)  ),
# #   value = as.numeric ( t4 )
# #   
# # )
# # df
# 
# XX_position4 = NULL
# for ( position_t in  position[keep_order_y]  ){
#   for (j in 1: nrow(t4) ) {
#     X_position4= rep(position_t ,nrow(t4) )
#     
#   }
#   XX_position4 = c ( XX_position4, X_position4)
#   
# } 
# XX_position4
# 
# 
# df = data.frame(  
#   
#   X1 = XX,
#   Y1 =  rep(  1 :  nrow(t4) ,  ncol(t4)  ),
#   value = as.numeric ( t4 ),
#   positon4 = XX_position4 ,
#   Name =  rep( rownames(t4)[keep_order] ,  ncol(t4)  )
# )
# df
# 
# df_1A = df
#df2 = df

#df = rbind(df1, df)



## plot

title = paste0("Alleles aligned to ", tfam4_A$V2[ind02_m], ", chromosome ", CHR)
text = paste0( rownames(t4) ,"\n",  df$value , "\n Build 37 #", df$positon4  )

# p <- ggplot(df, aes( (Y1) , as.character (X1)  ,      text = text    )  ) +
#   geom_raster(aes(fill=value)) +
#   labs(x=" Individuals",
#        y="X chromosome snips",
#        title = title
#   ) + scale_x_continuous(
#     breaks = c(1: nrow(t4) ),
#     label = c(rownames(t4 ) ) # [keep_order] )
#   )  +
#   scale_y_discrete(
#     breaks = c(1: ncol(t4) ),
#     labels = c(   position4  [ keep_order_y] )) #   [ keep_order_y]  )  )

# ggplotly(p+ 
#            theme(
#              axis.text.x = element_text(angle = 45, hjust = 1) ,
#              axis.text.y = element_text(face = "bold", color = "blue", 
#                                         size = 12, angle = 45)))


################################################################# OK !!
## plot Ver.2 to fix Y -order plot

p <- ggplot(df, aes( as.numeric(Y1) ,  (X1)  ,      text = text , group = 1   )  ) +     # group = 1: much faster, same plot
  geom_raster(aes(fill=factor(value, levels = c(-1, 1, 0)))) +
  scale_fill_manual(values = c("-1" = "#132B43", "1" = "#56B1F7", "0" = "grey85"),
                    labels = c("-1" = "-1", "1" = "1", "0" = "0 (no data)"),
                    name = "value", drop = FALSE) +
  labs(x=" Individuals",
       y=paste0("Chromosome ", CHR, " variants, position (build 37)"),
       title = title
  ) + scale_x_continuous(
    breaks = c(1: nrow(t4) ),
    label = c(rownames(t4 ) ) # [keep_order] )
  ) + scale_y_continuous(
    breaks = c(1: ncol(t4) ),
    labels = c(   position4   [ keep_order_y]   )) #   [ keep_order_y]  )  )

################# Super Archaic Plot
major_m = "_major"
Summ2 = ncol(t4)

pdf_dir = paste0( Path_hp, "/html/PDF")
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)

# 3 variants per inch, at least 10 inches and at most 200 (limit of some PDF viewers)
pdf_height = min(800, max(10, Summ2 / 3))
y_text = min(12, 72 * (pdf_height - 5) / Summ2 * 0.8)     # smaller position labels when crowded

  base_name = paste0(out_dir, "/Chimp_8_Comp_Score_CHR_", CHR, "_", region, major_m, "_same_order")
  base_name

#pdf(  paste0( pdf_dir, "/Rplot_display_SuperArchaic_chr_",CHR, major_m,".pdf")  , width=70, height=pdf_height  )
pdf(  paste0( base_name,".pdf")  , width=70, height=pdf_height  )


# finally: the PDF is closed even if the plot fails
tryCatch(
plot(p+ 
       theme(
         axis.text.x = element_text(angle = 45, hjust = 1) ,
         axis.text.y = element_text(face = "bold", color = "blue", 
                                    size = y_text, angle = 45))),
# plot(dend     )
finally = dev.off())


