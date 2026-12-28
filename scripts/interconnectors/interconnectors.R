geno_file
List.fam = read.table(paste0( geno_file, ".fam") ,fileEncoding = 'UTF-8-BOM',header = F)

# CHR = 21
geno_file
CHR

system(paste0("plink --memory 12000 --threads 2 --bfile " , geno_file , #  geno/v52.2_HO_public", 
              " --chr ",CHR," --chr-set 27 ",
              
            #  " --keep ",    Direct_Path_hp ,"/to.keep_8.txt ",
              " --keep ",    Direct_Path_hp ,"/to.keep_4.txt ",
              #    "  --geno 0.985  --mind 0.999985 --maf 0.0005 ", 
              #    " --nonfounders  --allow-no-sex --cluster  --freq --pca 1 var-wts ",
              " --recode 12 transpose ",    
              " --out ", Direct_Path_hp ,"/direct_pca "))

tped4 <- read.table(paste0( Direct_Path_hp ,"/direct_pca.tped") )
tfam4 <- read.table(paste0( Direct_Path_hp ,"/direct_pca.tfam") )


tped4 [ (tped4) ==2]    <- -1

unique( tped4$V1)
tped4$V1 [tped4$V1 == -1 ] <- 2

ttped4 = t(tped4)

ttped4[, 1:5 ]    

ind_num = 1    
tfam4$V2 [ind_num]


#ind_num 

tfam4$V2  # [ind_num]



########
# CHR = "1-23"

system(paste0("plink --memory 8000 --threads 2 --bfile " , geno_file , #  geno/v52.2_HO_public", 
              " --chr ",CHR," --chr-set 27 ",
              
       #       " --keep ",     Direct_Path_hp ,"/results3_RF_174A.txt ",
         #     " --keep ",    Direct_Path_hp ,"/to.keep_5.txt ",
     #   " --keep ",    Direct_Path_hp ,"/to.keep_4.txt ",
              #    "  --geno 0.985  --mind 0.999985 --maf 0.0005 ", 
              #    " --nonfounders  --allow-no-sex --cluster  --freq --pca 1 var-wts ",
              " --make-bed ",    
              " --out ", Direct_Path_hp ,"/direct_pca "))

geno_file =paste0(Direct_Path_hp ,"/direct_pca")

# ped4 <- read.table(paste0( Direct_Path_hp ,"/direct_pca.ped") )
# map4 <- read.table(paste0( Direct_Path_hp ,"/direct_pca.map"), header = F)
bim4 <- read.table(paste0( Direct_Path_hp ,"/direct_pca.bim" ), header = F)  ## <----------we need the same number of snips !!!


 bim4_full = bim4


tfam4$V2
ind01 = 1
ind02 = 2
ind03 = 3
ind04 = 4
ind05 = 5
ind06 = 6
ind07 = 7
ind08 = 8
ind09 = 9
ind10 = 10
ind11 = 11
ind12 = 12
ind13 = 13
ind14 = 14
ind15 = 15
ind16 = 16
ind17 = 17
ind18 =18
ind19 = 19
ind20 = 20
ind21 = 21
ind22= 22
ind23= 23
ind24 = 24
ind25 = 13

