# settings_segments.R - settings used by both segment scripts. Change them here.
geno_file    <- "D:/Documents/TEMP1/temp/CentralData/Central_8Msnp/RanisFinal/RanisFinal_v01"   # without .bed/.bim/.fam; only read
groups_file  <- "D:/AI/R_Studio/Neand_segment/scripts/PCA/groups_RanisFinal_v01.txt"                          # same file as for the PCA
plink2_exe   <- "D:/AI/R_Studio/plink2.exe"
out_root     <- "D:/AI/R_Studio"            # results folders are made here
plink_memory <- 2000                        # MB

outgroup_id  <- "Chimp"
neanderthals <- c("Altai.DG", "Vindija33.19.DG", "Chagyrskaya8.DG")
# African reference panel: populations (first column of the .fam file)
african_populations <- c("Biaka.DG", "Dinka.DG", "Esan.DG", "Gambian.DG", "Hadza.DG", "Ju_hoan_North.DG", "Khomani_San.DG",
                         "Luhya.DG", "Mandenka.DG", "Mbuti.DG", "Mende.DG", "Yoruba.DG")
max_african_copies <- 1      # derived copies allowed in the whole panel; 0 = the stricter rule
min_african_called <- 20     # panel genomes that must have data
min_score          <- 10     # lowest score of a segment
