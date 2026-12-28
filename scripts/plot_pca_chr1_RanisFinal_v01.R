# plot_pca_chr1_RanisFinal_v01.R - 2D plots (PNG) and coordinate table from pca_chr1_RanisFinal_v01.R
out_dir <- "D:/AI/R_Studio/RanisFinal_v01_chr1_PCA"
f  <- function(x) file.path(out_dir, x)
rd <- function(x) { d <- read.table(f(x), header = TRUE, comment.char = "", quote = "", check.names = FALSE)
                    names(d)[1] <- "FID"; d$IID <- as.character(d$IID); d }
w  <- function(x) strsplit(trimws(gsub("\\s+", " ", x)), " ")[[1]]
# Region of each present-day population (assigned by hand)
regions <- list(
 "Sub-Saharan Africa" = w("Aari Agaw Amhara Baka Bakola BantuHerero BantuKenya BantuTswana Bedzan Biaka Bulala Dinka Elmolo Esan Fulani Gambian Hadza Igbo Iraqw Ju_hoan_North Kaba Khomani_San Kikuyu Kongo Laka Lemande Luhya Luo Mada Mandenka Masai Mbuti Mende Mursi Ngumba Ogiek Rendille Sandawe Sengwer Somali Tikar_South Yoruba"),
 "West Asia & N. Africa" = w("Abkhasian Adygei Armenian BedouinB Chechen Druze Georgian Iranian Iraqi_Jew Jordanian Lezgin Mozabite North_Ossetian Palestinian Saharawi Samaritan Turkish Yemenite_Jew"),
 "Europe" = w("Albanian Basque Bergamo Bulgarian Crete Czech English Estonian Finnish French Greek Hungarian Icelandic Norwegian Orcadian Polish Russian Saami Sardinian Spanish Tuscan"),
 "Central & South Asia" = w("Balochi Bengali Brahmin Brahui Burusho Hazara Irula Kalash Kapu Kashmiri_Pandit Kharia Khonda_Dora Kurumba Kusunda Kyrgyz Madiga Makrani Mala Onge Pathan Punjabi Relli Sindhi Tajik Uygur Yadava"),
 "East & SE Asia" = w("Ami Atayal Burmese Cambodian Dai Daur Dusun Han Hezhen Igorot Japanese Kinh Korean Lahu Miao Mongol Naxi Oroqen She Sherpa Thai Tibetan Tu Tujia Xibo Yi"),
 "Siberia & Arctic" = w("Aleut Altaian Chukchi Eskimo_Chaplin Eskimo_Naukan Eskimo_Sireniki Even Itelman Mansi Tubalar Ulchi Yakut"),
 "Americas" = w("Chane Chipewyan Cree Karitiana Mayan Mixe Mixtec Nahua Piapoco Pima Quechua Surui Tlingit Zapotec"),
 "Oceania" = w("Australian Bougainville Hawaiian Maori Papuan Papuan_lowestAustronesian"))
style <- data.frame(row.names = c(names(regions), "Ancient human", "Archaic human", "Ape"),
  col = c("#257de0","#f47230","#6a4ce2","#d28e05","#00a888","#e24d8b","#ec4647","#008a17","#191919","#191919","#191919"),
  pch = c(19, 15, 17, 19, 15, 17, 19, 15, 5, 8, 4))
A <- rd("A_projected.sscore"); B <- rd("B_all_samples.eigenvec"); E <- rd("A_present_day.eigenvec")
stopifnot(identical(A$IID, B$IID))
look <- setNames(rep(names(regions), lengths(regions)), unlist(regions))
modern <- A$IID %in% E$IID
A$set <- ifelse(grepl("Chimp|Gorilla", A$FID), "Ape", ifelse(grepl("Neanderthal|Denisova", A$FID), "Archaic human",
         ifelse(modern, look[sub("\\.DG$", "", A$FID)], "Ancient human")))
A$set[A$FID == "Onge.SG"] <- "Central & South Asia"      # present-day people, shotgun data (projected)
stopifnot(!anyNA(A$set))
for (k in 1:4) {                      # put projected scores on the scale of the original PCA
  s <- A[[paste0("PC", k, "_AVG")]]
  A[[paste0("A", k)]] <- s * coef(lm(E[[paste0("PC", k)]] ~ s[match(E$IID, A$IID)] - 1))[1]
}
# signs are arbitrary: Africa on the right of PC1, Europe above on PC2
afr <- A$set == "Sub-Saharan Africa"; eur <- A$set == "Europe"
if (mean(A$A1[afr]) < 0) A$A1 <- -A$A1
if (mean(A$A2[eur]) < 0) A$A2 <- -A$A2
B1 <- B$PC1; B2 <- B$PC2
pct <- function(x) { e <- scan(f(x), quiet = TRUE); 100 * e / sum(e) }
pa <- pct("A_all_eigenvalues.eigenval"); pb <- pct("B_all_eigenvalues.eigenval")
D <- data.frame(IID = A$IID, FID = A$FID, set = A$set, A_PC1 = A$A1, A_PC2 = A$A2, A_PC3 = A$A3, A_PC4 = A$A4,
                B_PC1 = B1, B_PC2 = B2, chr1_called_pct = 100 * A$ALLELE_CT / max(A$ALLELE_CT))
write.csv(D, f("pca_coordinates.csv"), row.names = FALSE)
write.csv(data.frame(PC = 1:10, A_pct = pa[1:10], B_pct = pb[1:10]), f("pca_variance.csv"), row.names = FALSE)

draw <- function(file, x, y, xl, yl, title, keep, ids = character()) {
  d <- D[keep, ]; png(f(file), 2000, 1500, res = 200, type = "cairo"); on.exit(dev.off())
  par(mar = c(4.2, 4.2, 3, 12), xpd = FALSE, las = 1, col.axis = "#666666", fg = "#c2c2c2")
  plot(d[[x]], d[[y]], type = "n", xlab = xl, ylab = yl, main = title, bty = "n", cex.main = 1.05)
  grid(col = "#e7e7e7", lty = 1)
  o <- order(d$set %in% c("Ancient human", "Archaic human", "Ape"))
  points(d[[x]][o], d[[y]][o], col = style[d$set[o], "col"], pch = style[d$set[o], "pch"], cex = .85)
  i <- match(ids, d$IID); if (length(i)) text(d[[x]][i], d[[y]][i], names(ids), pos = 4, cex = .7, col = "#191919")
  s <- rownames(style)[rownames(style) %in% d$set]
  legend(par("usr")[2], par("usr")[4], s, col = style[s, "col"], pch = style[s, "pch"], bty = "n", xpd = NA, cex = .85, text.col = "#191919")
}
l <- function(k, p) sprintf("PC%d (%.1f%% of variance)", k, p[k])
human <- !D$set %in% c("Archaic human", "Ape")
draw("pca_A_PC1_PC2.png", "A_PC1", "A_PC2", l(1, pa), l(2, pa), "Chromosome 1 PCA: humans on present-day axes", human, c(Ranis = "RNI013.DG"))
draw("pca_A_PC3_PC4.png", "A_PC3", "A_PC4", l(3, pa), l(4, pa), "Chromosome 1 PCA: PC3 and PC4", human, c(Ranis = "RNI013.DG"))
draw("pca_B_PC1_PC2.png", "B_PC1", "B_PC2", l(1, pb), l(2, pb), "Chromosome 1 PCA: all 556 samples together", TRUE,
     c("Chimps" = "Chimp", "Gorilla" = "East_Gorilla", "Neanderthals, Denisovans" = "Denisova.DG"))
print(table(D$set))
print(aggregate(cbind(A_PC1, A_PC2, A_PC3, A_PC4) ~ set, D, mean), digits = 2)
print(D[D$IID %in% c("RNI013.DG", "Ust_Ishim.DG", "ZKU002.DG"), c(1, 4:7)], digits = 2)
n <- human & modern; i <- which(D$IID == "RNI013.DG")
z <- sqrt((D$A_PC1 - D$A_PC1[i])^2 + (D$A_PC2 - D$A_PC2[i])^2); z[!human] <- NA; print(D[order(z)[1:8], 1:5], digits = 2)
