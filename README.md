# Neand_segment

R and Python scripts for looking at Neanderthal-like segments, population structure (PCA) and missing data in a PLINK genotype dataset of present-day, ancient and archaic human genomes.

The genotype data and PLINK are **not** included in this repository.

## What you need

| Software | Tested with | Notes |
|---|---|---|
| R | 4.1.2 | RStudio is optional |
| [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) | 1.90b6.24 | `plink.exe` |
| [PLINK 2](https://www.cog-genomics.org/plink/2.0/) | 2.00a5 | `plink2.exe` |
| Python 3 | 3.12 | only for the PCA web page; no extra packages |

On the PLINK pages, download the Windows 64-bit version, unzip it, and put `plink.exe` and `plink2.exe` in the folder shown below. Both are needed. The pages offer newer versions than the ones tested here.

R packages:

```r
install.packages(c("tidyverse", "circlize", "vegan", "dendextend", "phylogram",
                   "ape", "pheatmap", "plotly", "htmlwidgets", "remotes"))
remotes::install_github("uqrmaie1/admixtools")
```

The dataset is a set of PLINK files (`RanisFinal_v01.bed`, `.bim`, `.fam`), build 37 / hg19. Variants are named `chromosome_position`, such as `11_110078888`. The scripts only read it.

## Folder layout

The scripts expect this layout. Results are written next to the repository, not inside it.

```
D:/AI/R_Studio/
├── plink.exe
├── plink2.exe
├── list_snips.txt          made by update_list_snips.R
└── Neand_segment/          this repository
    ├── Neand_segment.Rproj
    ├── to.keep_4.txt       samples for the interconnectors scripts (family ID, sample ID)
    └── scripts/
```

**On another computer**, change these paths where they appear at the top of each script (in `step_1_tped_A_corrected.R`, `plink2_exe` is further down):

- `geno_file`: the dataset, without `.bed` / `.bim` / `.fam`
- `work_dir`, `scripts_dir`, `out_dir`, `Direct_Path_hp`
- `plink_exe`, `plink2_exe`, `list_file`, `snp_file`, `keep_file`

To start, open `Neand_segment.Rproj` in RStudio. Use a new R session for each workflow below, because some scripts share variable names.

## 1. Spectral analysis of a region

Compares every sample with the chimp and with reference genomes, one region at a time. Run all steps in the **same R session**.

**Step A. Choose the region.** Set `CHR`, `lower_snip` and `upper_snip` in `update_list_snips.R`, then:

```r
source("D:/AI/R_Studio/Neand_segment/scripts/Spectral_analysis/update_list_snips.R")
```

This writes the variant names to `list_snips.txt` and keeps the old list as `list_snips_previous.txt`.

**Step B. Extract, align to the chimp, draw the first heatmap.** Set the same `CHR` in `run_steps_1_2_4A.R`, then:

```r
source("D:/AI/R_Studio/Neand_segment/scripts/Spectral_analysis/run_steps_1_2_4A.R")
```

**Step C. Compare with the 9 reference samples.** This also saves the sample order used by the next step:

```r
source("D:/AI/R_Studio/Neand_segment/scripts/Spectral_analysis/All_8_steps_3_major_3_minor_same_order.R")
```

**Step D. Draw both heatmaps in that sample order:**

```r
source("D:/AI/R_Studio/Neand_segment/scripts/Spectral_analysis/Step4A_MajorAl_dataframe_Keep_order_corrected.R")
source("D:/AI/R_Studio/Neand_segment/scripts/Spectral_analysis/Step4B_MinorAl_dataframe_Keep_order_corrected.R")
```

Results are in `D:/AI/R_Studio/steps_1_2_4A_chr<CHR>/html/PDF`: bar charts (`.html`), counts (`.csv`) and heatmaps (`.pdf`).

Good to know:

- "Major" is each sample's second allele and "minor" its first. When a sample carries both alleles, "major" shows the more common one. They are not inherited chromosome copies.
- Variants with no chimp data are not aligned.
- Before a new region in the same session, run `rm(sum_of_the_row_t4_saved)`, or step B reuses the previous sample order.
- Large regions make very large PDFs with small labels.

## 2. Interconnectors

Finds the variants on one chromosome that separate chosen samples. Run both in the **same R session**.

1. Set `CHR` and `keep_file` in `interconnectors_corrected.R`, then run it. It prints the number of each sample:

   ```r
   source("D:/AI/R_Studio/Neand_segment/scripts/interconnectors/interconnectors_corrected.R")
   ```

2. In `Step1_Super_interconnectors.R`, choose which samples are added or subtracted in `prime_count` by commenting lines in or out, then run it:

   ```r
   source("D:/AI/R_Studio/Neand_segment/scripts/interconnectors/Step1_Super_interconnectors.R")
   ```

The names go to `D:/AI/R_Studio/Direct_Path_hp/list_snips.txt`, replacing the previous list. To use them in workflow 1, skip step A and set `snp_file` in `run_steps_1_2_4A.R` to that file.

## 3. PCA of a chromosome or region

In a terminal: chromosome, then optional start and end in Mb.

```
Rscript D:/AI/R_Studio/Neand_segment/scripts/pca_any_chromosome.R 11 48 56
Rscript D:/AI/R_Studio/Neand_segment/scripts/pca_any_chromosome.R 22
```

In RStudio, set `CHR`, `FROM_MB` and `TO_MB` at the top of the script and source it. `pca_any_chromosome_no_LD.R` works the same way, without thinning linked variants.

Results go to `D:/AI/R_Studio/RanisFinal_v01_chr<...>_PCA`: plots, tables and `index.html`.

The earlier chromosome 1 version runs in two steps: `pca_chr1_RanisFinal_v01.R`, then `plot_pca_chr1_RanisFinal_v01.R`.

## 4. Missing data report

```
Rscript D:/AI/R_Studio/Neand_segment/scripts/missingness_RanisFinal_v01.R
```

This makes tables (`.csv`) of missing data by sample, group, chromosome and region. Results go to `D:/AI/R_Studio/RanisFinal_v01_missingness`.

## Older versions

`scripts/Spectral_analysis/old/`, `interconnectors.R` and `All_8_steps_3_major_3_minor_corrected.R` are kept for reference. Use the scripts named above instead.
