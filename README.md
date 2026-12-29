# Neand_segment

R scripts for looking at Neanderthal-like segments in a PLINK genotype dataset of present-day, ancient and archaic human genomes. One script, `run_all_steps.R`, runs all the steps in order.

The genotype data and PLINK are **not** included in this repository.

The earlier scripts (including PCA and missing data) are in the branch [`archive-2026-12-28`](https://github.com/db-gen/Neand_segment/tree/archive-2026-12-28).

## What you need

| Software | Tested with | Notes |
|---|---|---|
| R | 4.1.2 | with RStudio, or with pandoc installed (needed to save the charts) |
| [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) | 1.90b6.24 | `plink.exe` |
| [PLINK 2](https://www.cog-genomics.org/plink/2.0/) | 2.00a5 | `plink2.exe` |

On the PLINK pages, download the Windows 64-bit version, unzip it, and put `plink.exe` and `plink2.exe` in the folder shown below. Both are needed. The pages offer newer versions than the ones tested here.

R packages:

```r
install.packages(c("tidyverse", "plotly", "htmlwidgets"))
```

The dataset is a set of PLINK files (`RanisFinal_v01.bed`, `.bim`, `.fam`), build 37 / hg19. Variants are named `chromosome_position`, such as `11_110078888`. The scripts only read it.

## Folder layout

```
D:/AI/R_Studio/
├── plink.exe
├── plink2.exe
├── Direct_Path_hp/         results, made by the scripts
└── Neand_segment/          this repository
    ├── Neand_segment.Rproj
    ├── to.keep_4.txt       samples used to choose the variants (family ID, sample ID)
    └── scripts/
```

## How to run

1. Open `Neand_segment.Rproj` in RStudio.
2. Set the chromosome (`CHR`) at the top of `scripts/run_all_steps.R`.
3. Set the region for the second report (`CHR`, `lower_snip`, `upper_snip`) in `scripts/8_Update_list_snips.R`.
4. Run:

   ```r
   source("D:/AI/R_Studio/Neand_segment/scripts/run_all_steps.R")
   ```

It makes two reports, one after the other:

- **Whole chromosome:** scripts 1 to 7, with every 10th variant that separates the chosen samples.
- **One region:** script 8 lists every variant in the region, then scripts 3 to 7 run again with that list.

Results are in `D:/AI/R_Studio/Direct_Path_hp/html/PDF`: bar charts (`.html`), counts (`.csv`) and heatmaps (`.pdf`). File names contain the chromosome and the positions. Running again with the same variants replaces the files.

## The scripts

| Script | What it does |
|---|---|
| `run_all_steps.R` | Sets the inputs and runs the scripts below |
| `1_Load_CHR_data_interconnectors.R` | Loads one chromosome, for the samples in `to.keep_4.txt` and for all samples |
| `2_Step1_Super_interconnectors.R` | Chooses the variants where the selected samples differ (now Altai.DG and Chimp) and keeps every 10th |
| `3_tped_A_corrected.R` | Extracts the variants in `Direct_Path_hp/list_snips.txt` for all samples and sets the reference sample (Chimp) |
| `4_Step2_Main_realignment.R` | Aligns the alleles of all samples to the reference |
| `5_Comp_8_Major_Minor_same_order.R` | Compares every sample with 9 reference samples: charts, tables and the sample order |
| `6_Step4A_MajorAl_dataframe_Keep_order_corrected.R` | Heatmap of the major alleles |
| `7_Step4B_MinorAl_dataframe_Keep_order_corrected.R` | Heatmap of the minor alleles, in the same sample order |
| `8_Update_list_snips.R` | Writes every variant of one region to `Direct_Path_hp/list_snips.txt` |

The scripts pass their results on in the R session, so run them in order and in the **same session**.

To choose other samples, edit `to.keep_4.txt` (lines starting with `#` are skipped), then choose which ones are added or subtracted in `prime_count` in script 2 by commenting lines in or out. Script 1 prints the number of each sample.

## On another computer

Change these paths if your folders are different:

- `run_all_steps.R`: `setwd`, `geno_file`, `keep_file`, `Direct_Path_hp`, `plink_exe`, and the path in each `source()` line
- `3_tped_A_corrected.R`: `plink2_exe`
- `8_Update_list_snips.R`: `geno_file`, `plink2_exe`. `list_file` must stay in the `Direct_Path_hp` folder

## Good to know

- "Major" is each sample's second allele and "minor" its first. When a sample carries both alleles, "major" shows the more common one. They are not inherited chromosome copies.
- Variants with no chimp data are not aligned.
- Many variants make very large PDFs with small labels.
