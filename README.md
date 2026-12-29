# Neand_segment

R scripts for looking at Neanderthal-like segments in a PLINK genotype dataset of present-day, ancient and archaic human genomes. One script, `run_all_steps.R`, runs all the steps in order. Separate scripts make a PCA of a chromosome or region, for this or any other PLINK dataset, and find Neanderthal segments in each sample.

The genotype data and PLINK are **not** included in this repository.

The earlier scripts (including the missing data report) are in the branch [`archive-2026-12-28`](https://github.com/db-gen/Neand_segment/tree/archive-2026-12-28).

## What you need

| Software | Tested with | Notes |
|---|---|---|
| R | 4.1.2 | with RStudio, or with pandoc installed (needed to save the charts) |
| [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) | 1.90b6.24 | `plink.exe` |
| [PLINK 2](https://www.cog-genomics.org/plink/2.0/) | 2.00a5 | `plink2.exe` |
| Python 3 | 3.12 | only for the PCA web page; no extra packages |

On the PLINK pages, download the Windows 64-bit version, unzip it, and put `plink.exe` and `plink2.exe` in the folder shown below. Both are needed. The pages offer newer versions than the ones tested here.

R packages:

```r
install.packages(c("tidyverse", "plotly", "htmlwidgets", "data.table"))
```

The dataset is a set of PLINK files (`RanisFinal_v02.bed`, `.bim`, `.fam`), build 37 / hg19. Variants are named `chromosome_position`, such as `11_110078888`. The scripts only read it.

## Folder layout

```
D:/AI/R_Studio/
├── plink.exe
├── plink2.exe
├── Direct_Path_hp/         results, made by the scripts
└── Neand_segment/          this repository
    ├── Neand_segment.Rproj
    ├── to.keep_4.txt       samples used to choose the variants (family ID, sample ID)
    ├── Ref_8.txt           reference samples for script 5
    └── scripts/
        ├── PCA/
        └── segments/
```

## How to run

1. Open `Neand_segment.Rproj` in RStudio.
2. Set the chromosome (`CHR`) at the top of `scripts/run_all_steps.R`.
3. Set the region for the second report (`lower_snip`, `upper_snip`) in `scripts/8_Update_list_snips.R`. Its `CHR` must be the same as in step 2.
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
| `5_Comp_8_Major_Minor_same_order.R` | Compares every sample with the 9 reference samples in `Ref_8.txt`: charts, tables and the sample order |
| `6_Step4A_MajorAl_dataframe_Keep_order_corrected.R` | Heatmap of the major alleles |
| `7_Step4B_MinorAl_dataframe_Keep_order_corrected.R` | Heatmap of the minor alleles, in the same sample order |
| `8_Update_list_snips.R` | Writes every variant of one region to `Direct_Path_hp/list_snips.txt` |

The scripts pass their results on in the R session, so run them in order and in the **same session**.

To choose other samples, edit `to.keep_4.txt` (lines starting with `#` are skipped), then choose which ones are added or subtracted in `prime_count` in script 2 by commenting lines in or out. Script 1 prints the number of each sample.

To choose other reference samples, change the names in the second column of `Ref_8.txt` and keep the labels `Ref_0` to `Ref_8`. `Ref_0` must stay the chimp, because script 3 aligns to it.

`run_all_steps.R` clears the R session first (`rm(list = ls())`), so save anything you need.

## PCA of a chromosome or region

These scripts are separate from the steps above. They don't thin linked variants.

| File in `scripts/PCA` | What it does |
|---|---|
| `pca_any_dataset_no_LD.R` | PCA for any PLINK dataset |
| `pca_any_chromosome_no_LD.R` | The earlier version, only for RanisFinal_v02 (its present-day and ancient samples are set in the script) |
| `groups_RanisFinal_v02.txt` | Group and role of each population in RanisFinal_v02 |
| `build_pca_page*.py` | Build the web page; the R scripts run them |

In RStudio, change the settings at the top of `pca_any_dataset_no_LD.R` and source it:

```r
source("D:/AI/R_Studio/Neand_segment/scripts/PCA/pca_any_dataset_no_LD.R")
```

Results go to `D:/AI/R_Studio/<dataset>_chr<...>_PCA_no_LD`: plots, tables and `index.html`.

For another dataset, set `geno_file`, and either `groups_file <- ""` or your own groups file. The groups file is tab-separated with the columns `name` (population or sample ID), `group` and `role`:

- `axes`: shapes the axes, such as present-day genomes
- `place`: only placed on those axes, such as ancient genomes
- `together`: only shown in the plot of all samples, such as apes

Each run saves `groups_used.txt` in the results folder, which you can copy and edit.

## Neanderthal segments in each sample

These scripts are separate from the steps above. They use variants whose derived allele has two copies in all three Neanderthals and is rare in an African reference panel, and find runs of them in each sample.

| File in `scripts/segments` | What it does |
|---|---|
| `1_segments_chr11_centromere.R` | Segments around the chromosome 11 centromere in all samples, carriers by group, and comparison with reference genomes |
| `2_segments_all_autosomes.R` | Segments on all autosomes of the present-day genomes, ranked by length. Takes several minutes |
| `settings_segments.R` | Dataset, reference samples and thresholds for both scripts |
| `segment_functions.R` | Shared functions; not run on its own |

```r
source("D:/AI/R_Studio/Neand_segment/scripts/segments/1_segments_chr11_centromere.R")
source("D:/AI/R_Studio/Neand_segment/scripts/segments/2_segments_all_autosomes.R")
```

Results go to `D:/AI/R_Studio/<dataset>_chr11_segments` and `D:/AI/R_Studio/<dataset>_autosome_segments`. The scripts use the groups file in `scripts/PCA`. Script 1 has sample and population names from RanisFinal_v02 near the top; change them for another dataset. Don't run other large analyses at the same time, because PLINK can run out of memory.

## On another computer

Change these paths if your folders are different:

- `run_all_steps.R`: `setwd`, `geno_file`, `keep_file`, `Direct_Path_hp`, `plink_exe`, and the path in each `source()` line
- `3_tped_A_corrected.R`: `plink2_exe`
- `5_Comp_8_Major_Minor_same_order.R`: `ref_file`
- `PCA/pca_any_dataset_no_LD.R`: `geno_file`, `groups_file`, `work_dir`, `page_script`. `PCA/pca_any_chromosome_no_LD.R`: `geno_file`, `work_dir`, `site`
- `segments/settings_segments.R`: `geno_file`, `groups_file`, `plink2_exe`, `out_root`. In both numbered scripts in `segments`: `script_dir`
- `8_Update_list_snips.R`: `plink2_exe`. `list_file` must stay in the `Direct_Path_hp` folder

## Good to know

- "Major" is each sample's second allele and "minor" its first. When a sample carries both alleles, "major" shows the more common one. They are not inherited chromosome copies.
- Variants with no chimp data are not aligned.
- Many variants make very large PDFs with small labels.
