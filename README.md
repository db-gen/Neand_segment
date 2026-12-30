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

The scripts in `scripts/segments` make the segment results of the manuscript *Long Neanderthal segment found on chr11 in centromere region* (in preparation). They are separate from steps 1 to 8: you don't need to run those first.

| File in `scripts/segments` | What it does | Used in the manuscript for |
|---|---|---|
| `1_segments_chr11_centromere.R` | Finds segments on chromosome 11 (35–75 Mb) in all present-day and ancient samples, counts carriers by group, and compares five carriers with reference genomes | Figures 1 and 2, Table 1 |
| `2_segments_all_autosomes.R` | Finds segments on chromosomes 1 to 22 in the present-day genomes outside the African panel, and ranks the chromosome 11 segment among them | The text on the longest segments |
| `settings_segments.R` | Paths, reference samples and thresholds for both scripts | |
| `segment_functions.R` | Functions shared by both scripts; not run on its own | |

### How it works

1. **Derived alleles.** The chimp shows which allele is ancestral. The other one is the derived allele. Variants where the chimp has no data or two different alleles are skipped.
2. **Informative variants.** A variant is used when all three Neanderthals have two copies of the derived allele, the African panel has at most one copy in total, and at least 20 panel genomes have data.
3. **Score.** Along the chromosome, each informative variant raises the score if the sample has the derived allele and lowers it if not. Ancient samples with one allele per site (pseudo-haploid) get a milder penalty, because a real Neanderthal copy can be missed in them.
4. **Segment.** A segment is kept when its score is above 10. It ends when the score falls by more than 10 from its highest point.
5. **Centromere.** Script 1 takes the longest stretch without variants as the centromere (50.29–55.11 Mb in this dataset). A segment that starts before it and ends after it is called `spanning`.

### How to run

1. Check that `plink2.exe`, the dataset and `scripts/PCA/groups_RanisFinal_v02.txt` are in place. The only R package needed is `data.table`.
2. Check the paths in `settings_segments.R`, and `script_dir` near the top of both numbered scripts.
3. Run one script or both. Neither needs the other.

   ```r
   source("D:/AI/R_Studio/Neand_segment/scripts/segments/1_segments_chr11_centromere.R")
   source("D:/AI/R_Studio/Neand_segment/scripts/segments/2_segments_all_autosomes.R")
   ```

Script 1 is quick. Script 2 takes several minutes. Don't run other large analyses at the same time, because PLINK can run out of memory. Running a script again replaces its earlier results.

They also run from a terminal, in the `scripts/segments` folder. `out` changes the results folder, and `chr` limits script 2 to some chromosomes, which is useful for a quick test:

```
Rscript 1_segments_chr11_centromere.R out=D:/my/folder
Rscript 2_segments_all_autosomes.R chr=11,22 out=D:/my/folder
```

With only some chromosomes, the ranking in `summary.txt` covers just those.

### Settings

In `settings_segments.R`:

| Setting | Value | Meaning |
|---|---|---|
| `geno_file` | RanisFinal_v02 | Dataset, without `.bed`, `.bim` or `.fam`; it is only read |
| `groups_file` | `groups_RanisFinal_v02.txt` | Group and role of each population, the same file as for the PCA |
| `plink2_exe` | `plink2.exe` | PLINK 2 program |
| `out_root` | `D:/AI/R_Studio` | Results folders are made here |
| `plink_memory` | 2000 | Memory for PLINK, in MB |
| `outgroup_id` | Chimp | Sample that shows the ancestral allele |
| `neanderthals` | Altai, Vindija 33.19, Chagyrskaya 8 | Samples that define the Neanderthal alleles |
| `african_populations` | 11 populations | African reference panel (29 genomes in this dataset) |
| `max_african_copies` | 1 | Derived copies allowed in the whole panel; 0 is the stricter rule |
| `min_african_called` | 20 | Panel genomes that must have data |
| `min_score` | 10 | Lowest score of a segment; a higher value gives fewer, surer segments |

Script 1 has more settings near the top: the part of chromosome 11 that is scanned, the samples compared in `differences.csv`, and the name patterns that define the European Mesolithic group.

### Results

Script 1 writes to `<out_root>/RanisFinal_v02_chr11_segments`:

| File | Content |
|---|---|
| `segments.csv` | Every segment found, one per row |
| `carrier_groups.csv` | Individuals with the spanning segment in each group, with exact 95% intervals |
| `differences.csv` | Percent of sites that differ between five carriers and the reference genomes, counting only sites where both are homozygous |
| `tests.txt` | European Mesolithic against present-day Europe (Fisher's exact test), with and without the Hoëdic samples |

Script 2 writes to `<out_root>/RanisFinal_v02_autosome_segments`:

| File | Content |
|---|---|
| `segments.csv` | Every segment, longest first |
| `summary.txt` | Where the chromosome 11 segment ranks |

Main columns of the two `segments.csv` files:

| Column | Meaning |
|---|---|
| `from`, `to` | First and last informative variant of the segment (hg19) |
| `variants` | Informative variants with data in the segment |
| `score` | Strength of the evidence; higher is stronger |
| `mean_dose` | Average share of derived copies: in diploid genomes, about 0.5 fits one Neanderthal copy and about 1 fits two |
| `diploid` | Script 1 only: `FALSE` for samples with one allele per site; don't read copy number from their `mean_dose` |
| `length_mb` | Length in Mb, including stretches without variants |
| `length_no_gaps_mb` | Script 2 only: length without stretches of more than 1 Mb that have no variants |
| `type` | Script 1 only: `spanning` (both sides of the centromere), `right_part`, `left_part` or `other` |

### Check your run

With RanisFinal_v02 and these settings you should get:

- `carrier_groups.csv`: 17 of 32 European Mesolithic individuals and 6 of 41 present-day Europeans
- `tests.txt`: P = 0.00078, and P = 0.0057 without Hoëdic
- Script 1, last lines in the console: 37 individuals with the spanning segment, median length 8.51 Mb
- `summary.txt`: 153526 segments in 251 genomes; the chromosome 11 segment is the longest in all 15 of its carriers

`segments.csv` of script 1 has 39 `spanning` rows, not 37, because two individuals have two genomes each (`.DG` and `.SG`). They are counted once in the group table.

### Using another dataset

- It must be in PLINK format with unique sample IDs, and include a chimp, the Neanderthals and an African panel.
- Every population or sample must be in the groups file. Script 2 scans the samples with the role `axes`. The groups `Archaic human`, `Ape`, `Ancient human` and `Europe` are used by name in script 1.
- Set the sample and population names in `settings_segments.R` and at the top of script 1. With a panel smaller than 20 genomes, lower `min_african_called`.
- The centromere limits for `type` in script 1 and for the ranking in script 2 are hg19 positions on chromosome 11.

### If it stops

| Message | What to do |
|---|---|
| `File not found: ...` | Correct that path in `settings_segments.R` |
| `Not in the groups file: ...` | Add those populations or samples to the groups file |
| `Not in the dataset: ...` | Correct `outgroup_id` or `neanderthals` |
| `PLINK 2 failed: ...` | Often not enough memory: close other programs and run again |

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
