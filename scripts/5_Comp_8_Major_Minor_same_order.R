# Compares every sample with 9 reference samples, for the Major and the Minor allele.
# Each variant goes into one group, named after the first reference that differs from Ref_0 (the chimp).
#   <group>      = variants where the sample has the same allele as that reference
#   Non_<group>  = variants where the sample has the other allele
# "Shared" = all 9 references have the same allele.
# Variants with no data in the sample, or in a reference that the group needs, are not counted.
#
# Both charts use the SAME sample order: it is made from the Major results (Ref2 - Ref1)
# and kept in sample_order.
#
# Run steps 1 and 2 first, in the same R session.

library(plotly)

########################### inputs: create these BEFORE running this script
# tped4_A, tfam4_A : from steps 1 and 2
# CHR              : chromosome number
# Path_hp          : output folder; results go to its html/PDF subfolder
for (needed in c("tped4_A", "tfam4_A", "CHR", "Path_hp")) {
  if (!exists(needed)) stop("Create '", needed, "' before running this script.")
}
if (!dir.exists(Path_hp)) stop("Output folder not found: ", Path_hp)

########################### reference samples: change the names in Ref_8.txt, not here
# Two columns, label and sample name, such as:  Ref_1  Vindija33.19.DG      (lines starting with # are skipped)
#   Ref_0 = ancestral allele (the chimp)
#   Ref_1 -> group Ref1       Ref_2 -> group Ref2       Ref_3 -> group African    Ref_4 -> group Comp_4
#   Ref_5 -> group Comp_5     Ref_6 -> group Comp_6     Ref_7 -> group Comp_7     Ref_8 -> group Comp_8
ref_file = "D:/AI/R_Studio/Neand_segment/Ref_8.txt"
if (!file.exists(ref_file)) stop("Reference file not found: ", ref_file)
ref_table = read.table(ref_file, header = FALSE, colClasses = "character", quote = "", fileEncoding = "UTF-8-BOM")

ref_labels = paste0("Ref_", 0:8)
if (ncol(ref_table) != 2 || !identical(sort(ref_table$V1), ref_labels)) {
  stop(ref_file, " must have two columns, and each label from Ref_0 to Ref_8 exactly once.")
}
ref_names = setNames(ref_table$V2, ref_table$V1)[ref_labels]
print(ref_names)

ref_rows = match(ref_names, tfam4_A$V2)
if (anyNA(ref_rows)) {
  stop("Reference samples not found in tfam4_A: ", paste(ref_names[is.na(ref_rows)], collapse = ", "))
}
if (anyDuplicated(ref_rows)) stop("The same reference sample is used twice.")

# Same object names as before, in case a later script uses them
Ref_0 = ref_rows[1]; Ref_1 = ref_rows[2]; Ref_2 = ref_rows[3]
Ref_3 = ref_rows[4]; Ref_4 = ref_rows[5]; Ref_5 = ref_rows[6]
Ref_6 = ref_rows[7]; Ref_7 = ref_rows[8]; Ref_8 = ref_rows[9]
my_title1 = unname(ref_names)
my_title  = paste(my_title1, collapse = " ")

########################### groups
# Allele pattern of Ref_0, Ref_1, Ref_2 ...: 1 = same as the chimp, -1 = different, 0 = not used
patterns = list(
  Shared  = c(1, 1, 1, 1, 1, 1, 1, 1, 1),
  African = c(1, 1, 1,-1),
  Comp_4  = c(1, 1, 1, 1,-1),
  Comp_5  = c(1, 1, 1, 1, 1,-1),
  Comp_6  = c(1, 1, 1, 1, 1, 1,-1),
  Comp_7  = c(1, 1, 1, 1, 1, 1, 1,-1),
  Comp_8  = c(1, 1, 1, 1, 1, 1, 1, 1,-1),
  MRCA    = c(1,-1,-1),
  Ref2    = c(1, 1,-1),
  Ref1    = c(1,-1, 1)
)
group_refs = c(Shared = "all references", African = ref_names[["Ref_3"]], Comp_4 = ref_names[["Ref_4"]],
               Comp_5 = ref_names[["Ref_5"]], Comp_6 = ref_names[["Ref_6"]], Comp_7 = ref_names[["Ref_7"]],
               Comp_8 = ref_names[["Ref_8"]], MRCA = paste(ref_names[["Ref_1"]], "+", ref_names[["Ref_2"]]),
               Ref2 = ref_names[["Ref_2"]], Ref1 = ref_names[["Ref_1"]])

# For every sample: number of variants where the references fit the pattern and
# the sample has allele test_sign (1 = as the chimp, -1 = different)
count_variants = function(pattern, test_sign) {
  used = which(pattern != 0)
  refs = colSums(pattern[used] * t4[ref_rows[used], , drop = FALSE])
  score = abs(refs + test_sign * t(t4))
  unname(colSums(score == length(used) + 1))
}

########################### chart: solid colour = same as the reference, pale colour = the other allele
group_colours = c(Ref1 = "#257de0", Ref2 = "#f47230", MRCA = "#00b894", African = "#f2a600", Comp_4 = "#ee7fac",
                  Comp_5 = "#008a17", Comp_6 = "#6a4ce2", Comp_7 = "#ec4647", Comp_8 = "#8a5a2b", Shared = "#b5b5b5")
pale = function(colour) {
  x = col2rgb(colour)
  rgb(t(x + (255 - x) * 0.65), maxColorValue = 255)
}

make_chart = function(results, chart_title, sample_order) {
  fig = plot_ly()
  for (g in names(group_colours)) {
    for (column in c(g, paste0("Non_", g))) {
      same = column == g
      label = if (g == "Shared") column else paste0(column, " (", if (same) "" else "not ", group_refs[[g]], ")")
      fig = add_trace(fig, type = "bar", x = results$individuals, y = results[[column]], name = label,
                      marker = list(color = if (same) group_colours[[g]] else pale(group_colours[[g]])),
                      text = paste0(results$individuals, " - ", results$famID, "<br>", label, ": ", results[[column]],
                                    " of ", results$total, " counted variants"),
                      hoverinfo = "text", textposition = "none")
    }
  }
  layout(fig, title = list(text = chart_title, font = list(size = 15)), barmode = "stack",
         plot_bgcolor = "#ffffff", margin = list(t = 90),
         xaxis = list(title = "", categoryorder = "array", categoryarray = sample_order),
         yaxis = list(title = "Variants"),
         updatemenus = list(list(type = "buttons", direction = "right", x = 0, xanchor = "left", y = 1.08,
           buttons = list(
             list(label = "Counts", method = "relayout",
                  args = list(list(barnorm = "", yaxis.title.text = "Variants", yaxis.autorange = TRUE))),
             list(label = "Percent", method = "relayout",
                  args = list(list(barnorm = "percent", yaxis.title.text = "% of counted variants", yaxis.autorange = TRUE)))))))
}

########################### run for the Major and the Minor allele
position = tped4_A[, 4]
region = paste(format(range(position), scientific = FALSE, trim = TRUE), collapse = "-")
out_dir = paste0(Path_hp, "/html/PDF")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# sample_order = NULL: make the order from these results; otherwise use the order given
run_scores = function(major_m, sample_order = NULL) {
  # Major = second allele of each sample, Minor = first allele
  allele_columns = 2 * (1:nrow(tfam4_A)) + if (major_m == "_Major") 4 else 3
  t4 <<- t(as.matrix(tped4_A[, allele_columns]))      # samples in rows, variants in columns
  dimnames(t4) <<- list(tfam4_A$V2, NULL)

  results = data.frame(individuals = tfam4_A$V2)
  for (g in names(patterns)) {
    same = if (g == "Shared") 1 else -1
    results[[g]] = count_variants(patterns[[g]], same)
    results[[paste0("Non_", g)]] = count_variants(patterns[[g]], -same)
  }
  results$total = rowSums(results[, -1])      # variants counted for this sample
  # Without the chimp: Ref_1 differs from Ref_2, and the sample is not Ref_1 (Ref1_2_t) or not Ref_2 (Ref2_1_t)
  results$Ref1_2_t = count_variants(c(0, 1,-1), -1)
  results$Ref2_1_t = count_variants(c(0,-1, 1), -1)
  results$famID = tfam4_A$V1
  # % of a group's variants where the sample matches the reference: not affected by how much data is missing
  for (g in names(patterns)) {
    called = results[[g]] + results[[paste0("Non_", g)]]
    results[[paste0(g, "_match_pct")]] = ifelse(called > 0, round(100 * results[[g]] / called, 2), NA)
  }

  if (is.null(sample_order)) {
    sample_order = levels(reorder(results$individuals, results$Ref2 - results$Ref1))
  }
  results$chart_order = match(results$individuals, sample_order)      # 1 = first bar on the left

  base_name = paste0(out_dir, "/Chimp_8_Comp_Score_CHR_", CHR, "_", region, major_m, "_same_order")
  write.csv(results, paste0(base_name, "_numbers.csv"), row.names = FALSE)

  chart = make_chart(results, paste0("Chromosome ", CHR, ", ", region, " (build 37), ", sub("_", "", major_m),
                                     " allele, ", ncol(t4), " variants, samples in Major order"),
                     sample_order)
  tmp_page = tempfile(fileext = ".html")
  htmlwidgets::saveWidget(as_widget(chart), tmp_page, title = basename(base_name))
  page = paste0(base_name, "_numbers.html")
  if (!file.copy(tmp_page, page, overwrite = TRUE)) stop("Could not save ", page, ". Is it open in another program?")
  file.remove(tmp_page)
  message("Saved: ", page)
  list(results = results, chart = chart, sample_order = sample_order)
  # keep_order = results$Ref2 - results$Ref1
  # return (keep_order)
}

major_run = run_scores("_Major")
sample_order = major_run$sample_order                    # order from the Major results
minor_run = run_scores("_Minor", sample_order)           # same order for the Minor results

# Same object names as before: results_D1 = Major, results_D = Minor
results_D1 = major_run$results
results_D  = minor_run$results
fig2N      = minor_run$chart

major_run$chart
minor_run$chart


######################################################### sample order for steps 4A and 4B
# keep_order5: place of each sample in the Major chart, in tfam4_A order (1 = first bar on the left)
keep_order5 = match(tfam4_A$V2, sample_order)
if (anyNA(keep_order5)) stop("Some samples in tfam4_A are not in sample_order.")

keep_order5
tfam4_A$V2 [ order(keep_order5) ]      # sample names, left to right in the chart


keep_order = keep_order5
Basal_ratio = keep_order5

sum_of_the_row_t4_saved = keep_order

##############
