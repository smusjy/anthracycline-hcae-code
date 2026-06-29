args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else getwd()
source(file.path(script_dir, "_common.R"))

tto <- read_table_auto(path_project("results", "tables", "tto_primary.csv"))

tto$anthracycline_group <- factor(
  tto$anthracycline_exposed,
  levels = c(1, 0),
  labels = c("With anthracyclines", "Without anthracyclines")
)

plot_tto_curve(
  tto,
  group_col = "anthracycline_group",
  output_file = path_project("results", "figures", "figure3a_tto_anthracycline.pdf")
)

anthracycline_tto <- tto[tto$anthracycline_exposed == 1, , drop = FALSE]

if ("SEX" %in% names(anthracycline_tto)) {
  plot_tto_curve(
    anthracycline_tto,
    group_col = "SEX",
    output_file = path_project("results", "figures", "figure3b_tto_sex.pdf")
  )
}

if ("age_group" %in% names(anthracycline_tto)) {
  plot_tto_curve(
    anthracycline_tto,
    group_col = "age_group",
    output_file = path_project("results", "figures", "figure3c_tto_age.pdf")
  )
}

if ("Drug" %in% names(anthracycline_tto)) {
  drug_tto <- anthracycline_tto[!is.na(anthracycline_tto$Drug), , drop = FALSE]
  drug_counts <- table(drug_tto$Drug)
  keep <- names(drug_counts[drug_counts >= 3])
  drug_tto <- drug_tto[drug_tto$Drug %in% keep, , drop = FALSE]
  if (nrow(drug_tto) > 0) {
    plot_tto_curve(
      drug_tto,
      group_col = "Drug",
      output_file = path_project("results", "figures", "figure3d_tto_drug.pdf")
    )
  }
}
