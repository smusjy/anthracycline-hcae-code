args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else getwd()
source(file.path(script_dir, "_common.R"))

clinical_path <- path_project("data", "raw", "clinical", "coagulation_wide.csv")

if (!file.exists(clinical_path)) {
  message("Clinical coagulation input was not found: ", clinical_path)
  message("Expected columns include patient_id, ATIII_before, ATIII_after, PTA_before, PTA_after.")
  quit(save = "no", status = 0)
}

clinical <- read_table_auto(clinical_path)
require_columns(
  clinical,
  c("patient_id", "ATIII_before", "ATIII_after", "PTA_before", "PTA_after"),
  "clinical"
)

clinical$ATIII_status_before <- classify_at3(clinical$ATIII_before)
clinical$ATIII_status_after <- classify_at3(clinical$ATIII_after)
clinical$PTA_status_before <- classify_pta(clinical$PTA_before)
clinical$PTA_status_after <- classify_pta(clinical$PTA_after)

clinical$ATIII_transition <- transition_to_hypercoagulability(
  clinical$ATIII_status_before,
  clinical$ATIII_status_after
)
clinical$PTA_transition <- transition_to_hypercoagulability(
  clinical$PTA_status_before,
  clinical$PTA_status_after
)

write_table(clinical, path_project("results", "tables", "clinical_coagulation_classified.csv"))
write_table(
  summarize_status_counts(clinical, "ATIII_status_before"),
  path_project("results", "tables", "clinical_atIII_before_counts.csv")
)
write_table(
  summarize_status_counts(clinical, "ATIII_status_after"),
  path_project("results", "tables", "clinical_atIII_after_counts.csv")
)
write_table(
  summarize_status_counts(clinical, "PTA_status_before"),
  path_project("results", "tables", "clinical_pta_before_counts.csv")
)
write_table(
  summarize_status_counts(clinical, "PTA_status_after"),
  path_project("results", "tables", "clinical_pta_after_counts.csv")
)
