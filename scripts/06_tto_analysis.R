args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else getwd()
source(file.path(script_dir, "_common.R"))

demo <- read_raw("faers", "demo_oncology.rds")
drug <- read_raw("faers", "drug_oncology.rds")
reaction <- read_raw("faers", "reaction_oncology.rds")
therapy <- read_raw("faers", "therapy_oncology.rds")

drug_dictionary <- read_reference("drug_dictionary.csv")
pt_list <- read_reference("hcae_pt_list.csv")

exposed_ids <- get_exposed_ids_by_name(
  drug = drug,
  dictionary = drug_dictionary,
  id_col = "PRIMARYID",
  drug_name_col = "DRUGNAME",
  dictionary_name_col = "drug_name",
  role_col = "ROLE_COD",
  role_values = c("PS", "Primary Suspect")
)
demo <- mark_records(demo, exposed_ids, "PRIMARYID", "anthracycline_exposed")

event_ids <- get_event_ids_by_pt(reaction, pt_list$PT, id_col = "PRIMARYID", pt_col = "PT")
demo <- mark_records(demo, event_ids, "PRIMARYID", "target_event")

tto <- build_tto_dataset(
  demo = demo,
  therapy = therapy,
  id_col = "PRIMARYID",
  start_col = "START_DT",
  event_col = "EVENT_DT",
  exposure_col = "anthracycline_exposed",
  event_flag_col = "target_event",
  therapy_sequence_col = "DSG_DRUG_SEQ",
  therapy_sequence_value = "1",
  keep_event_only = TRUE,
  remove_iqr_outliers = FALSE
)

tto <- attach_generic_drug_names(
  tto_data = tto,
  drug = drug,
  dictionary = drug_dictionary,
  id_col = "PRIMARYID",
  drug_name_col = "DRUGNAME",
  dictionary_name_col = "drug_name",
  generic_col = "generic_name"
)
tto <- add_age_group(tto, age_col = "AGE")

primary_path <- path_project("results", "tables", "tto_primary.csv")
precise_path <- path_project("results", "tables", "tto_precise_date_sensitivity.csv")
summary_path <- path_project("results", "tables", "tto_summary_tables.csv")

write_table(tto, primary_path)
write_table(tto[!tto$any_date_imputed, , drop = FALSE], precise_path)

summary_tables <- rbind(
  cbind(comparison = "anthracycline_exposed", summarize_tto(tto, "anthracycline_exposed")),
  cbind(comparison = "sex", summarize_tto(tto[tto$anthracycline_exposed == 1, , drop = FALSE], "SEX")),
  cbind(comparison = "age_group", summarize_tto(tto[tto$anthracycline_exposed == 1, , drop = FALSE], "age_group")),
  cbind(comparison = "drug", summarize_tto(tto[tto$anthracycline_exposed == 1 & !is.na(tto$Drug), , drop = FALSE], "Drug"))
)
write_table(summary_tables, summary_path)

message_written(primary_path)
message_written(precise_path)
message_written(summary_path)
