args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else getwd()
source(file.path(script_dir, "_common.R"))

ensure_packages(c("readr", "readxl"), stop_on_missing = FALSE)

demo <- read_raw("faers", "demo_oncology.rds")
drug <- read_raw("faers", "drug_oncology.rds")
reaction <- read_raw("faers", "reaction_oncology.rds")

drug_dictionary <- read_reference("drug_dictionary.csv")
pt_list <- read_reference("coagulation_pt_list.csv")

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

signals <- compute_pt_disproportionality(
  demo = demo,
  reaction = reaction,
  pt_list = pt_list,
  id_col = "PRIMARYID",
  reaction_pt_col = "PT",
  exposure_col = "anthracycline_exposed"
)

all_path <- path_project("results", "tables", "faers_pt_all_anthracycline_coagulation.csv")
positive_path <- path_project("results", "tables", "faers_pt_positive_anthracycline_coagulation.csv")

write_table(signals, all_path)
write_table(positive_signals(signals), positive_path)

message_written(all_path)
message_written(positive_path)
