args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else getwd()
source(file.path(script_dir, "_common.R"))

ensure_packages(c("readr", "readxl"), stop_on_missing = FALSE)

demo <- read_raw("vigibase", "demo_oncology.rds")
drug <- read_raw("vigibase", "drug_oncology.rds")
adr <- read_raw("vigibase", "adr_oncology.rds")

drug_dictionary <- read_reference("vigibase_drug_dictionary.csv")
pt_list <- read_reference("coagulation_pt_list.csv")
meddra_map <- read_reference("meddra_pt_map.csv")
pt_map <- meddra_map[meddra_map$PT %in% pt_list$PT, , drop = FALSE]

exposed_ids <- get_exposed_ids_by_product(
  drug = drug,
  dictionary = drug_dictionary,
  id_col = "UMCReportId",
  product_col = "MedicinalProd_Id",
  dictionary_product_col = "medicinal_prod_id",
  role_col = "Basis",
  role_values = "Suspect"
)

demo <- mark_records(demo, exposed_ids, "UMCReportId", "anthracycline_exposed")

signals <- compute_pt_disproportionality_meddra(
  demo = demo,
  adr = adr,
  pt_map = pt_map,
  id_col = "UMCReportId",
  exposure_col = "anthracycline_exposed",
  meddra_col = "MedDRA_Id",
  pt_col = "PT"
)

all_path <- path_project("results", "tables", "vigibase_pt_all_anthracycline_coagulation.csv")
positive_path <- path_project("results", "tables", "vigibase_pt_positive_anthracycline_coagulation.csv")

write_table(signals, all_path)
write_table(positive_signals(signals), positive_path)

message_written(all_path)
message_written(positive_path)
