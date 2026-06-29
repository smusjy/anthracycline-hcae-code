args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else getwd()
source(file.path(script_dir, "_common.R"))

pt_list <- read_reference("hcae_pt_list.csv")

faers_demo <- read_raw("faers", "demo_oncology.rds")
faers_drug <- read_raw("faers", "drug_oncology.rds")
faers_reaction <- read_raw("faers", "reaction_oncology.rds")
faers_dictionary <- read_reference("drug_dictionary.csv")

faers_exposed_ids <- get_exposed_ids_by_name(
  faers_drug,
  faers_dictionary,
  id_col = "PRIMARYID",
  drug_name_col = "DRUGNAME",
  dictionary_name_col = "drug_name",
  role_col = "ROLE_COD",
  role_values = c("PS", "Primary Suspect")
)
faers_demo <- mark_records(faers_demo, faers_exposed_ids, "PRIMARYID", "anthracycline_exposed")

faers_drug_signals <- compute_drug_subgroup_by_name(
  demo = faers_demo,
  drug = faers_drug,
  reaction = faers_reaction,
  dictionary = faers_dictionary,
  pt_list = pt_list,
  id_col = "PRIMARYID",
  drug_name_col = "DRUGNAME",
  reaction_pt_col = "PT",
  overall_exposure_col = "anthracycline_exposed",
  role_col = "ROLE_COD",
  role_values = c("PS", "Primary Suspect")
)

faers_path <- path_project("results", "tables", "faers_drug_subgroup_signals.csv")
write_table(faers_drug_signals, faers_path)
message_written(faers_path)

vigibase_demo <- read_raw("vigibase", "demo_oncology.rds")
vigibase_drug <- read_raw("vigibase", "drug_oncology.rds")
vigibase_adr <- read_raw("vigibase", "adr_oncology.rds")
vigibase_dictionary <- read_reference("vigibase_drug_dictionary.csv")
meddra_map <- read_reference("meddra_pt_map.csv")
pt_map <- meddra_map[meddra_map$PT %in% pt_list$PT, , drop = FALSE]

vigibase_exposed_ids <- get_exposed_ids_by_product(
  vigibase_drug,
  vigibase_dictionary,
  id_col = "UMCReportId",
  product_col = "MedicinalProd_Id",
  dictionary_product_col = "medicinal_prod_id",
  role_col = "Basis",
  role_values = "Suspect"
)
vigibase_demo <- mark_records(vigibase_demo, vigibase_exposed_ids, "UMCReportId", "anthracycline_exposed")

vigibase_drug_signals <- compute_drug_subgroup_by_product(
  demo = vigibase_demo,
  drug = vigibase_drug,
  adr = vigibase_adr,
  dictionary = vigibase_dictionary,
  pt_map = pt_map,
  id_col = "UMCReportId",
  product_col = "MedicinalProd_Id",
  overall_exposure_col = "anthracycline_exposed",
  role_col = "Basis",
  role_values = "Suspect"
)

vigibase_path <- path_project("results", "tables", "vigibase_drug_subgroup_signals.csv")
write_table(vigibase_drug_signals, vigibase_path)
message_written(vigibase_path)
