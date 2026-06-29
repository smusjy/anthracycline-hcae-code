args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else getwd()
source(file.path(script_dir, "_common.R"))

run_faers_tumor_subgroups <- function() {
  demo <- read_raw("faers", "demo_oncology.rds")
  drug <- read_raw("faers", "drug_oncology.rds")
  reaction <- read_raw("faers", "reaction_oncology.rds")
  indication <- read_raw("faers", "indication_oncology.rds")
  drug_dictionary <- read_reference("drug_dictionary.csv")
  pt_list <- read_reference("hcae_pt_list.csv")
  indication_class <- read_reference("indication_classification.csv")
  indication_class <- indication_class[indication_class$database == "FAERS", , drop = FALSE]

  exposed_ids <- get_exposed_ids_by_name(
    drug,
    drug_dictionary,
    id_col = "PRIMARYID",
    drug_name_col = "DRUGNAME",
    dictionary_name_col = "drug_name",
    role_col = "ROLE_COD",
    role_values = c("PS", "Primary Suspect")
  )
  demo <- mark_records(demo, exposed_ids, "PRIMARYID", "anthracycline_exposed")

  classes <- sort(unique(indication_class$classification))
  do.call(rbind, lapply(classes, function(class_name) {
    terms <- indication_class$indication[indication_class$classification == class_name]
    demo_sub <- filter_by_indication_terms(
      demo,
      indication,
      terms = terms,
      id_col = "PRIMARYID",
      indication_col = "INDI_PT"
    )
    reaction_sub <- reaction[reaction$PRIMARYID %in% demo_sub$PRIMARYID, , drop = FALSE]

    signals <- compute_pt_disproportionality(
      demo = demo_sub,
      reaction = reaction_sub,
      pt_list = pt_list,
      id_col = "PRIMARYID",
      reaction_pt_col = "PT",
      exposure_col = "anthracycline_exposed"
    )
    cbind(data.frame(database = "FAERS", classification = class_name, stringsAsFactors = FALSE), signals)
  }))
}

run_vigibase_tumor_subgroups <- function() {
  demo <- read_raw("vigibase", "demo_oncology.rds")
  drug <- read_raw("vigibase", "drug_oncology.rds")
  adr <- read_raw("vigibase", "adr_oncology.rds")
  indication <- read_raw("vigibase", "indication_oncology.rds")
  drug_dictionary <- read_reference("vigibase_drug_dictionary.csv")
  pt_list <- read_reference("hcae_pt_list.csv")
  meddra_map <- read_reference("meddra_pt_map.csv")
  pt_map <- meddra_map[meddra_map$PT %in% pt_list$PT, , drop = FALSE]
  indication_class <- read_reference("indication_classification.csv")
  indication_class <- indication_class[indication_class$database == "VigiBase", , drop = FALSE]

  exposed_ids <- get_exposed_ids_by_product(
    drug,
    drug_dictionary,
    id_col = "UMCReportId",
    product_col = "MedicinalProd_Id",
    dictionary_product_col = "medicinal_prod_id",
    role_col = "Basis",
    role_values = "Suspect"
  )
  demo <- mark_records(demo, exposed_ids, "UMCReportId", "anthracycline_exposed")

  classes <- sort(unique(indication_class$classification))
  do.call(rbind, lapply(classes, function(class_name) {
    terms <- indication_class$indication[indication_class$classification == class_name]
    demo_sub <- filter_by_indication_terms(
      demo,
      indication,
      terms = terms,
      id_col = "UMCReportId",
      indication_col = "Indication"
    )
    adr_sub <- adr[adr$UMCReportId %in% demo_sub$UMCReportId, , drop = FALSE]

    signals <- compute_pt_disproportionality_meddra(
      demo = demo_sub,
      adr = adr_sub,
      pt_map = pt_map,
      id_col = "UMCReportId",
      exposure_col = "anthracycline_exposed"
    )
    cbind(data.frame(database = "VigiBase", classification = class_name, stringsAsFactors = FALSE), signals)
  }))
}

faers <- run_faers_tumor_subgroups()
vigibase <- run_vigibase_tumor_subgroups()
out <- rbind(faers, vigibase)

out_path <- path_project("results", "tables", "tumor_subgroup_signals.csv")
write_table(out, out_path)
message_written(out_path)
