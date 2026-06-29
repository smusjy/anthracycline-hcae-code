args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else getwd()
source(file.path(script_dir, "_common.R"))

faers <- read_table_auto(path_project("results", "tables", "faers_pt_positive_anthracycline_coagulation.csv"))
vigibase <- read_table_auto(path_project("results", "tables", "vigibase_pt_positive_anthracycline_coagulation.csv"))

common <- merge_common_signals(faers, vigibase, by = "PT", left_name = "FAERS", right_name = "VigiBase")

out_path <- path_project("results", "tables", "common_pt_faers_vigibase.csv")
write_table(common, out_path)
message_written(out_path)
