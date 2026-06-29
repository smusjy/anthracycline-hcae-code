args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else getwd()
source(file.path(script_dir, "_common.R"))

core_packages <- c("dplyr", "readr", "readxl", "ggplot2", "survival", "survminer")
optional_packages <- c("rstatix", "GSVA", "fgsea", "DESeq2")

missing_core <- ensure_packages(core_packages, stop_on_missing = FALSE)
missing_optional <- ensure_packages(optional_packages, stop_on_missing = FALSE)

message("Project root: ", project_root())
if (length(missing_core) == 0) {
  message("Core package check passed.")
} else {
  message("Install missing core packages before running the main scripts.")
}

if (length(missing_optional) > 0) {
  message("Optional packages not installed: ", paste(missing_optional, collapse = ", "))
}

message("R version: ", R.version.string)
