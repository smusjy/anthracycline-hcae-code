script_dir <- if (exists("script_dir", inherits = FALSE)) {
  script_dir
} else {
  args <- commandArgs(FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else getwd()
}

root <- file.path(script_dir, "..")
options(anthracycline_project_root = root)

source(file.path(root, "R", "project.R"))
source(file.path(root, "R", "io.R"))
source(file.path(root, "R", "signal_metrics.R"))
source(file.path(root, "R", "pharmacovigilance.R"))
source(file.path(root, "R", "tto.R"))
source(file.path(root, "R", "plotting.R"))
source(file.path(root, "R", "clinical.R"))
source(file.path(root, "R", "transcriptomics.R"))

options(stringsAsFactors = FALSE)
