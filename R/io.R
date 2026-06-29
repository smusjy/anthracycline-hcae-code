ensure_packages <- function(packages, stop_on_missing = TRUE) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    message("Missing R packages: ", paste(missing, collapse = ", "))
    if (stop_on_missing) {
      stop("Install missing packages before running this script.", call. = FALSE)
    }
  }
  invisible(missing)
}

require_columns <- function(data, columns, data_name = deparse(substitute(data))) {
  missing <- setdiff(columns, names(data))
  if (length(missing) > 0) {
    stop(
      data_name, " is missing required column(s): ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

read_table_auto <- function(path) {
  if (!file.exists(path)) {
    stop("Input file not found: ", path, call. = FALSE)
  }

  ext <- tolower(tools::file_ext(path))
  if (ext == "rds") {
    return(readRDS(path))
  }
  if (ext %in% c("rdata", "rda")) {
    env <- new.env(parent = emptyenv())
    objects <- load(path, envir = env)
    data_objects <- objects[vapply(objects, function(x) is.data.frame(env[[x]]), logical(1))]
    if (length(data_objects) == 0) {
      stop("No data frame found in RData file: ", path, call. = FALSE)
    }
    return(env[[data_objects[1]]])
  }
  if (ext == "csv") {
    if (requireNamespace("readr", quietly = TRUE)) {
      return(readr::read_csv(path, show_col_types = FALSE))
    }
    return(utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE))
  }
  if (ext %in% c("tsv", "txt")) {
    if (requireNamespace("readr", quietly = TRUE)) {
      return(readr::read_tsv(path, show_col_types = FALSE))
    }
    return(utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE))
  }
  if (ext %in% c("xls", "xlsx")) {
    ensure_packages("readxl")
    return(readxl::read_excel(path))
  }

  stop("Unsupported file extension: ", ext, call. = FALSE)
}

write_table <- function(data, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(data, path, row.names = FALSE, fileEncoding = "UTF-8")
  invisible(path)
}

read_reference <- function(file_name) {
  path <- path_project("data", "reference", file_name)
  read_table_auto(path)
}

read_raw <- function(...) {
  read_table_auto(path_project("data", "raw", ...))
}

message_written <- function(path) {
  message("Wrote: ", path)
}
