safe_normalize <- function(path, mustWork = FALSE) {
  tryCatch(
    normalizePath(path, mustWork = mustWork),
    error = function(e) path,
    warning = function(w) path
  )
}

project_root <- function(start = NULL) {
  if (!is.null(getOption("anthracycline_project_root"))) {
    return(getOption("anthracycline_project_root"))
  }

  if (is.null(start)) {
    args <- commandArgs(FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    if (length(file_arg) > 0) {
      start <- dirname(sub("^--file=", "", file_arg[1]))
    } else {
      start <- getwd()
    }
  }

  current <- start
  repeat {
    if (file.exists(file.path(current, "README.md")) && dir.exists(file.path(current, "R"))) {
      return(current)
    }
    parent <- dirname(current)
    if (identical(parent, current)) {
      stop("Could not locate project root. Run scripts from the repository or set options(anthracycline_project_root = ...).")
    }
    current <- parent
  }
}

path_project <- function(...) {
  file.path(project_root(), ...)
}

source_project <- function(files) {
  invisible(lapply(file.path(project_root(), files), source))
}
