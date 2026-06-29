classify_at3 <- function(x) {
  out <- rep(NA_character_, length(x))
  out[x < 80] <- "Hypercoagulability"
  out[x >= 80 & x <= 120] <- "Normal"
  out[x > 120] <- "Hypocoagulability"
  out
}

classify_pta <- function(x) {
  out <- rep(NA_character_, length(x))
  out[x > 100] <- "Hypercoagulability"
  out[x >= 75 & x <= 100] <- "Normal"
  out[x < 75] <- "Hypocoagulability"
  out
}

transition_to_hypercoagulability <- function(before, after) {
  out <- rep("Status maintained", length(before))
  out[before != "Hypercoagulability" & after == "Hypercoagulability"] <- "Trend toward hypercoagulability"
  out[before == "Hypercoagulability" & after != "Hypercoagulability"] <- "Resolution of hypercoagulability"
  out[is.na(before) | is.na(after)] <- NA_character_
  out
}

summarize_status_counts <- function(data, status_col, group_col = NULL) {
  require_columns(data, status_col, "data")
  if (is.null(group_col)) {
    return(as.data.frame(table(status = data[[status_col]]), stringsAsFactors = FALSE))
  }
  require_columns(data, group_col, "data")
  as.data.frame(table(group = data[[group_col]], status = data[[status_col]]), stringsAsFactors = FALSE)
}

