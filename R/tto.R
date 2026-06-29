clean_partial_date <- function(x) {
  raw <- as.character(x)
  raw[is.na(raw)] <- ""
  digits <- gsub("[^0-9]", "", raw)
  n <- nchar(digits)

  out <- data.frame(
    date = as.Date(rep(NA_character_, length(x))),
    precision = rep(NA_character_, length(x)),
    imputed = rep(FALSE, length(x)),
    stringsAsFactors = FALSE
  )

  day_idx <- n == 8
  month_idx <- n == 6

  out$date[day_idx] <- as.Date(digits[day_idx], format = "%Y%m%d")
  out$precision[day_idx] <- "day"

  out$date[month_idx] <- as.Date(paste0(digits[month_idx], "01"), format = "%Y%m%d")
  out$precision[month_idx] <- "month"
  out$imputed[month_idx] <- TRUE

  out
}

build_tto_dataset <- function(demo,
                              therapy,
                              id_col = "PRIMARYID",
                              start_col = "START_DT",
                              event_col = "EVENT_DT",
                              exposure_col = "anthracycline_exposed",
                              event_flag_col = "target_event",
                              therapy_sequence_col = NULL,
                              therapy_sequence_value = NULL,
                              keep_event_only = TRUE,
                              remove_iqr_outliers = FALSE) {
  require_columns(demo, c(id_col, event_col, exposure_col, event_flag_col), "demo")
  require_columns(therapy, c(id_col, start_col), "therapy")

  if (!is.null(therapy_sequence_col) && therapy_sequence_col %in% names(therapy)) {
    therapy <- therapy[therapy[[therapy_sequence_col]] == therapy_sequence_value, , drop = FALSE]
  }

  start_info <- clean_partial_date(therapy[[start_col]])
  therapy_clean <- cbind(therapy, start_info)
  names(therapy_clean)[(ncol(therapy_clean) - 2):ncol(therapy_clean)] <-
    c("START_DT_clean", "START_DT_precision", "START_DT_imputed")
  therapy_clean <- therapy_clean[!is.na(therapy_clean$START_DT_clean), , drop = FALSE]

  therapy_first <- aggregate(
    START_DT_clean ~ .id,
    data = data.frame(.id = therapy_clean[[id_col]], START_DT_clean = therapy_clean$START_DT_clean),
    FUN = min
  )
  names(therapy_first)[1] <- id_col

  start_imputed <- aggregate(
    START_DT_imputed ~ .id,
    data = data.frame(.id = therapy_clean[[id_col]], START_DT_imputed = therapy_clean$START_DT_imputed),
    FUN = any
  )
  names(start_imputed)[1] <- id_col
  therapy_first <- merge(therapy_first, start_imputed, by = id_col, all.x = TRUE)

  event_info <- clean_partial_date(demo[[event_col]])
  demo_clean <- cbind(demo, event_info)
  names(demo_clean)[(ncol(demo_clean) - 2):ncol(demo_clean)] <-
    c("EVENT_DT_clean", "EVENT_DT_precision", "EVENT_DT_imputed")
  demo_clean <- demo_clean[!is.na(demo_clean$EVENT_DT_clean), , drop = FALSE]

  keep_cols <- unique(c(id_col, "EVENT_DT_clean", "EVENT_DT_imputed", exposure_col, event_flag_col, "SEX", "AGE"))
  keep_cols <- keep_cols[keep_cols %in% names(demo_clean)]
  final <- merge(therapy_first, demo_clean[, keep_cols, drop = FALSE], by = id_col)
  final$TTO <- as.numeric(final$EVENT_DT_clean - final$START_DT_clean)
  final <- final[!is.na(final$TTO) & final$TTO >= 0, , drop = FALSE]

  if (keep_event_only) {
    final <- final[final[[event_flag_col]] == 1, , drop = FALSE]
  }

  final$any_date_imputed <- final$START_DT_imputed | final$EVENT_DT_imputed

  if (remove_iqr_outliers) {
    q <- stats::quantile(final$TTO, probs = c(0.25, 0.75), na.rm = TRUE)
    iqr <- q[2] - q[1]
    final <- final[final$TTO >= q[1] - 1.5 * iqr & final$TTO <= q[2] + 1.5 * iqr, , drop = FALSE]
  }

  final
}

add_age_group <- function(data, age_col = "AGE") {
  require_columns(data, age_col, "data")
  age <- suppressWarnings(as.numeric(data[[age_col]]))
  data$age_group <- cut(
    age,
    breaks = c(-Inf, 39, 59, Inf),
    labels = c("<=39", "40-59", ">=60"),
    right = TRUE
  )
  data
}

attach_generic_drug_names <- function(tto_data,
                                      drug,
                                      dictionary,
                                      id_col = "PRIMARYID",
                                      drug_name_col = "DRUGNAME",
                                      dictionary_name_col = "drug_name",
                                      generic_col = "generic_name") {
  require_columns(tto_data, id_col, "tto_data")
  require_columns(drug, c(id_col, drug_name_col), "drug")
  require_columns(dictionary, c(dictionary_name_col, generic_col), "dictionary")

  drug$.drug_name_norm <- normalize_text(drug[[drug_name_col]])
  dictionary$.drug_name_norm <- normalize_text(dictionary[[dictionary_name_col]])
  matched <- merge(
    drug[, c(id_col, ".drug_name_norm"), drop = FALSE],
    dictionary[, c(".drug_name_norm", generic_col), drop = FALSE],
    by = ".drug_name_norm"
  )
  matched <- unique(matched[, c(id_col, generic_col), drop = FALSE])
  aggregated <- aggregate(
    matched[[generic_col]],
    by = list(id = matched[[id_col]]),
    FUN = function(x) paste(sort(unique(x)), collapse = ", ")
  )
  names(aggregated) <- c(id_col, "Drug")
  merge(tto_data, aggregated, by = id_col, all.x = TRUE)
}

summarize_tto <- function(data, group_col) {
  require_columns(data, c("TTO", group_col), "data")
  groups <- sort(unique(stats::na.omit(as.character(data[[group_col]]))))
  do.call(rbind, lapply(groups, function(g) {
    values <- data$TTO[as.character(data[[group_col]]) == g]
    q <- stats::quantile(values, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
    data.frame(
      group = g,
      n = sum(!is.na(values)),
      q1 = unname(q[1]),
      median = unname(q[2]),
      q3 = unname(q[3]),
      stringsAsFactors = FALSE
    )
  }))
}

pairwise_tto_wilcox <- function(data, group_col, p_adjust_method = "BH") {
  require_columns(data, c("TTO", group_col), "data")
  keep <- !is.na(data$TTO) & !is.na(data[[group_col]])
  data <- data[keep, , drop = FALSE]
  test <- stats::pairwise.wilcox.test(
    x = data$TTO,
    g = data[[group_col]],
    p.adjust.method = p_adjust_method
  )
  as.data.frame(as.table(test$p.value), stringsAsFactors = FALSE)
}

