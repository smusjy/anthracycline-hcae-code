calc_disproportionality <- function(a, b, c, d) {
  counts <- c(a = a, b = b, c = c, d = d)
  if (any(is.na(counts)) || any(counts < 0)) {
    stop("Counts must be non-missing and non-negative.", call. = FALSE)
  }

  ror <- ror_ci_lower <- ror_ci_upper <- NA_real_
  if (all(counts > 0)) {
    ror <- (a * d) / (b * c)
    se_log_ror <- sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    ror_ci_lower <- exp(log(ror) - 1.96 * se_log_ror)
    ror_ci_upper <- exp(log(ror) + 1.96 * se_log_ror)
  }

  prr <- prr_ci_lower <- prr_ci_upper <- NA_real_
  if (a > 0 && c > 0 && (a + b) > 0 && (c + d) > 0) {
    prr <- (a / (a + b)) / (c / (c + d))
    se_log_prr <- sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d))
    prr_ci_lower <- exp(log(prr) - 1.96 * se_log_prr)
    prr_ci_upper <- exp(log(prr) + 1.96 * se_log_prr)
  }

  total <- a + b + c + d
  expected <- ((a + b) * (a + c)) / total
  ic <- log2((a + 0.5) / (expected + 0.5))
  ic025 <- ic - 3.3 * (a + 0.5)^(-0.5) - 2 * (a + 0.5)^(-1.5)

  data.frame(
    ror = ror,
    ror_ci_lower = ror_ci_lower,
    ror_ci_upper = ror_ci_upper,
    prr = prr,
    prr_ci_lower = prr_ci_lower,
    prr_ci_upper = prr_ci_upper,
    ic = ic,
    ic025 = ic025,
    a = a,
    b = b,
    c = c,
    d = d,
    stringsAsFactors = FALSE
  )
}

positive_signals <- function(signal_table, min_cases = 3, min_ror_ci_lower = 1) {
  signal_table[
    !is.na(signal_table$ror_ci_lower) &
      signal_table$a >= min_cases &
      signal_table$ror_ci_lower > min_ror_ci_lower,
    ,
    drop = FALSE
  ]
}

add_legacy_metric_names <- function(signal_table) {
  signal_table$ROR <- signal_table$ror
  signal_table$CI_down <- signal_table$ror_ci_lower
  signal_table$CI_up <- signal_table$ror_ci_upper
  signal_table$PRR <- signal_table$prr
  signal_table$PRR_CI_down <- signal_table$prr_ci_lower
  signal_table$PRR_CI_up <- signal_table$prr_ci_upper
  signal_table$IC <- signal_table$ic
  signal_table$IC025 <- signal_table$ic025
  signal_table
}

