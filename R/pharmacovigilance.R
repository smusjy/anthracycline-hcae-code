normalize_text <- function(x) {
  trimws(tolower(as.character(x)))
}

filter_role <- function(data, role_col = NULL, role_values = NULL) {
  if (is.null(role_col) || is.null(role_values) || !(role_col %in% names(data))) {
    return(data)
  }
  data[data[[role_col]] %in% role_values, , drop = FALSE]
}

get_exposed_ids_by_name <- function(drug,
                                    dictionary,
                                    id_col,
                                    drug_name_col,
                                    dictionary_name_col = "drug_name",
                                    role_col = NULL,
                                    role_values = NULL) {
  require_columns(drug, c(id_col, drug_name_col), "drug")
  require_columns(dictionary, dictionary_name_col, "dictionary")

  drug <- filter_role(drug, role_col, role_values)
  drug_names <- normalize_text(drug[[drug_name_col]])
  target_names <- normalize_text(dictionary[[dictionary_name_col]])

  unique(drug[[id_col]][drug_names %in% target_names])
}

get_exposed_ids_by_product <- function(drug,
                                       dictionary,
                                       id_col,
                                       product_col,
                                       dictionary_product_col = "medicinal_prod_id",
                                       role_col = NULL,
                                       role_values = NULL) {
  require_columns(drug, c(id_col, product_col), "drug")
  require_columns(dictionary, dictionary_product_col, "dictionary")

  drug <- filter_role(drug, role_col, role_values)
  product_ids <- as.character(drug[[product_col]])
  target_ids <- as.character(dictionary[[dictionary_product_col]])

  unique(drug[[id_col]][product_ids %in% target_ids])
}

mark_records <- function(demo, ids, id_col, flag_col) {
  require_columns(demo, id_col, "demo")
  demo[[flag_col]] <- as.integer(demo[[id_col]] %in% unique(ids))
  demo
}

get_event_ids_by_pt <- function(reaction, pt_values, id_col, pt_col) {
  require_columns(reaction, c(id_col, pt_col), "reaction")
  unique(reaction[[id_col]][reaction[[pt_col]] %in% pt_values])
}

get_event_ids_by_meddra <- function(adr, meddra_ids, id_col, meddra_col = "MedDRA_Id") {
  require_columns(adr, c(id_col, meddra_col), "adr")
  unique(adr[[id_col]][as.character(adr[[meddra_col]]) %in% as.character(meddra_ids)])
}

compute_pt_disproportionality <- function(demo,
                                          reaction,
                                          pt_list,
                                          id_col,
                                          reaction_pt_col,
                                          exposure_col,
                                          pt_col = "PT",
                                          comparator_col = NULL,
                                          comparator_value = 0) {
  require_columns(demo, c(id_col, exposure_col), "demo")
  require_columns(reaction, c(id_col, reaction_pt_col), "reaction")
  require_columns(pt_list, pt_col, "pt_list")

  ids <- demo[[id_col]]
  exposed <- demo[[exposure_col]] == 1
  if (is.null(comparator_col)) {
    comparator <- !exposed
  } else {
    require_columns(demo, comparator_col, "demo")
    comparator <- demo[[comparator_col]] == comparator_value
  }

  pts <- unique(stats::na.omit(as.character(pt_list[[pt_col]])))
  rows <- lapply(pts, function(pt) {
    event_ids <- get_event_ids_by_pt(reaction, pt, id_col, reaction_pt_col)
    event <- ids %in% event_ids

    metrics <- calc_disproportionality(
      a = sum(exposed & event, na.rm = TRUE),
      b = sum(exposed & !event, na.rm = TRUE),
      c = sum(comparator & event, na.rm = TRUE),
      d = sum(comparator & !event, na.rm = TRUE)
    )

    cbind(data.frame(PT = pt, stringsAsFactors = FALSE), metrics)
  })

  add_legacy_metric_names(do.call(rbind, rows))
}

compute_pt_disproportionality_meddra <- function(demo,
                                                 adr,
                                                 pt_map,
                                                 id_col,
                                                 exposure_col,
                                                 meddra_col = "MedDRA_Id",
                                                 pt_col = "PT",
                                                 comparator_col = NULL,
                                                 comparator_value = 0) {
  require_columns(demo, c(id_col, exposure_col), "demo")
  require_columns(adr, c(id_col, meddra_col), "adr")
  require_columns(pt_map, c(meddra_col, pt_col), "pt_map")

  ids <- demo[[id_col]]
  exposed <- demo[[exposure_col]] == 1
  if (is.null(comparator_col)) {
    comparator <- !exposed
  } else {
    require_columns(demo, comparator_col, "demo")
    comparator <- demo[[comparator_col]] == comparator_value
  }

  pts <- unique(stats::na.omit(as.character(pt_map[[pt_col]])))
  rows <- lapply(pts, function(pt) {
    meddra_ids <- unique(pt_map[[meddra_col]][pt_map[[pt_col]] == pt])
    event_ids <- get_event_ids_by_meddra(adr, meddra_ids, id_col, meddra_col)
    event <- ids %in% event_ids

    metrics <- calc_disproportionality(
      a = sum(exposed & event, na.rm = TRUE),
      b = sum(exposed & !event, na.rm = TRUE),
      c = sum(comparator & event, na.rm = TRUE),
      d = sum(comparator & !event, na.rm = TRUE)
    )

    cbind(data.frame(PT = pt, stringsAsFactors = FALSE), metrics)
  })

  add_legacy_metric_names(do.call(rbind, rows))
}

merge_common_signals <- function(left, right, by = "PT", left_name = "FAERS", right_name = "VigiBase") {
  common <- intersect(left[[by]], right[[by]])
  merged <- merge(
    left[left[[by]] %in% common, , drop = FALSE],
    right[right[[by]] %in% common, , drop = FALSE],
    by = by,
    suffixes = c(paste0("_", left_name), paste0("_", right_name))
  )
  merged[order(merged[[by]]), , drop = FALSE]
}

compute_drug_subgroup_by_name <- function(demo,
                                          drug,
                                          reaction,
                                          dictionary,
                                          pt_list,
                                          id_col,
                                          drug_name_col,
                                          reaction_pt_col,
                                          overall_exposure_col,
                                          generic_col = "generic_name",
                                          dictionary_name_col = "drug_name",
                                          role_col = NULL,
                                          role_values = NULL) {
  require_columns(dictionary, c(dictionary_name_col, generic_col), "dictionary")
  generic_names <- sort(unique(stats::na.omit(dictionary[[generic_col]])))

  do.call(rbind, lapply(generic_names, function(generic_name) {
    subset_dictionary <- dictionary[dictionary[[generic_col]] == generic_name, , drop = FALSE]
    ids <- get_exposed_ids_by_name(
      drug = drug,
      dictionary = subset_dictionary,
      id_col = id_col,
      drug_name_col = drug_name_col,
      dictionary_name_col = dictionary_name_col,
      role_col = role_col,
      role_values = role_values
    )
    demo_sub <- mark_records(demo, ids, id_col, "drug_exposed")
    out <- compute_pt_disproportionality(
      demo = demo_sub,
      reaction = reaction,
      pt_list = pt_list,
      id_col = id_col,
      reaction_pt_col = reaction_pt_col,
      exposure_col = "drug_exposed",
      comparator_col = overall_exposure_col,
      comparator_value = 0
    )
    cbind(data.frame(generic_name = generic_name, stringsAsFactors = FALSE), out)
  }))
}

compute_drug_subgroup_by_product <- function(demo,
                                             drug,
                                             adr,
                                             dictionary,
                                             pt_map,
                                             id_col,
                                             product_col,
                                             overall_exposure_col,
                                             generic_col = "generic_name",
                                             dictionary_product_col = "medicinal_prod_id",
                                             role_col = NULL,
                                             role_values = NULL) {
  require_columns(dictionary, c(dictionary_product_col, generic_col), "dictionary")
  generic_names <- sort(unique(stats::na.omit(dictionary[[generic_col]])))

  do.call(rbind, lapply(generic_names, function(generic_name) {
    subset_dictionary <- dictionary[dictionary[[generic_col]] == generic_name, , drop = FALSE]
    ids <- get_exposed_ids_by_product(
      drug = drug,
      dictionary = subset_dictionary,
      id_col = id_col,
      product_col = product_col,
      dictionary_product_col = dictionary_product_col,
      role_col = role_col,
      role_values = role_values
    )
    demo_sub <- mark_records(demo, ids, id_col, "drug_exposed")
    out <- compute_pt_disproportionality_meddra(
      demo = demo_sub,
      adr = adr,
      pt_map = pt_map,
      id_col = id_col,
      exposure_col = "drug_exposed",
      comparator_col = overall_exposure_col,
      comparator_value = 0
    )
    cbind(data.frame(generic_name = generic_name, stringsAsFactors = FALSE), out)
  }))
}

filter_by_indication_terms <- function(demo,
                                       indication,
                                       terms,
                                       id_col,
                                       indication_col) {
  require_columns(demo, id_col, "demo")
  require_columns(indication, c(id_col, indication_col), "indication")

  ids <- unique(indication[[id_col]][indication[[indication_col]] %in% terms])
  demo[demo[[id_col]] %in% ids, , drop = FALSE]
}

