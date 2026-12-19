#' Internal validation helpers
#' @noRd
abort_inferpath <- function(...) {
  stop(..., call. = FALSE)
}

require_suggested <- function(package, purpose) {
  if (!requireNamespace(package, quietly = TRUE)) {
    abort_inferpath(
      "Package '", package, "' is required for ", purpose,
      ". Install it before calling this function."
    )
  }
}

assert_matrix_like <- function(x, name, require_names = TRUE) {
  if (!is.matrix(x) && !is.data.frame(x)) {
    abort_inferpath("'", name, "' must be a numeric matrix or data frame.")
  }
  x <- as.matrix(x)
  if (!is.numeric(x)) {
    abort_inferpath("'", name, "' must contain numeric values.")
  }
  if (require_names && (is.null(rownames(x)) || is.null(colnames(x)))) {
    abort_inferpath("'", name, "' must have both row names and column names.")
  }
  if (anyDuplicated(rownames(x)) || anyDuplicated(colnames(x))) {
    abort_inferpath("'", name, "' must have unique row and column names.")
  }
  x
}

assert_number <- function(x, name, lower = -Inf, upper = Inf,
                          lower_open = FALSE, upper_open = FALSE) {
  valid <- is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!valid) abort_inferpath("'", name, "' must be one finite number.")
  lower_bad <- if (lower_open) x <= lower else x < lower
  upper_bad <- if (upper_open) x >= upper else x > upper
  if (lower_bad || upper_bad) {
    abort_inferpath("'", name, "' is outside its permitted range.")
  }
  invisible(x)
}

assert_count <- function(x, name, minimum = 1L) {
  if (length(x) != 1L || is.na(x) || x < minimum || x != as.integer(x)) {
    abort_inferpath("'", name, "' must be an integer >= ", minimum, ".")
  }
  as.integer(x)
}

canonical_gene <- function(x) {
  toupper(as.character(x))
}

minmax <- function(x) {
  if (!length(x)) return(numeric())
  limits <- range(x, na.rm = TRUE)
  if (!is.finite(limits[1]) || limits[2] == limits[1]) {
    return(rep(0, length(x)))
  }
  (x - limits[1]) / (limits[2] - limits[1])
}

empty_weighted_links <- function() {
  data.frame(
    ligand = character(), target = character(), weight = numeric(),
    stringsAsFactors = FALSE
  )
}

empty_paths <- function() {
  data.frame(
    source_domain = character(), target_domain = character(),
    ligand = character(), receptor = character(), target_gene = character(),
    regulon = character(), cellchat_prob = numeric(), cellchat_pval = numeric(),
    ligand_aupr_corrected = numeric(), nichenet_weight = numeric(),
    regulon_target_ratio = numeric(), regulon_mean_auc = numeric(),
    stringsAsFactors = FALSE
  )
}

bind_rows_base <- function(x) {
  x <- x[!vapply(x, is.null, logical(1))]
  if (!length(x)) return(NULL)
  do.call(rbind, x)
}

package_version_or_na <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) return(NA_character_)
  as.character(utils::packageVersion(package))
}

sample_ids <- function(meta, sample_col = "stname") {
  if (!is.data.frame(meta)) abort_inferpath("'meta' must be a data frame.")
  ids <- if (!is.null(sample_col) && sample_col %in% names(meta)) {
    as.character(meta[[sample_col]])
  } else {
    rownames(meta)
  }
  if (is.null(ids) || anyNA(ids) || any(ids == "") || anyDuplicated(ids)) {
    abort_inferpath("Sample identifiers must be present, non-empty, and unique.")
  }
  ids
}
