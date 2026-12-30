# Shared helpers for all 11 analyses in `jaspFrequenciesNg` (Classical + Bayesian).

.vovk_sellke_mpr <- function(p) {
  jaspBayesNg::jb_vovk_sellke_mpr(p)
}

.disp <- function(data, col) {
  out <- tryCatch(data$display_name(col), error = function(e) as.character(col)[1L])
  if (is.character(out) && length(out) == 1L && startsWith(out, "jasp_enc_hex_")) {
    dec <- jaspNg::decode_jasp_token(out)
    if (!is.null(dec) && nzchar(dec)) return(dec)
  }
  out
}

.bt <- function(x) {
  paste0("`", gsub("`", "", x, fixed = TRUE), "`")
}

.parse_formula_num <- function(val, default = NA_real_, name = "value") {
  jaspNg::jasp_parse_formula_num(val, default = default, name = name)
}

.raw_formula_str <- function(val, parsed_num) {
  jaspNg::jasp_raw_formula_str(val, parsed_num)
}

.recode_bf <- function(bf10, bf_type = "BF10", log_bf10 = NULL) {
  jaspBayesNg::jb_recode_bf(bf10, bf_type, log_bf10 = log_bf10)
}

.bf_col_label <- function(bf_type = "BF10", alternative = "twoSided") {
  jaspBayesNg::jb_bf_header(bf_type = bf_type, alternative = alternative)
}

.norm_seed <- function(set_seed, seed) {
  if (!isTRUE(set_seed)) return(NULL)
  s <- suppressWarnings(as.integer(seed)[1L])
  if (is.finite(s)) s else NULL
}

.parse_layers <- function(raw) {
  val <- jaspNg::jasp_unwrap_qml(raw)
  out <- list()
  if (is.null(val) || length(val) == 0L) return(out)
  if (is.character(val)) {
    vars <- val[nzchar(val)]
    if (length(vars) > 0L) {
      for (i in seq_along(vars)) {
        out[[length(out) + 1L]] <- list(name = paste0("Layer ", i), variables = vars[i])
      }
    }
    return(out)
  }
  if (is.list(val)) {
    for (i in seq_along(val)) {
      el <- jaspNg::jasp_unwrap_qml(val[[i]])
      if (is.list(el) && "variables" %in% names(el)) {
        vars <- as.character(unlist(jaspNg::jasp_unwrap_qml_recursive(el$variables), use.names = FALSE))
        vars <- vars[!is.na(vars) & nzchar(vars)]
        nm <- as.character(jaspNg::jasp_unwrap_scalar(el$name) %||% paste0("Layer ", i))[1L]
        if (length(vars) > 0L) {
          out[[length(out) + 1L]] <- list(name = nm, variables = vars)
        }
      } else {
        vars <- as.character(unlist(jaspNg::jasp_unwrap_qml_recursive(el), use.names = FALSE))
        vars <- vars[!is.na(vars) & nzchar(vars)]
        if (length(vars) > 0L) {
          out[[length(out) + 1L]] <- list(name = paste0("Layer ", i), variables = vars)
        }
      }
    }
  }
  out
}

.parse_table_widget <- function(raw) {
  val <- jaspNg::jasp_unwrap_qml(raw)
  if (is.null(val) || length(val) == 0L) return(list())
  if (is.list(val) && !is.null(names(val)) && all(c("levels", "values") %in% names(val))) {
    val <- list(val)
  }
  out <- list()
  for (item in val) {
    item <- jaspNg::jasp_unwrap_qml(item)
    if (!is.list(item)) next
    lvls <- as.character(unlist(item$levels, use.names = FALSE))
    vals_raw <- item$values
    vals_list <- if (is.list(vals_raw)) unlist(vals_raw, recursive = TRUE, use.names = FALSE) else vals_raw
    nm <- as.character(jaspNg::jasp_unwrap_scalar(item$name) %||% "data 1")[1L]
    out[[length(out) + 1L]] <- list(
      name   = nm,
      levels = lvls,
      values = vals_list
    )
  }
  out
}

.parse_models_tab <- function(raw) {
  val <- jaspNg::jasp_unwrap_qml(raw)
  out <- list()
  if (is.null(val) || length(val) == 0L) return(out)
  for (i in seq_along(val)) {
    item <- jaspNg::jasp_unwrap_qml(val[[i]])
    if (!is.list(item)) next
    mn <- as.character(jaspNg::jasp_unwrap_scalar(item$modelName) %||% paste0("Model ", i))[1L]
    sx <- as.character(jaspNg::jasp_unwrap_scalar(item$syntax) %||% "")[1L]
    out[[length(out) + 1L]] <- list(
      modelName = mn,
      syntax    = trimws(if (is.na(sx)) "" else sx)
    )
  }
  out
}

.safe_col_map <- function(cols, prefix = "v") {
  cols <- unique(as.character(cols[nzchar(cols)]))
  safe <- paste0(prefix, seq_along(cols))
  list(
    cols = cols,
    safe = safe,
    col_to_safe = stats::setNames(safe, cols),
    safe_to_col = stats::setNames(cols, safe)
  )
}

.to_factor <- function(vec) {
  lvls <- jaspNg::jasp_factor_levels(vec, observed_only = TRUE)
  factor(as.character(vec), levels = lvls)
}
