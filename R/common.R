# Shared helpers for all 11 analyses in `jaspFrequenciesNg` (Classical + Bayesian).

.VS_MPR_FOOTNOTE <- "* Vovk-Sellke Maximum p-Ratio: 1/(-e p log(p)) for p <= 0.37 (Sellke, Bayarri, & Berger, 2001)."

.disp <- function(data, col) {
  out <- tryCatch(data$display_name(col), error = function(e) as.character(col)[1L])
  if (is.character(out) && length(out) == 1L && startsWith(out, "jasp_enc_hex_")) {
    dec <- jaspNg::decode_jasp_token(out)
    if (!is.null(dec) && nzchar(dec)) return(dec)
  }
  out
}

.norm_seed <- function(set_seed, seed) {
  if (!isTRUE(set_seed)) return(NULL)
  s <- suppressWarnings(as.integer(seed)[1L])
  if (is.finite(s)) s else NULL
}

# Pure base-R exact equivalent of plyr::count() (preserves factor level ordering & positive counts only).
.count_factor_combos <- function(df_f) {
  ord <- do.call(order, df_f)
  df_s <- df_f[ord, , drop = FALSE]
  n_r <- nrow(df_s)
  if (n_r == 0L) {
    df_s$freq <- integer(0)
    return(df_s)
  }
  if (n_r == 1L) {
    df_s$freq <- 1L
    rownames(df_s) <- NULL
    return(df_s)
  }
  diff_row <- Reduce(`|`, lapply(df_s, function(col) col[-1L] != col[-n_r]))
  starts <- c(1L, which(diff_row) + 1L)
  out <- df_s[starts, , drop = FALSE]
  out$freq <- as.integer(diff(c(starts, n_r + 1L)))
  rownames(out) <- NULL
  out
}

.parse_layers <- function(raw) {
  val <- jaspNg::jasp_unwrap_qml(raw)
  out <- list()
  if (is.null(val) || length(val) == 0L) return(out)
  if (is.character(val)) {
    vars <- val[nzchar(val)]
    return(lapply(seq_along(vars), function(i) list(name = paste0("Layer ", i), variables = vars[i])))
  }
  if (is.list(val)) {
    for (i in seq_along(val)) {
      el <- jaspNg::jasp_unwrap_qml(val[[i]])
      has_vars <- is.list(el) && ("variables" %in% names(el))
      raw_vars <- if (has_vars) el$variables else el
      vars <- as.character(unlist(jaspNg::jasp_unwrap_qml_recursive(raw_vars), use.names = FALSE))
      vars <- vars[!is.na(vars) & nzchar(vars)]
      if (length(vars) > 0L) {
        nm <- if (has_vars) as.character(jaspNg::jasp_unwrap_scalar(el$name) %||% paste0("Layer ", i))[1L] else paste0("Layer ", i)
        out[[length(out) + 1L]] <- list(name = nm, variables = vars)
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
    vals_raw <- item$values
    out[[length(out) + 1L]] <- list(
      name   = as.character(jaspNg::jasp_unwrap_scalar(item$name) %||% "data 1")[1L],
      levels = as.character(unlist(item$levels, use.names = FALSE)),
      values = if (is.list(vals_raw)) unlist(vals_raw, recursive = TRUE, use.names = FALSE) else vals_raw
    )
  }
  out
}

.parse_prior_vec <- function(parsed_item, lvls, error_msg = NULL) {
  nlev <- length(lvls)
  default <- rep(1.0, nlev)
  if (is.null(parsed_item)) return(default)
  vals <- jaspNg::jasp_to_numeric(parsed_item$values)
  if (length(vals) != nlev) return(default)
  if (length(parsed_item$levels) == nlev && !identical(parsed_item$levels, lvls)) {
    m <- match(lvls, parsed_item$levels)
    if (!anyNA(m)) vals <- vals[m]
  }
  if (all(is.finite(vals)) && all(vals > 0)) return(vals)
  if (!is.null(error_msg)) jaspNg::jasp_validation_error(error_msg)
  default
}

.parse_models_tab <- function(raw) {
  val <- jaspNg::jasp_unwrap_qml(raw)
  out <- list()
  if (is.null(val) || length(val) == 0L) return(out)
  for (i in seq_along(val)) {
    item <- jaspNg::jasp_unwrap_qml(val[[i]])
    if (!is.list(item)) next
    sx <- as.character(jaspNg::jasp_unwrap_scalar(item$syntax) %||% "")[1L]
    out[[length(out) + 1L]] <- list(
      modelName = as.character(jaspNg::jasp_unwrap_scalar(item$modelName) %||% paste0("Model ", i))[1L],
      syntax    = trimws(if (is.na(sx)) "" else sx)
    )
  }
  out
}
