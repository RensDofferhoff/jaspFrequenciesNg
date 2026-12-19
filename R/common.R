# Shared helpers for all 11 analyses in `jaspFrequenciesNg` (Classical + Bayesian).

.norm_ci <- function(v) {
  v <- suppressWarnings(as.numeric(v)[1L])
  if (is.finite(v) && v > 1.0 && v <= 100.0) v / 100.0 else v
}

.vovk_sellke_mpr <- function(p) {
  p <- as.numeric(p)
  vapply(p, function(pi) {
    if (!is.finite(pi) || pi < 0) return(NA_real_)
    if (pi == 0) return(Inf)
    if (pi >= exp(-1)) return(1.0)
    1.0 / (-exp(1) * pi * log(pi))
  }, numeric(1L))
}

.make_fn <- function(texts) {
  if (is.null(texts) || length(texts) == 0L) return(NULL)
  texts <- as.character(unlist(texts, use.names = FALSE))
  texts <- texts[nzchar(texts)]
  if (length(texts) == 0L) return(NULL)
  lapply(seq_along(texts), function(i) jaspNg::jasp_footnote(paste0("fn", i), texts[i]))
}

.unwrap_val <- function(x) {
  if (is.list(x) && !is.null(names(x)) && "value" %in% names(x)) x$value else x
}

.disp <- function(data, col) {
  tryCatch(data$display_name(col), error = function(e) as.character(col)[1L])
}

.clean_id <- function(s) {
  out <- gsub("[^A-Za-z0-9_\\-]+", "_", as.character(s)[1L])
  out <- gsub("^_+|_+$", "", out)
  if (!nzchar(out)) "item" else out
}

.bt <- function(x) {
  paste0("`", gsub("`", "", x, fixed = TRUE), "`")
}

.parse_formula_num <- function(val, default = NA_real_, name = "value") {
  if (is.null(val)) return(default)
  if (is.list(val)) {
    if (!is.null(val$value)) val <- val$value
    else if (length(val) > 0L) val <- val[[1L]]
    else return(default)
  }
  if (is.numeric(val)) {
    v <- as.numeric(val)[1L]
    if (!is.finite(v)) jaspNg::jasp_validation_error(sprintf("Invalid numeric value for '%s'.", name))
    return(v)
  }
  s <- trimws(as.character(val)[1L])
  if (!nzchar(s)) return(default)
  num <- suppressWarnings(as.numeric(s))
  if (!is.na(num) && is.finite(num)) return(num)

  env <- list2env(list(
    `+` = `+`, `-` = `-`, `*` = `*`, `/` = `/`, `^` = `^`, `(` = `(`,
    sqrt = sqrt, exp = exp, log = log, abs = abs, pi = pi
  ), parent = emptyenv())
  parsed <- tryCatch(parse(text = s), error = function(e) NULL)
  if (is.null(parsed) || length(parsed) != 1L) {
    jaspNg::jasp_validation_error(sprintf("Invalid expression for '%s': '%s'", name, s))
  }
  res <- tryCatch(eval(parsed[[1L]], envir = env), error = function(e) NULL)
  if (!is.numeric(res) || length(res) != 1L || !is.finite(res)) {
    jaspNg::jasp_validation_error(sprintf("Expression for '%s' must evaluate to a finite number: '%s'", name, s))
  }
  as.numeric(res)
}

.raw_formula_str <- function(val, parsed_num) {
  if (is.list(val) && !is.null(val$value)) val <- val$value
  if (is.character(val) && length(val) >= 1L && nzchar(trimws(val[1L]))) {
    return(trimws(val[1L]))
  }
  format(parsed_num)
}

.recode_bf <- function(bf10, bf_type = "BF10", log_bf10 = NULL) {
  bf10 <- as.numeric(bf10)
  if (identical(bf_type, "BF01")) {
    out <- ifelse(is.na(bf10), NA_real_, ifelse(is.infinite(bf10), 0.0, ifelse(bf10 == 0, Inf, 1.0 / bf10)))
    return(out)
  }
  if (identical(bf_type, "LogBF10")) {
    if (!is.null(log_bf10) && length(log_bf10) == length(bf10)) {
      return(as.numeric(log_bf10))
    }
    out <- ifelse(is.na(bf10), NA_real_, ifelse(is.infinite(bf10), Inf, ifelse(bf10 <= 0, -Inf, log(bf10))))
    return(out)
  }
  bf10
}

.bf_col_label <- function(bf_type = "BF10", alternative = "twoSided") {
  hyp <- if (identical(alternative, "greater")) "greater"
         else if (identical(alternative, "less")) "less"
         else "two-sided"
  jaspGraphsNg::jg_bf_symbol(bf_type = bf_type, hypothesis = hyp)
}

.norm_seed <- function(set_seed, seed) {
  if (!isTRUE(set_seed)) return(NULL)
  s <- suppressWarnings(as.integer(seed)[1L])
  if (is.finite(s)) s else NULL
}

.parse_model_terms <- function(raw, default_factors = character(0), include_interactions = TRUE) {
  val <- .unwrap_val(raw)
  out <- list()
  if (is.list(val) && length(val) > 0L) {
    for (item in val) {
      if (is.list(item) && !is.null(names(item)) && "components" %in% names(item)) {
        comps <- as.character(unlist(item$components, use.names = FALSE))
        comps <- comps[nzchar(comps)]
        if (length(comps) > 0L) {
          out[[length(out) + 1L]] <- list(
            components = comps,
            is_nuisance = isTRUE(item$isNuisance)
          )
        }
      } else {
        comps <- as.character(unlist(.unwrap_val(item), use.names = FALSE))
        comps <- comps[nzchar(comps)]
        if (length(comps) > 0L) {
          out[[length(out) + 1L]] <- list(components = comps, is_nuisance = FALSE)
        }
      }
    }
  } else if (is.character(val) && length(val) > 0L) {
    for (nm in val[nzchar(val)]) {
      out[[length(out) + 1L]] <- list(components = nm, is_nuisance = FALSE)
    }
  }
  if (length(out) > 0L) return(out)

  facs <- default_factors[nzchar(default_factors)]
  if (length(facs) > 0L) {
    max_ord <- if (isTRUE(include_interactions)) length(facs) else 1L
    for (k in seq_len(max_ord)) {
      cm <- utils::combn(facs, k, simplify = FALSE)
      for (cvec in cm) {
        out[[length(out) + 1L]] <- list(components = cvec, is_nuisance = FALSE)
      }
    }
  }
  out
}

.parse_layers <- function(raw) {
  val <- .unwrap_val(raw)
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
      el <- val[[i]]
      if (is.list(el) && "variables" %in% names(el)) {
        vars <- as.character(unlist(.unwrap_val(el$variables), use.names = FALSE))
        vars <- vars[nzchar(vars)]
        nm <- as.character(el$name %||% paste0("Layer ", i))[1L]
        if (length(vars) > 0L) {
          out[[length(out) + 1L]] <- list(name = nm, variables = vars)
        }
      } else {
        vars <- as.character(unlist(.unwrap_val(el), use.names = FALSE))
        vars <- vars[nzchar(vars)]
        if (length(vars) > 0L) {
          out[[length(out) + 1L]] <- list(name = paste0("Layer ", i), variables = vars)
        }
      }
    }
  }
  out
}

.parse_table_widget <- function(raw) {
  val <- .unwrap_val(raw)
  if (is.null(val) || length(val) == 0L) return(list())
  if (is.list(val) && !is.null(names(val)) && all(c("levels", "values") %in% names(val))) {
    val <- list(val)
  }
  out <- list()
  for (item in val) {
    if (!is.list(item)) next
    lvls <- as.character(unlist(item$levels, use.names = FALSE))
    vals_raw <- item$values
    vals_list <- if (is.list(vals_raw)) unlist(vals_raw, recursive = TRUE, use.names = FALSE) else vals_raw
    nm <- as.character(unlist(item$name %||% "data 1", use.names = FALSE))[1L]
    out[[length(out) + 1L]] <- list(
      name   = nm,
      levels = lvls,
      values = vals_list
    )
  }
  out
}

.parse_models_tab <- function(raw) {
  val <- .unwrap_val(raw)
  out <- list()
  if (is.null(val) || length(val) == 0L) return(out)
  for (i in seq_along(val)) {
    item <- val[[i]]
    if (!is.list(item)) next
    mn <- as.character(unlist(item$modelName %||% paste0("Model ", i), use.names = FALSE))[1L]
    sx <- as.character(unlist(item$syntax %||% "", use.names = FALSE))[1L]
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
