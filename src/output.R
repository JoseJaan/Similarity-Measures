## Montagem e escrita dos resultados.
##
## Formato largo: uma linha por par de rótulos. A tabela de contingência fica em
## contingency.csv e as medidas em similarities.csv, ligadas pelo par (i, j). Assim
## a, b, c, d e n são gravados uma vez, e não uma vez por medida.

write_csv <- function(data, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(data, path, row.names = FALSE, fileEncoding = "UTF-8")
  invisible(path)
}

build_wide_similarities <- function(pairs, registry, values) {
  out <- pairs[, c("i", "j")]
  for (k in seq_along(registry)) {
    out[[registry[[k]]$id]] <- values[[k]]
  }
  out
}

summarize_measures <- function(dataset_name, registry, values, n_pairs, properties) {
  rows <- lapply(seq_along(registry), function(k) {
    m <- registry[[k]]
    v <- values[[k]]
    finite_v <- v[is.finite(v)]
    empty <- length(finite_v) == 0
    or_na <- function(x) if (empty) NA_real_ else x
    q <- if (empty) rep(NA_real_, 5) else {
      stats::quantile(finite_v, c(0, 0.25, 0.5, 0.75, 1), names = FALSE)
    }

    cbind(data.frame(
      dataset = dataset_name,
      measure = m$id,
      measure_name = m$name,
      family = m$family,
      formula = m$formula,
      reference = m$reference,
      n_pairs = n_pairs,
      min = q[1],
      q1 = q[2],
      median = q[3],
      mean = or_na(mean(finite_v)),
      q3 = q[4],
      max = q[5],
      sd = stats::sd(finite_v),
      iqr = or_na(q[4] - q[2]),
      prop_above_0_5 = or_na(mean(finite_v > 0.5)),
      n_non_finite = sum(!is.finite(v)),
      n_nan = sum(is.nan(v) | is.na(v)),
      n_inf = sum(is.infinite(v)),
      stringsAsFactors = FALSE
    ), as.data.frame(properties))
  })

  do.call(rbind, rows)
}

## Uma nova execução substitui as linhas do mesmo dataset e preserva as demais.
update_consolidated <- function(summary_df, path) {
  if (file.exists(path)) {
    previous <- utils::read.csv(path, stringsAsFactors = FALSE)
    previous <- previous[!(previous$dataset %in% unique(summary_df$dataset)), , drop = FALSE]
    if (nrow(previous) > 0) {
      if (setequal(names(previous), names(summary_df))) {
        summary_df <- rbind(previous[, names(summary_df), drop = FALSE], summary_df)
      } else {
        cat("  AVISO: ", path, " estava em outro formato de colunas; ",
            length(unique(previous$dataset)),
            " dataset(s) anteriores foram descartados
", sep = "")
      }
    }
  }
  write_csv(summary_df[order(summary_df$dataset, summary_df$measure), , drop = FALSE], path)
}

## Registro único de execução, com uma linha por dataset processado.
log_run <- function(row, path) {
  if (file.exists(path)) {
    previous <- utils::read.csv(path, stringsAsFactors = FALSE)
    previous <- previous[!(previous$dataset %in% unique(row$dataset)), , drop = FALSE]
    if (nrow(previous) > 0 && setequal(names(previous), names(row))) {
      row <- rbind(previous[, names(row), drop = FALSE], row)
    }
  }
  write_csv(row[order(row$dataset), , drop = FALSE], path)
}
