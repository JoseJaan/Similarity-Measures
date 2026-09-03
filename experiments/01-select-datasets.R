#!/usr/bin/env Rscript
##
## Seleciona sistematicamente os conjuntos de dados do experimento a partir do catálogo
## e grava a tabela e a figura que justificam a escolha.
##
## Uso:
##   Rscript experiments/01-select-datasets.R
##   Rscript experiments/01-select-datasets.R --k 10

ROOT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  here <- if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
  normalizePath(file.path(here, ".."), mustWork = TRUE)
})
source(file.path(ROOT_DIR, "config.R"))
load_modules("properties", "datasets", "selection", "visualization", "tables")

USAGE <- "Uso: Rscript experiments/01-select-datasets.R [--k n]"

parse_arguments <- function(args) {
  k <- NUM_DATASETS
  if (length(args) == 2 && args[1] == "--k") k <- as.integer(args[2])
  else if (length(args) > 0) stop(USAGE)
  if (is.na(k) || k < 2) stop("--k deve ser um inteiro maior que 1")
  k
}

figure_selection <- function(result) {
  candidates <- result$candidates
  data <- data.frame(
    density = candidates$density,
    cardinality = candidates$cardinality,
    labels = candidates$labels,
    name = candidates$name,
    role = "Candidato",
    stringsAsFactors = FALSE
  )
  data$role[result$representatives] <- "Representante de família"
  data$role[result$chosen] <- "Selecionado"
  data$role <- factor(data$role,
                      levels = c("Candidato", "Representante de família", "Selecionado"))
  data <- data[order(data$role), , drop = FALSE]
  selected <- data[data$role == "Selecionado", , drop = FALSE]

  p <- ggplot(data, aes(x = density, y = cardinality)) +
    geom_point(aes(colour = role, size = role, alpha = role), stroke = 0) +
    geom_text(data = selected, aes(label = name), size = 2.1, vjust = -0.9,
              colour = INK_PRIMARY) +
    scale_colour_manual(NULL, values = stats::setNames(
      c(AXIS, INK_SECONDARY, FAMILY_COLORS[["Correlação"]]), levels(data$role))) +
    scale_size_manual(NULL, values = stats::setNames(c(0.8, 1.4, 2.4), levels(data$role))) +
    scale_alpha_manual(NULL, values = stats::setNames(c(0.45, 0.8, 1), levels(data$role))) +
    scale_x_log10(labels = compact_label) +
    scale_y_log10(labels = compact_label) +
    labs(x = "Densidade", y = "Cardinalidade",
         caption = paste0("Os ", nrow(data), " conjuntos que passam no filtro de ",
                          "viabilidade, os ", length(result$representatives),
                          " representantes de família e os ", nrow(selected),
                          " selecionados. Eixos em escala logarítmica.")) +
    theme_project(base_size = 9)
  save_figure(p, "selecao-datasets", height_cm = 11)
}

main <- function() {
  k <- parse_arguments(commandArgs(trailingOnly = TRUE))
  require_packages("cluster")
  configure_output(FIGURES_DIR, OVERLEAF_IMGS_DIR)
  configure_tables(TABLES_DIR)

  result <- select_datasets(CATALOG_FILE, k = k)
  table_ <- selection_table(result)

  cat("Catalogo: ", nrow(result$catalog), " conjuntos\n", sep = "")
  cat("Viaveis (", MIN_LABELS, " a ", MAX_LABELS, " rotulos, ate ", MAX_INSTANCES,
      " instancias): ", nrow(result$candidates), "\n", sep = "")
  cat("Representantes de familia: ", length(result$representatives), "\n", sep = "")
  cat("Selecionados: ", k, " em ", length(unique(table_$domain)), " dominios\n\n", sep = "")
  print(table_[, c("dataset", "domain", "labels", "instances", "pairs",
                   "cardinality", "density", "mean_ir", "scumble")], row.names = FALSE)

  save_table(
    table_[, c("dataset", "domain", "labels", "instances", "cardinality",
               "density", "mean_ir", "scumble")],
    "selecao-datasets",
    caption = paste0("Conjuntos de dados selecionados. Do catálogo de ",
                     nrow(result$catalog), " conjuntos, ", nrow(result$candidates),
                     " passam no filtro de viabilidade e se reduzem a ",
                     length(result$representatives),
                     " representantes de família, particionados em ", k,
                     " grupos por k-medoides sobre as propriedades padronizadas."),
    column_labels = c("Conjunto", "Domínio", "Rótulos", "Instâncias", "Cardinalidade",
                      "Densidade", "MeanIR", "SCUMBLE"),
    align = c("l", "l", "r", "r", "r", "r", "r", "r"),
    size = "\\footnotesize"
  )
  utils::write.csv(table_, file.path(TABLES_DIR, "selecao-datasets-completa.csv"),
                   row.names = FALSE, fileEncoding = "UTF-8")
  ## Lista canônica dos conjuntos do experimento, lida por 02-compute-similarities.R e
  ## por 03-analyze.R.
  dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(table_[, c("dataset", "domain", "labels", "cluster")], SELECTION_FILE,
                   row.names = FALSE, fileEncoding = "UTF-8")

  if (requireNamespace("ggplot2", quietly = TRUE)) figure_selection(result)
  invisible(table_)
}

if (!interactive()) {
  main()
}
