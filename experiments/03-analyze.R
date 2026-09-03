#!/usr/bin/env Rscript
##
## Lê os resultados gravados por 02-compute-similarities.R e produz as figuras e tabelas
## do capítulo de resultados. Nada aqui escreve em results/.
##
## Uso:
##   Rscript experiments/03-analyze.R
##   Rscript experiments/03-analyze.R --axis pairs
##   Rscript experiments/03-analyze.R --mode all

ROOT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  here <- if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
  normalizePath(file.path(here, ".."), mustWork = TRUE)
})
source(file.path(ROOT_DIR, "config.R"))

AXES <- c("agreement", "ranking", "clustering", "pairs", "properties")

load_modules("statistics", "analysis", "visualization", "tables",
             "analysis-agreement", "analysis-ranking", "analysis-clustering",
             "analysis-pairs", "analysis-properties")

USAGE <- paste0("Uso: Rscript experiments/03-analyze.R [--axis ",
                paste(AXES, collapse = "|"), "|all] [--mode curated|all]")

parse_arguments <- function(args) {
  options <- list(axis = "all", mode = "curated")
  k <- 1
  while (k <= length(args)) {
    switch(args[k],
      "--axis" = { k <- k + 1; options$axis <- tolower(args[k]) },
      "--mode" = { k <- k + 1; options$mode <- tolower(args[k]) },
      stop(USAGE)
    )
    k <- k + 1
  }
  if (!options$axis %in% c(AXES, "all") || !options$mode %in% c("curated", "all")) {
    stop(USAGE)
  }
  options
}

main <- function() {
  options <- parse_arguments(commandArgs(trailingOnly = TRUE))
  require_packages("ggplot2", "scales")

  available <- available_modes()
  if (!options$mode %in% available) {
    stop("Nenhum resultado do modo ", options$mode, " em ", RESULTS_DIR,
         "\nExecute antes: Rscript experiments/02-compute-similarities.R",
         " --dataset all --measures ", options$mode)
  }
  datasets <- datasets_for_mode(options$mode)
  pending <- pending_datasets(options$mode)
  if (length(datasets) == 0) {
    stop("Nenhum conjunto selecionado tem resultado calculado em ", RESULTS_DIR)
  }
  axes <- if (options$axis == "all") AXES else options$axis

  configure_output(FIGURES_DIR, OVERLEAF_IMGS_DIR)
  configure_tables(TABLES_DIR)

  cat("Modo: ", options$mode, "\n", sep = "")
  cat("Conjuntos: ", length(datasets), " (", paste(datasets, collapse = ", "), ")\n",
      sep = "")
  if (length(pending) > 0) {
    cat("Selecionados ainda sem resultado: ", paste(pending, collapse = ", "), "\n",
        sep = "")
  }
  cat("Eixos: ", paste(axes, collapse = ", "), "\n", sep = "")
  cat("Figuras em ", FIGURES_DIR, "\n", sep = "")
  cat("Tabelas em ", TABLES_DIR, "\n", sep = "")

  start <- Sys.time()
  if ("agreement" %in% axes) analysis_agreement(options$mode)
  if ("ranking" %in% axes) analysis_ranking(options$mode)
  if ("clustering" %in% axes) analysis_clustering(options$mode)
  if ("pairs" %in% axes) analysis_pairs(options$mode)
  if ("properties" %in% axes) analysis_properties(options$mode)

  cat("\n", OUTPUT$total, " figura(s), ", TABLE_CONFIG$total, " tabela(s), ",
      round(as.numeric(difftime(Sys.time(), start, units = "secs")), 1), "s\n", sep = "")
}

if (!interactive()) {
  main()
}
