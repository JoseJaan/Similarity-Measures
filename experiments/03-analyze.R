#!/usr/bin/env Rscript
##
## Gera as figuras e as tabelas do capítulo de resultados a partir da contingência já
## calculada. Cada saída é uma chamada de uma função de src/plots.R ou de src/reports.R,
## e qualquer uma delas pode ser chamada isoladamente do console depois de
## source("start.R").
##
## Uso:
##   Rscript experiments/03-analyze.R
##   Rscript experiments/03-analyze.R --datasets birds,enron
##   Rscript experiments/03-analyze.R --measures jaccard,sokal_michener,phi

ROOT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  here <- if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
  normalizePath(file.path(here, ".."), mustWork = TRUE)
})
source(file.path(ROOT_DIR, "start.R"))

USAGE <- "Uso: Rscript experiments/03-analyze.R [--datasets a,b] [--measures x,y]"

parse_list <- function(x) trimws(strsplit(x, ",", fixed = TRUE)[[1]])

parse_arguments <- function(args) {
  options <- list(datasets = NULL, measures = NULL)
  k <- 1
  while (k <= length(args)) {
    switch(args[k],
      "--datasets" = { k <- k + 1; options$datasets <- parse_list(args[k]) },
      "--measures" = { k <- k + 1; options$measures <- parse_list(args[k]) },
      stop(USAGE)
    )
    k <- k + 1
  }
  options
}

main <- function() {
  options <- parse_arguments(commandArgs(trailingOnly = TRUE))
  datasets <- if (is.null(options$datasets)) selected_datasets() else options$datasets
  if (length(datasets) == 0) {
    stop("Nenhum conjunto com contingencia calculada em ", CONTINGENCY_DIR,
         "\nExecute antes: Rscript experiments/02-contingency.R")
  }
  pending <- pending_datasets()

  configure_output()
  configure_tables()
  start <- Sys.time()

  sim <- similarities(datasets, options$measures)
  cat("Conjuntos: ", length(datasets), " (", paste(datasets, collapse = ", "), ")\n",
      sep = "")
  if (length(pending) > 0) {
    cat("Selecionados ainda sem contingencia: ", paste(pending, collapse = ", "), "\n",
        sep = "")
  }
  cat("Medidas: ", paste(measure_columns(sim), collapse = ", "), "\n", sep = "")
  cat("Pares: ", nrow(sim), "\n", sep = "")

  ## Cada estatística é calculada uma vez e reaproveitada pelas figuras e tabelas que a
  ## usam. Fora daqui, chamar plot_agreement(sim) sozinho também funciona, porque o
  ## argumento tem valor padrão.
  quantiles <- measure_quantiles(sim)
  ag <- agreement(sim)
  disc <- discrimination(sim)
  clustering <- cluster_measures(sim)
  features <- feature_correlation(sim)

  cat("\n[distribuicao]\n")
  save_figure(plot_distribution(sim, quantiles), "medidas-distribuicao", height_cm = 10)
  save_figure(plot_distribution_by_dataset(sim, quantiles),
              "medidas-distribuicao-por-dataset", height_cm = 16)
  save_figure(plot_density(sim), "medidas-densidade", width_cm = 16, height_cm = 13)
  save_table(table_summary(sim, quantiles), "resumo-medidas")

  cat("\n[concordancia]\n")
  save_figure(plot_agreement(sim, ag), "valor-contra-ranking", height_cm = 10)
  save_figure(plot_top_overlap(sim, ag), "concordancia-topo", width_cm = 16,
              height_cm = 12)
  save_figure(plot_discrimination(sim, disc), "poder-discriminativo", height_cm = 10)
  save_figure(plot_stability(sim, ag), "estabilidade-correlacao", height_cm = 18)
  save_table(table_agreement(sim, ag), "concordancia-medidas")
  save_table(table_discrimination(sim, disc), "poder-discriminativo")

  cat("\n[redundancia]\n")
  save_figure(plot_correlation(sim, clustering), "correlacao-medidas", width_cm = 16,
              height_cm = 12)
  save_figure(plot_dendrogram(sim, clustering), "dendrograma-medidas")
  save_table(table_clusters(sim, clustering), "grupos-redundantes")

  cat("\n[ranking]\n")
  save_figure(plot_ranking_position(sim), "posicao-no-ranking", width_cm = 16,
              height_cm = 12)
  save_table(table_top_pairs(sim, "jaccard", largest = TRUE), "ranking-topo")
  save_table(table_top_pairs(sim, "jaccard", largest = FALSE), "ranking-base")

  cat("\n[caracteristicas do par]\n")
  save_figure(plot_feature_correlation(sim, features),
              "pares-correlacao-caracteristicas", width_cm = 16, height_cm = 10)
  save_figure(plot_feature_consistency(sim, features),
              "pares-consistencia-caracteristicas", width_cm = 16, height_cm = 14)
  save_figure(plot_by_feature(sim, "local_sparsity"), "pares-efeito-ausencia-conjunta",
              width_cm = 16, height_cm = 13)
  save_figure(plot_by_feature(sim, "p_min", bands = tercile_bands()),
              "pares-vies-rotulos-raros", width_cm = 16, height_cm = 13)
  save_table(table_feature_correlation(sim, features), "pares-correlacao-caracteristicas")

  cat("\n[propriedades do conjunto]\n")
  if (length(datasets) < MIN_DATASETS_PROPERTIES) {
    cat("  menos de ", MIN_DATASETS_PROPERTIES, " conjuntos, etapa ignorada\n", sep = "")
  } else {
    associations <- property_association(sim)
    save_figure(plot_property(sim, "density"), "propriedades-mediana-por-densidade",
                width_cm = 16, height_cm = 13)
    save_figure(plot_property_association(sim, associations), "propriedades-associacao",
                width_cm = 16, height_cm = 10)
    save_table(table_property_association(sim, associations), "propriedades-associacao")
  }

  cat("\n", OUTPUT$total, " figura(s), ", TABLE_CONFIG$total, " tabela(s), ",
      round(as.numeric(difftime(Sys.time(), start, units = "secs")), 1), "s\n", sep = "")
}

if (!interactive()) {
  main()
}
