#!/usr/bin/env Rscript
##
## Calcula a tabela de contingência de todos os pares de rótulos de cada conjunto e
## grava em results/contingency/. É o único passo caro do repositório, e não depende de
## nenhuma medida: acrescentar ou trocar medidas depois não exige repeti-lo.
##
## Uso:
##   Rscript experiments/02-contingency.R
##   Rscript experiments/02-contingency.R --dataset birds
##   Rscript experiments/02-contingency.R --dataset all --rebuild

ROOT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  here <- if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
  normalizePath(file.path(here, ".."), mustWork = TRUE)
})
source(file.path(ROOT_DIR, "start.R"))

USAGE <- paste("Uso: Rscript experiments/02-contingency.R",
               "[--dataset nome|selected|all] [--rebuild]")

parse_arguments <- function(args) {
  options <- list(dataset = "selected", rebuild = FALSE)
  k <- 1
  while (k <= length(args)) {
    switch(args[k],
      "--dataset" = { k <- k + 1; options$dataset <- args[k] },
      "--rebuild" = { options$rebuild <- TRUE },
      stop(USAGE)
    )
    k <- k + 1
  }
  options
}

main <- function() {
  options <- parse_arguments(commandArgs(trailingOnly = TRUE))
  computable <- datasets_computable()
  if (length(computable) == 0) {
    stop("Nenhuma pasta em ", DATA_DIR,
         " com o CSV do conjunto, os arquivos de conferencia e linha no catalogo")
  }

  targets <- switch(tolower(options$dataset),
    "all" = computable,
    "selected" = {
      if (!file.exists(SELECTION_FILE)) {
        stop("Selecao nao encontrada em ", SELECTION_FILE,
             "\nExecute antes: Rscript experiments/01-select-datasets.R")
      }
      utils::read.csv(SELECTION_FILE, stringsAsFactors = FALSE)$dataset
    },
    options$dataset)

  unknown <- setdiff(targets, computable)
  if (length(unknown) > 0) {
    if (tolower(options$dataset) == "selected") {
      cat("Selecionados ainda nao baixados, fora desta execucao: ",
          paste(unknown, collapse = ", "), "\n", sep = "")
      targets <- setdiff(targets, unknown)
    } else {
      stop("Conjunto nao encontrado: ", paste(unknown, collapse = ", "),
           "\nDisponiveis: ", paste(computable, collapse = ", "))
    }
  }
  if (length(targets) == 0) stop("Nenhum conjunto a processar")

  cat("Conjuntos: ", paste(targets, collapse = ", "), "\n", sep = "")
  for (name in targets) {
    start <- Sys.time()
    cat("\n[", name, "]\n", sep = "")
    if (!options$rebuild && file.exists(contingency_path(name))) {
      cat("  ja calculado, use --rebuild para refazer\n")
      next
    }
    pairs <- contingency(name, rebuild = TRUE)
    cat("  ", nrow(pairs), " pares, ",
        round(as.numeric(difftime(Sys.time(), start, units = "secs")), 2), "s\n", sep = "")
  }

  cat("\nContingencia em ", CONTINGENCY_DIR, "\n", sep = "")
  cat("Propriedades em ", PROPERTIES_FILE, "\n", sep = "")
}

if (!interactive()) {
  main()
}
