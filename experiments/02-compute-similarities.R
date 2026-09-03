#!/usr/bin/env Rscript
##
## Aplica medidas de similaridade binária sobre o espaço de rótulos de datasets
## multirrótulo e grava os resultados em results/.
##
## Uso:
##   Rscript experiments/02-compute-similarities.R --dataset birds
##   Rscript experiments/02-compute-similarities.R --dataset all --measures all

ROOT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  here <- if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
  normalizePath(file.path(here, ".."), mustWork = TRUE)
})
source(file.path(ROOT_DIR, "config.R"))
load_modules("properties", "datasets", "contingency", "similarities", "output")

USAGE <- paste("Uso: Rscript experiments/02-compute-similarities.R",
               "[--dataset nome|selected|all] [--measures curated|all]")

## Conjuntos escolhidos por 01-select-datasets.R. Sem o arquivo, não há seleção a respeitar.
selected_datasets <- function() {
  if (!file.exists(SELECTION_FILE)) {
    stop("Selecao nao encontrada em ", SELECTION_FILE,
         "
Execute antes: Rscript experiments/01-select-datasets.R")
  }
  utils::read.csv(SELECTION_FILE, stringsAsFactors = FALSE)$dataset
}

parse_arguments <- function(args) {
  options <- list(dataset = "all", measures = "curated")
  k <- 1
  while (k <= length(args)) {
    switch(args[k],
      "--dataset" = { k <- k + 1; options$dataset <- args[k] },
      "--measures" = { k <- k + 1; options$measures <- tolower(args[k]) },
      stop(USAGE)
    )
    k <- k + 1
  }
  options
}

process_dataset <- function(dataset_name, registry, env, catalog, measures_mode) {
  start <- Sys.time()
  folder <- dataset_folder(DATA_DIR, dataset_name)
  cat("\n[", dataset_name, "]\n", sep = "")

  info_row <- catalog_row(catalog, dataset_name)
  space <- load_label_space(folder, info_row)
  properties <- dataset_properties(space$M, folder)
  cat("  ", space$n_instances, " instancias, ", space$n_labels, " rotulos, ",
      properties$n_labelsets, " labelsets, conferidos com o pacote do dataset\n", sep = "")
  if (properties$n_empty_labels > 0) {
    cat("  ", properties$n_empty_labels,
        " rotulo(s) sem nenhuma ocorrencia; os pares que os envolvem ficam",
        " indefinidos nas medidas de coocorrencia\n", sep = "")
  }

  ct <- compute_contingency(space$M)
  failures <- validate_contingency(ct, space$n_instances, colSums(space$M))
  if (length(failures) > 0) {
    stop("Contingencia invalida em ", dataset_name, ":\n  ",
         paste(failures, collapse = "\n  "))
  }

  pairs <- contingency_pairs(ct, colnames(space$M))
  rm(ct)
  gc()
  values <- lapply(registry, compute_measure, pairs = pairs, env = env)
  summary_df <- summarize_measures(dataset_name, registry, values, nrow(pairs), properties)

  out_dir <- file.path(RESULTS_DIR, measures_mode, dataset_name)
  write_csv(pairs, file.path(out_dir, "contingency.csv"))
  write_csv(build_wide_similarities(pairs, registry, values),
            file.path(out_dir, "similarities.csv"))
  write_csv(summary_df, file.path(out_dir, "measures-summary.csv"))

  elapsed <- as.numeric(difftime(Sys.time(), start, units = "secs"))
  cat("  ", length(registry), " medidas, ", nrow(pairs), " pares, ",
      sum(summary_df$n_non_finite), " valores nao finitos, ", round(elapsed, 2), "s\n",
      sep = "")

  list(summary = summary_df, run = data.frame(
    dataset = dataset_name,
    timestamp = format(start, "%Y-%m-%d %H:%M:%S"),
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    measures_mode = measures_mode,
    n_instances = space$n_instances,
    n_labels = space$n_labels,
    n_labelsets = properties$n_labelsets,
    n_measures = length(registry),
    n_pairs = nrow(pairs),
    seconds = round(elapsed, 3),
    stringsAsFactors = FALSE
  ))
}

main <- function() {
  options <- parse_arguments(commandArgs(trailingOnly = TRUE))
  catalog <- read_catalog(CATALOG_FILE)
  datasets <- list_datasets(DATA_DIR, catalog)
  if (length(datasets) == 0) {
    stop("Nenhuma pasta em ", DATA_DIR,
         " com o CSV do dataset, os arquivos de conferencia e linha no catalogo")
  }

  targets <- switch(tolower(options$dataset),
    "all" = datasets, "todos" = datasets,
    "selected" = selected_datasets(),
    options$dataset)
  unknown <- setdiff(targets, datasets)
  if (length(unknown) > 0) {
    if (tolower(options$dataset) == "selected") {
      cat("Selecionados ainda nao baixados, fora desta execucao: ",
          paste(unknown, collapse = ", "), "\n", sep = "")
      targets <- setdiff(targets, unknown)
    } else {
      stop("Dataset nao encontrado: ", paste(unknown, collapse = ", "),
           "\nDisponiveis: ", paste(datasets, collapse = ", "))
    }
  }
  if (length(targets) == 0) stop("Nenhum dataset a processar")

  measures_mode <- if (options$measures %in% c("all", "todas")) "all" else "curated"
  env <- NULL
  registry <- CURATED_REGISTRY
  if (measures_mode == "all") {
    env <- load_source_functions(SOURCE_MEASURES_FILE)
    registry <- full_registry(env)
  }

  cat("Medidas: ", length(registry), " (", measures_mode, ")\n", sep = "")
  cat("Datasets: ", paste(targets, collapse = ", "), "\n", sep = "")

  outputs <- lapply(targets, process_dataset, registry = registry, env = env,
                    catalog = catalog, measures_mode = measures_mode)
  consolidated <- do.call(rbind, lapply(outputs, `[[`, "summary"))
  consolidated_file <- file.path(RESULTS_DIR, paste0("summary-", measures_mode, ".csv"))
  update_consolidated(consolidated, consolidated_file)
  log_run(do.call(rbind, lapply(outputs, `[[`, "run")), RUN_LOG_FILE)

  cat("\nConsolidado em ", consolidated_file, "\n", sep = "")
  invisible(consolidated)
}

if (!interactive()) {
  main()
}
