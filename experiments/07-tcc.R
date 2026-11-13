#!/usr/bin/env Rscript
##
## Recorte do TCC: sete medidas sobre seis conjuntos, organizado pelas questões
## exploratórias do trabalho. Nenhuma hipótese é declarada de antemão; cada questão grava
## as figuras e tabelas que a respondem, com o prefixo dela no nome do arquivo.
##
##   qp1      Como cada medida distribui seus valores, e o que é um valor alto em cada uma?
##   qp2      As medidas concordam no valor e na ordem? Quais são equivalentes?
##   qp3      Como cada termo a, b, c, d influencia cada medida?
##   qp4      Como a esparsidade e as propriedades dos conjuntos afetam cada medida?
##   qp5      Coocorrência, associação estatística e informação apontam os mesmos pares?
##   qp6      Como as medidas tratam rótulos raros e frequentes?
##   qp7      A estrutura de relações entre rótulos depende da medida?
##   sintese  Friedman e Nemenyi sobre os conjuntos, e o perfil de cada medida
##
## Os conjuntos de dados são a unidade de inferência: pares do mesmo conjunto
## compartilham rótulos e não são observações independentes.
##
## As saídas vão para figures/tcc/ e tables/tcc/, sem tocar nos recortes anteriores.
##
## Uso:
##   Rscript experiments/07-tcc.R
##   Rscript experiments/07-tcc.R --questoes qp1,qp4
##   Rscript experiments/07-tcc.R --datasets birds,enron --measures jaccard,phi
##   Rscript experiments/07-tcc.R --replicates 20

ROOT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  here <- if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
  normalizePath(file.path(here, ".."), mustWork = TRUE)
})
source(file.path(ROOT_DIR, "start.R"))

USAGE <- paste("Uso: Rscript experiments/07-tcc.R [--datasets a,b] [--measures x,y]",
               "[--questoes qp1,...,qp7,sintese] [--replicates n]")

## Uma representante por família, e uma segunda só quando isola outro termo da tabela.
TCC_MEASURES <- c("jaccard", "ochiai", "russel_rao", "sokal_michener", "phi", "yule_q",
                  "nmi")

## Excluídas por serem função monótona de uma das medidas acima; entram só nas
## identidades de qp2.
TCC_IDENTITY_MEASURES <- c("jaccard", "sokal_michener", "dice", "sokal_sneath_1",
                           "rogers_tanimoto", "hamann")

## Excluídas por combinarem as mesmas proporções condicionais de Ochiai; qp2 mede o
## quanto concordam com ela.
TCC_EXCLUDED_COOCCURRENCE <- c("ochiai", "kulczynski2", "simpson")

## Um conjunto por domínio, duas ordens de grandeza de densidade e de número de rótulos.
TCC_DATASETS <- c("HumanGO", "birds", "enron", "Cal500", "corel16k005", "Eurlex-dc")

TCC_REPLICATES <- 100

QUESTIONS <- c("qp1", "qp2", "qp3", "qp4", "qp5", "qp6", "qp7", "sintese")

FIGURES_TCC <- file.path(FIGURES_DIR, "tcc")
TABLES_TCC <- file.path(TABLES_DIR, "tcc")

parse_list <- function(x) trimws(strsplit(x, ",", fixed = TRUE)[[1]])

parse_tcc_arguments <- function(args) {
  options <- list(datasets = NULL, measures = NULL, questions = NULL,
                  replicates = TCC_REPLICATES)
  k <- 1
  while (k <= length(args)) {
    switch(args[k],
      "--datasets" = { k <- k + 1; options$datasets <- parse_list(args[k]) },
      "--measures" = { k <- k + 1; options$measures <- parse_list(args[k]) },
      "--questoes" = { k <- k + 1; options$questions <- parse_list(args[k]) },
      "--replicates" = { k <- k + 1; options$replicates <- as.integer(args[k]) },
      stop(USAGE)
    )
    k <- k + 1
  }
  unknown <- setdiff(options$questions, QUESTIONS)
  if (length(unknown) > 0) {
    stop("Questao desconhecida: ", paste(unknown, collapse = ", "),
         "\nDisponiveis: ", paste(QUESTIONS, collapse = ", "))
  }
  options
}

## As saídas que comparam medidas específicas só são gravadas quando todas elas estão no
## recorte em uso, para que --measures funcione com qualquer escolha.
has_measures <- function(sim, ...) all(c(...) %in% measure_columns(sim))

## ---------------------------------------------------------------------------------

qp1 <- function(sim) {
  cat("\n[QP1] distribuicao e interpretacao dos valores\n")
  save_table(table_summary(sim), "qp1-resumo-medidas")
  save_figure(plot_distribution(sim), "qp1-distribuicao", width_cm = 15, height_cm = 10)
  save_figure(plot_distribution_by_dataset(sim), "qp1-distribuicao-por-conjunto",
              width_cm = 16, height_cm = 16)
  save_table(table_interpretation(interpretation_bands(sim)), "qp1-faixas-interpretacao")
  collapse <- value_collapse(sim, measure_columns(sim))
  save_figure(plot_collapse(collapse, properties_table(datasets_in(sim))),
              "qp1-concentracao", width_cm = 15, height_cm = 10)
  save_table(table_collapse(collapse, discrimination(sim)), "qp1-concentracao")
  save_table(table_undefined(undefined_values(sim)), "qp1-indefinidos")
}

qp2 <- function(sim, ag, datasets) {
  cat("\n[QP2] concordancia e redundancia entre as medidas\n")
  check <- identity_check(similarities(datasets, TCC_IDENTITY_MEASURES))
  save_table(table_identities(check), "qp2-identidades")
  excluded <- agreement(similarities(datasets, TCC_EXCLUDED_COOCCURRENCE))
  save_table(table_excluded_cooccurrence(excluded), "qp2-excluidas-coocorrencia")

  save_table(table_agreement_full(ag), "qp2-concordancia-medidas")
  cooccurring <- agreement_cooccurring(sim)
  write_csv(cooccurring, file.path(RESULTS_DIR, "tcc", "concordancia-coocorrentes.csv"))
  save_table(table_agreement_full(cooccurring), "qp2-concordancia-coocorrentes")
  save_table(table_concordance(measure_concordance(sim), agreement_consistency(ag)),
             "qp2-w-kendall")
  save_figure(plot_top_overlap(sim, ag), "qp2-concordancia-topo", width_cm = 16,
              height_cm = 12)

  clustering <- cluster_measures(sim)
  save_figure(plot_correlation(sim, clustering), "qp2-correlacao-medidas",
              width_cm = 16, height_cm = 12)
  save_figure(plot_dendrogram(sim, clustering), "qp2-dendrograma-medidas")
  save_table(table_clusters(sim, clustering), "qp2-grupos-redundantes")
  partitions <- measure_partitions(sim)
  save_table(table_measure_partitions(partitions,
                                      partition_agreement(partitions, "dataset", "measure")),
             "qp2-grupos-por-conjunto")
}

qp3 <- function(sim, ag, sensitivity) {
  cat("\n[QP3] papel de cada termo da tabela de contingencia\n")
  measures <- measure_columns(sim)

  ## Tabelas sintéticas: cada curva varia um termo e deixa os demais fixos ou
  ## determinados pelas marginais.
  save_figure(plot_fixed_marginals(measures), "qp3-coocorrencia-marginais-fixas",
              width_cm = 16, height_cm = 13)
  save_figure(plot_disagreement_magnitude(measures), "qp3-discordancia-magnitude",
              width_cm = 16, height_cm = 13)
  save_figure(plot_disagreement_split(measures), "qp3-discordancia-reparticao",
              width_cm = 16, height_cm = 13)
  save_figure(plot_absence_synthetic(measures), "qp3-ausencia-sintetica",
              width_cm = 16, height_cm = 13)
  save_table(table_scenarios(similarities(scenario_grid(), measures)),
             "qp3-cenarios-controlados")

  profile <- sensitivity_profile(sensitivity, "elasticity")
  save_figure(plot_component_sensitivity(profile, measures, "elasticity"),
              "qp3-sensibilidade-componentes", width_cm = 15, height_cm = 10)
  save_figure(plot_sensitivity_consistency(sensitivity, "elasticity"),
              "qp3-sensibilidade-por-conjunto", width_cm = 16, height_cm = 11)
  save_table(table_component_sensitivity(profile, "elasticity"),
             "qp3-sensibilidade-componentes")
  per_instance <- sensitivity_profile(sensitivity, "standardized")
  save_figure(plot_component_sensitivity(per_instance, measures, "standardized"),
              "qp3-sensibilidade-por-instancia", width_cm = 15, height_cm = 10)
  save_table(table_component_sensitivity(per_instance, "standardized"),
             "qp3-sensibilidade-por-instancia")

  frequency <- feature_correlation(sim, c("support", "p_min", "p_max"))
  save_table(table_feature_correlation(sim, frequency), "qp3-correlacao-frequencia")
  disagreement <- feature_correlation(sim, c("disagreement", "imbalance", "support"))
  save_figure(plot_by_feature(sim, "disagreement"), "qp3-discordancia-dados-reais",
              width_cm = 16, height_cm = 13)
  save_table(table_feature_correlation(sim, disagreement), "qp3-correlacao-discordancia")

  if (has_measures(sim, "jaccard", "sokal_michener", "ochiai")) {
    effect <- d_effect(ag)
    test <- paired_wilcoxon(effect$spearman_without_d, effect$spearman_with_d)
    save_table(table_d_effect(effect, test), "qp3-efeito-d")
    save_figure(plot_d_effect(effect), "qp3-efeito-d", width_cm = 14, height_cm = 9)
  }
  save_table(table_d_groups(d_groups(ag)), "qp3-grupos-d")
}

qp4 <- function(sim, robustness, replicates) {
  cat("\n[QP4] esparsidade e propriedades dos conjuntos\n")
  measures <- measure_columns(sim)
  datasets <- datasets_in(sim)
  if (has_measures(sim, "jaccard", "sokal_michener")) {
    save_figure(plot_divergence(sim, "jaccard", "sokal_michener"),
                "qp4-divergencia-jaccard-sm", width_cm = 15, height_cm = 10)
    save_table(table_divergence(sim, "jaccard", "sokal_michener"),
               "qp4-divergencia-jaccard-sm")
  }
  save_figure(plot_padding_value(robustness), "qp4-inflacao-d-real",
              width_cm = 16, height_cm = 13)
  save_figure(plot_padding_stability(robustness), "qp4-estabilidade-ranking",
              width_cm = 16, height_cm = 13)
  save_table(table_sparsity_robustness(robustness), "qp4-robustez-esparsidade")
  if (has_measures(sim, "sokal_michener")) {
    save_table(table_rarity(rarity_order(sim)), "qp4-sokal-michener-raridade")
    save_figure(plot_rarity(sim), "qp4-sokal-michener-raridade", width_cm = 15,
                height_cm = 10)
  }
  if (has_measures(sim, "yule_q")) {
    save_table(table_saturation(saturation(sim)), "qp4-saturacao-yule")
  }
  if (length(datasets_in(sim)) >= MIN_DATASETS_PROPERTIES) {
    save_table(table_property_association(sim), "qp4-propriedades-conjuntos")
    save_figure(plot_property_association(sim), "qp4-propriedades-conjuntos",
                width_cm = 16, height_cm = 12)
    save_table(table_density_cardinality(property_association(sim, c("density",
                                                                     "cardinality"))),
               "qp4-densidade-cardinalidade")
  }
  save_table(table_feature_correlation(sim, feature_correlation(sim, "local_sparsity")),
             "qp4-correlacao-ausencia")

  ## Intervenções na matriz de rótulos de cada conjunto.
  sub <- subsample_datasets(datasets, measures, replicates)
  if (!is.null(sub)) {
    summary <- subsample_summary(sub)
    save_table(table_subsampling(summary), "qp4-subamostragem")
    save_table(table_subsampling_pairs(summary), "qp4-subamostragem-pares")
    save_figure(plot_subsampling(summary), "qp4-subamostragem", width_cm = 16,
                height_cm = 12)
  }
  filtered <- lapply(INSTANCE_FILTERS, function(keep) {
    do.call(rbind, lapply(datasets, filter_instances, measures = measures, keep = keep))
  })
  rules <- c(vazias = "sem rótulo", isoladas = "com um único rótulo")
  for (name in names(filtered)) {
    if (!any(filtered[[name]]$removed > 0)) next
    save_table(table_filter_measures(filtered[[name]], rules[[name]]),
               paste0("qp4-remocao-", name))
    save_table(table_filter_properties(filtered[[name]], rules[[name]]),
               paste0("qp4-remocao-", name, "-conjuntos"))
  }

  attainable <- attainable_range(sim, measures)
  save_table(table_attainable(attainable), "qp4-faixa-atingivel")
  save_table(table_imbalanced_cooccurrence(imbalanced_cooccurrence(sim, measures)),
             "qp4-scumble-par")
  marginal <- marginal_share(sim, measures)
  save_table(table_marginal_share(marginal), "qp4-parte-marginal")
  if (!is.null(sub)) {
    save_table(table_qp4_synthesis(summary, robustness, filtered$isoladas, attainable,
                                   marginal), "qp4-sintese")
  }
}

## Subamostragem de cada conjunto até o número de instâncias do menor deles. O resultado
## bruto também vai para results/tcc/, como a reamostragem da QP6.
subsample_datasets <- function(datasets, measures, replicates) {
  smallest <- min(properties_table(datasets)$n_instances)
  cat("\nSubamostragem das instancias ate ", smallest, ", ", replicates, " replicas\n",
      sep = "")
  sub <- do.call(rbind, lapply(datasets, function(name) {
    start <- Sys.time()
    out <- subsample_instances(name, measures, smallest, replicates)
    cat("  ", name, ": ", round(as.numeric(difftime(Sys.time(), start, units = "secs")),
                                1), "s\n", sep = "")
    out
  }))
  if (!is.null(sub)) write_csv(sub, file.path(RESULTS_DIR, "tcc", "subamostragem.csv"))
  sub
}

qp5 <- function(sim) {
  cat("\n[QP5] coocorrencia, associacao estatistica e informacao\n")
  if (has_measures(sim, "jaccard", "phi")) {
    save_table(table_cooccurrence_dependence(cooccurrence_dependence(sim, "jaccard", "phi")),
               "qp5-jaccard-phi")
  }
  if (has_measures(sim, "ochiai", "phi")) {
    save_table(table_cooccurrence_dependence(cooccurrence_dependence(sim, "ochiai", "phi")),
               "qp5-ochiai-phi")
  }
  if (has_measures(sim, "nmi", "phi")) {
    save_table(table_sign_blindness(sign_blindness(sim)), "qp5-sinal-nmi")
  }
  save_figure(plot_independence_reference(with_independence(sim, measure_columns(sim))),
              "qp5-referencia-independencia", width_cm = 16, height_cm = 13)
}

qp6 <- function(sim, bias, boot) {
  cat("\n[QP6] rotulos raros e rotulos frequentes\n")
  measures <- measure_columns(sim)
  save_figure(plot_frequency_bias(bias), "qp6-vies-frequencia", width_cm = 15,
              height_cm = 9)
  save_table(table_frequency_bias(bias), "qp6-vies-frequencia")
  write_csv(bias, file.path(RESULTS_DIR, "tcc", "vies-frequencia.csv"))
  cells <- frequency_cells(sim, measures)
  save_figure(plot_frequency_cells(cells, measures), "qp6-estratos-frequencia",
              width_cm = 16, height_cm = 12)
  save_table(table_frequency_cells(cells), "qp6-estratos-frequencia")
  save_figure(plot_by_feature(sim, "p_min", bands = tercile_bands()),
              "qp6-tercis-frequencia", width_cm = 16, height_cm = 13)
  composition <- top_composition(sim)
  save_figure(plot_top_composition(sim, composition), "qp6-composicao-topo",
              width_cm = 15, height_cm = 9)
  save_table(table_top_composition(composition), "qp6-composicao-topo")

  if (has_measures(sim, "russel_rao")) {
    save_table(table_ceiling(frequency_ceiling(sim)), "qp6-teto-russell-rao")
    save_figure(plot_frequency_ceiling(sim), "qp6-teto-russell-rao", width_cm = 15,
                height_cm = 10)
  }
  if (has_measures(sim, "russel_rao", "jaccard")) {
    displacement <- rank_displacements(sim)
    save_figure(plot_rank_displacement(displacement[displacement$target == "jaccard", ,
                                                    drop = FALSE]),
                "qp6-deslocamento-ranking", width_cm = 15, height_cm = 10)
    save_table(table_displacement(displacement_drivers(displacement)),
               "qp6-deslocamento-ranking")
  }

  save_table(table_bootstrap(boot), "qp6-estabilidade-reamostragem")
  save_figure(plot_bootstrap(boot), "qp6-estabilidade-reamostragem", width_cm = 17,
              height_cm = 9)
}

qp7 <- function(sim) {
  cat("\n[QP7] estrutura das relacoes entre rotulos\n")
  agreement_ <- neighbor_agreement(sim)
  save_table(table_neighbor_agreement(agreement_), "qp7-vizinho-mais-proximo")
  save_table(table_neighbor_by_dataset(agreement_), "qp7-vizinho-por-conjunto")
  write_csv(agreement_, file.path(RESULTS_DIR, "tcc", "vizinho-mais-proximo.csv"))
  write_csv(neighbor_ties(sim), file.path(RESULTS_DIR, "tcc", "vizinho-empates.csv"))
  save_figure(plot_neighbor_agreement(agreement_, measure_columns(sim)),
              "qp7-vizinho-mais-proximo", width_cm = 14, height_cm = 11)
  if (has_measures(sim, "jaccard", "sokal_michener")) {
    save_table(table_example_pairs(example_pairs(sim), measure_columns(sim)),
               "qp7-pares-exemplares")
  }
}

## Matriz conjuntos x medidas de uma coluna de uma tabela por conjunto e medida.
criterion_matrix <- function(d, column, measures) {
  M <- tapply(d[[column]], list(d$dataset, d$measure), function(v) v[1])
  M[, intersect(measures, colnames(M)), drop = FALSE]
}

synthesis <- function(sim, robustness, bias, boot) {
  cat("\n[Sintese] Friedman e Nemenyi, e o perfil de cada medida\n")
  measures <- measure_columns(sim)
  last <- robustness[robustness$padding == max(robustness$padding), , drop = FALSE]
  ## Valor constante sob independência não acompanha a frequência: viés nulo.
  absolute_bias <- bias
  absolute_bias$abs_expected <- ifelse(bias$constant_expected, 0, abs(bias$rho_expected))
  stability <- bootstrap_summary(boot)
  ## Critérios sem parâmetro: empates pela fração de valores distintos, concentração pelo
  ## intervalo interquartil como fração do comprimento da escala.
  spread <- discrimination(sim)
  spread$relative_iqr <- spread$iqr / scale_width(spread$measure)
  criteria <- list(
    distinct = list(
      matrix = criterion_matrix(spread, "prop_distinct", measures),
      larger_is_better = TRUE,
      label = "Valores distintos (fração dos pares)"),
    spread = list(
      matrix = criterion_matrix(spread, "relative_iqr", measures),
      larger_is_better = TRUE,
      label = "Dispersão (IIQ sobre o comprimento da escala)"),
    sparsity = list(
      matrix = criterion_matrix(last, "spearman", measures), larger_is_better = TRUE,
      label = "Robustez à esparsidade (Spearman após inflação de d)"),
    bias = list(
      matrix = criterion_matrix(absolute_bias, "abs_expected", measures),
      larger_is_better = FALSE,
      label = "Viés de frequência (|Spearman| sob independência)"),
    stability = list(
      matrix = criterion_matrix(stability[stability$stratum == "Todos", ], "spearman",
                                measures),
      larger_is_better = TRUE, label = "Estabilidade amostral, todos os pares"),
    rare = list(
      matrix = criterion_matrix(stability[stability$stratum == "Raros", ], "spearman",
                                measures),
      larger_is_better = TRUE, label = "Estabilidade amostral, rótulos raros")
  )
  save_table(table_friedman(criteria), "sintese-friedman-nemenyi")
  save_table(table_criteria_profile(criteria), "sintese-perfil-medidas")
  write_csv(criteria_long(criteria), file.path(RESULTS_DIR, "tcc", "sintese-criterios.csv"))
}

## Estabilidade amostral de cada conjunto. É a parte mais demorada do recorte, então o
## resultado bruto também vai para results/tcc/.
bootstrap_datasets <- function(datasets, measures, replicates) {
  cat("\nReamostragem das instancias, ", replicates, " replicas\n", sep = "")
  boot <- do.call(rbind, lapply(datasets, function(name) {
    start <- Sys.time()
    out <- bootstrap_stability(name, measures, replicates)
    cat("  ", name, ": ", round(as.numeric(difftime(Sys.time(), start, units = "secs")),
                                1), "s\n", sep = "")
    out
  }))
  write_csv(boot, file.path(RESULTS_DIR, "tcc", "bootstrap.csv"))
  boot
}

## ---------------------------------------------------------------------------------

main <- function() {
  options <- parse_tcc_arguments(commandArgs(trailingOnly = TRUE))
  questions <- if (is.null(options$questions)) QUESTIONS else options$questions
  measures <- if (is.null(options$measures)) TCC_MEASURES else options$measures
  datasets <- if (is.null(options$datasets)) TCC_DATASETS else options$datasets

  missing <- setdiff(datasets, datasets_available())
  for (name in missing) {
    cat("Sem contingencia para ", name, ", calculando agora\n", sep = "")
    build_contingency(name)
  }

  configure_output(FIGURES_TCC)
  configure_tables(TABLES_TCC)
  start <- Sys.time()

  sim <- similarities(datasets, measures)
  cat("Conjuntos: ", paste(datasets, collapse = ", "), "\n", sep = "")
  cat("Medidas: ", paste(measure_columns(sim), collapse = ", "), "\n", sep = "")
  cat("Pares: ", nrow(sim), "\n", sep = "")
  cat("Questoes: ", paste(questions, collapse = ", "), "\n", sep = "")

  ## Objetos usados por mais de uma questão, calculados uma vez.
  needs <- function(...) any(c(...) %in% questions)
  ag <- if (needs("qp2", "qp3")) agreement(sim) else NULL
  if (!is.null(ag)) write_csv(ag, file.path(RESULTS_DIR, "tcc", "concordancia.csv"))
  sensitivity <- if (needs("qp3")) {
    component_sensitivity(sim, measure_columns(sim))
  } else {
    NULL
  }
  robustness <- if (needs("qp4", "sintese")) padding_robustness(sim) else NULL
  bias <- if (needs("qp6", "sintese")) frequency_bias(sim, measure_columns(sim)) else NULL
  boot <- if (needs("qp6", "sintese")) {
    bootstrap_datasets(datasets, measure_columns(sim), options$replicates)
  } else {
    NULL
  }

  if ("qp1" %in% questions) qp1(sim)
  if ("qp2" %in% questions) qp2(sim, ag, datasets)
  if ("qp3" %in% questions) qp3(sim, ag, sensitivity)
  if ("qp4" %in% questions) qp4(sim, robustness, options$replicates)
  if ("qp5" %in% questions) qp5(sim)
  if ("qp6" %in% questions) qp6(sim, bias, boot)
  if ("qp7" %in% questions) qp7(sim)
  if ("sintese" %in% questions) synthesis(sim, robustness, bias, boot)

  cat("\n", OUTPUT$total, " figura(s), ", TABLE_CONFIG$total, " tabela(s), ",
      round(as.numeric(difftime(Sys.time(), start, units = "secs")), 1), "s\n", sep = "")
}

if (!interactive()) {
  main()
}
