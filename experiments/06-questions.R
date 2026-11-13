#!/usr/bin/env Rscript
##
## As cinco perguntas de pesquisa, cada uma com o experimento que a responde.
##
##   Q1  Qual o impacto de considerar apenas a coocorrência (a)?
##   Q2  Como a penalização das discordâncias (b, c) afeta os resultados?
##   Q3  Quais medidas são mais sensíveis a variações em cada componente?
##   Q4  Quais medidas são mais robustas à esparsidade?
##   Q5  Como cada medida se comporta com rótulos pouco frequentes e muito frequentes?
##
## O bloco de conjuntos é pareado por estrutura e variado por domínio: com número de
## rótulos, instâncias, cardinalidade e densidade próximos, nenhuma diferença entre os
## conjuntos pode ser atribuída à estrutura, e a repetição do mesmo comportamento em
## domínios diferentes é evidência de que o efeito é da fórmula. Os conjuntos de
## contraste ficam fora do bloco e servem só à escada de densidade da Q4.
##
## As saídas vão para figures/perguntas/ e tables/perguntas/, sem tocar no recorte
## anterior em figures/ e tables/.
##
## Uso:
##   Rscript experiments/06-questions.R
##   Rscript experiments/06-questions.R --questions q1,q4
##   Rscript experiments/06-questions.R --datasets birds,enron --measures jaccard,phi

ROOT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  here <- if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
  normalizePath(file.path(here, ".."), mustWork = TRUE)
})
source(file.path(ROOT_DIR, "start.R"))

USAGE <- paste("Uso: Rscript experiments/06-questions.R [--datasets a,b]",
               "[--contrast c,d] [--measures x,y] [--questions q1,q2,q3,q4,q5,q6]")

## As oito medidas do recorte. Três numeradores distintos, a; a + d; ad - bc, mais NMI,
## que é a única fora desse esquema. Podem ser trocadas na chamada.
QUESTION_MEASURES <- c("jaccard", "ochiai", "kulczynski2", "russel_rao",
                       "sokal_michener", "phi", "yule_q", "nmi")

## Conjuntos de fora do bloco pareado, para a escada de densidade. Cobrem duas ordens de
## grandeza de densidade e dois domínios que o bloco não alcança.
CONTRAST_DATASETS <- c("Eurlex-dc", "corel16k005", "enron", "Cal500")

QUESTIONS <- c("q1", "q2", "q3", "q4", "q5", "q6")

FIGURES_QUESTIONS <- file.path(FIGURES_DIR, "perguntas")
TABLES_QUESTIONS <- file.path(TABLES_DIR, "perguntas")

parse_list <- function(x) trimws(strsplit(x, ",", fixed = TRUE)[[1]])

parse_arguments <- function(args) {
  options <- list(datasets = NULL, contrast = NULL, measures = NULL, questions = NULL)
  k <- 1
  while (k <= length(args)) {
    switch(args[k],
      "--datasets" = { k <- k + 1; options$datasets <- parse_list(args[k]) },
      "--contrast" = { k <- k + 1; options$contrast <- parse_list(args[k]) },
      "--measures" = { k <- k + 1; options$measures <- parse_list(args[k]) },
      "--questions" = { k <- k + 1; options$questions <- parse_list(args[k]) },
      stop(USAGE)
    )
    k <- k + 1
  }
  unknown <- setdiff(options$questions, QUESTIONS)
  if (length(unknown) > 0) {
    stop("Pergunta desconhecida: ", paste(unknown, collapse = ", "),
         "\nDisponiveis: ", paste(QUESTIONS, collapse = ", "))
  }
  options
}

## O bloco pareado, escolhido por código a partir do catálogo e restrito ao que tem dados
## em disco. Não é uma lista escrita à mão.
##
## O critério é ter os dados em disco, não ter a contingência já calculada: a seleção não
## pode depender da ordem em que os conjuntos foram processados, senão deixa de ser
## reprodutível. O que faltar é calculado adiante.
matched_block <- function() {
  select_matched_datasets(CATALOG_FILE, available = datasets_computable())
}

## ---------------------------------------------------------------------------------

question_1 <- function(sim) {
  cat("\n[Q1] impacto de considerar apenas a coocorrencia (a)\n")

  save_figure(plot_fixed_marginals(measure_columns(sim)), "q1-coocorrencia-marginais-fixas",
              width_cm = 16, height_cm = 13)

  save_figure(plot_frequency_ceiling(sim), "q1-teto-russell-rao",
              width_cm = 15, height_cm = 10)

  displacement <- rank_displacements(sim)
  save_figure(plot_rank_displacement(displacement[displacement$target == "jaccard", ,
                                                  drop = FALSE]),
              "q1-deslocamento-ranking", width_cm = 15, height_cm = 10)
  save_table(table_displacement(displacement_drivers(displacement)),
             "q1-deslocamento-ranking")

  composition <- top_composition(sim)
  save_figure(plot_top_composition(sim, composition), "q1-top20-composicao",
              width_cm = 15, height_cm = 9)

  correlations <- feature_correlation(sim, c("support", "p_min", "p_max"))
  save_table(table_feature_correlation(sim, correlations), "q1-correlacao-frequencia")
}

question_2 <- function(sim) {
  cat("\n[Q2] efeito da penalizacao das discordancias (b, c)\n")

  save_figure(plot_disagreement_magnitude(measure_columns(sim)), "q2-discordancia-magnitude",
              width_cm = 16, height_cm = 13)
  save_figure(plot_disagreement_split(measure_columns(sim)), "q2-discordancia-reparticao",
              width_cm = 16, height_cm = 13)

  ## Kulczynski II é a média aritmética das duas condicionais e Ochiai é a média
  ## geométrica das mesmas duas, então o vão entre eles nunca é negativo e cresce com o
  ## desequilíbrio entre as marginais.
  if (all(c("kulczynski2", "ochiai") %in% measure_columns(sim))) {
    save_figure(plot_divergence(sim, "kulczynski2", "ochiai", "imbalance"),
                "q2-vao-kulczynski-ochiai", width_cm = 15, height_cm = 10)
    save_table(table_divergence(sim, "kulczynski2", "ochiai", "imbalance"),
               "q2-vao-kulczynski-ochiai")
  }

  correlations <- feature_correlation(sim, c("disagreement", "imbalance", "support"))
  save_figure(plot_by_feature(sim, "disagreement"), "q2-discordancia-dados-reais",
              width_cm = 16, height_cm = 13)
  save_table(table_feature_correlation(sim, correlations), "q2-sensibilidade-discordancia")
}

question_3 <- function(sim) {
  cat("\n[Q3] sensibilidade a cada componente\n")

  sensitivity <- component_sensitivity(sim, measure_columns(sim))

  ## Elasticidade: variação relativa por variação relativa. É a leitura que separa as
  ## fórmulas, porque não depende de a célula ser grande ou pequena.
  profile <- sensitivity_profile(sensitivity, "elasticity")
  save_figure(plot_component_sensitivity(profile, measure_columns(sim), "elasticity"),
              "q3-sensibilidade-componentes", width_cm = 15, height_cm = 10)
  save_figure(plot_sensitivity_consistency(sensitivity, "elasticity"),
              "q3-sensibilidade-por-conjunto", width_cm = 16, height_cm = 11)
  save_table(table_component_sensitivity(profile, "elasticity"),
             "q3-sensibilidade-componentes")

  ## A mesma perturbação lida por instância acrescentada. Responde a outra pergunta, a de
  ## quanto uma observação a mais move a medida, e o contraste entre as duas figuras é
  ## em si um resultado: em dados esparsos quase toda a resposta por instância vai para
  ## a, porque a é a célula pequena.
  per_instance <- sensitivity_profile(sensitivity, "standardized")
  save_figure(plot_component_sensitivity(per_instance, measure_columns(sim),
                                         "standardized"),
              "q3-sensibilidade-por-instancia", width_cm = 15, height_cm = 10)
  save_table(table_component_sensitivity(per_instance, "standardized"),
             "q3-sensibilidade-por-instancia")
  invisible(profile)
}

question_4 <- function(sim, contrast) {
  cat("\n[Q4] robustez a esparsidade\n")

  save_figure(plot_absence_synthetic(measure_columns(sim)), "q4-inflacao-d-sintetica",
              width_cm = 16, height_cm = 13)

  ## A mesma inflação sobre os conjuntos reais do bloco.
  robustness <- padding_robustness(sim)

  save_figure(plot_padding_value(robustness), "q4-inflacao-d-real",
              width_cm = 16, height_cm = 13)
  save_figure(plot_padding_stability(robustness), "q4-estabilidade-ranking",
              width_cm = 16, height_cm = 13)
  save_table(table_sparsity_robustness(robustness), "q4-robustez-esparsidade")

  ## Escada de densidade: o bloco no degrau do meio e os conjuntos de contraste nos
  ## extremos, duas ordens de grandeza de densidade ao todo. Sem contraste, a escada é o
  ## próprio bloco, quando ele já varia em densidade.
  ladder <- if (length(contrast) > 0) {
    similarities(c(datasets_in(sim), contrast), measure_columns(sim))
  } else {
    sim
  }
  collapse <- value_collapse(ladder, measure_columns(ladder))
  properties <- properties_table(datasets_in(ladder))
  save_figure(plot_collapse(collapse, properties), "q4-colapso",
              width_cm = 15, height_cm = 10)
  save_figure(plot_distribution_by_dataset(ladder), "q4-escada-densidade",
              width_cm = 16, height_cm = 16)
  save_table(table_collapse(collapse, discrimination(ladder)), "q4-colapso")
  invisible(robustness)
}

question_5 <- function(sim) {
  cat("\n[Q5] rotulos raros e rotulos frequentes\n")

  paired <- with_independence(sim, measure_columns(sim))
  bias <- frequency_bias(sim, measure_columns(sim))
  cells <- frequency_cells(sim, measure_columns(sim))

  save_figure(plot_independence_reference(paired), "q5-referencia-independencia",
              width_cm = 16, height_cm = 13)
  save_figure(plot_frequency_bias(bias), "q5-vies-antes-depois",
              width_cm = 15, height_cm = 9)
  save_figure(plot_frequency_cells(cells, measure_columns(sim)),
              "q5-estratos-frequencia", width_cm = 16, height_cm = 12)
  save_figure(plot_by_feature(sim, "p_min", bands = tercile_bands()),
              "q5-tercis-frequencia", width_cm = 16, height_cm = 13)
  save_table(table_frequency_bias(bias), "q5-vies-frequencia")
  save_table(table_frequency_cells(cells), "q5-estratos-frequencia")
  invisible(bias)
}

question_6 <- function(sim, profile, robustness, bias, contrast) {
  cat("\n[Q6] sintese: as oito medidas sao redundantes entre si?\n")

  ag <- agreement(sim)
  clustering <- cluster_measures(sim)
  save_figure(plot_correlation(sim, clustering), "q6-correlacao-medidas",
              width_cm = 16, height_cm = 12)
  save_figure(plot_dendrogram(sim, clustering), "q6-dendrograma-medidas")
  save_figure(plot_top_overlap(sim, ag), "q6-concordancia-topo",
              width_cm = 16, height_cm = 12)
  save_table(table_agreement(sim, ag), "q6-concordancia-medidas")
  save_table(table_clusters(sim, clustering), "q6-grupos-redundantes")

  if (!is.null(profile) && !is.null(robustness) && !is.null(bias)) {
    ladder <- if (length(contrast) > 0) {
      similarities(c(datasets_in(sim), contrast), measure_columns(sim))
    } else {
      sim
    }
    save_table(table_measure_profile(profile, robustness, bias,
                                     value_collapse(ladder, measure_columns(ladder))),
               "q6-carteira-medidas")
  }
}

## ---------------------------------------------------------------------------------

main <- function() {
  options <- parse_arguments(commandArgs(trailingOnly = TRUE))
  questions <- if (is.null(options$questions)) QUESTIONS else options$questions
  measures <- if (is.null(options$measures)) QUESTION_MEASURES else options$measures

  block <- if (is.null(options$datasets)) {
    selection <- matched_block()
    save_table_later <- selection
    selection$candidates$name[selection$chosen]
  } else {
    save_table_later <- NULL
    options$datasets
  }
  contrast <- if (is.null(options$contrast)) {
    intersect(CONTRAST_DATASETS, datasets_computable())
  } else {
    options$contrast
  }
  contrast <- setdiff(contrast, block)

  ## A contingência é o único resultado caro deste repositório, e vem do cache. O que
  ## ainda não estiver calculado é calculado aqui, para o script bastar por si.
  missing <- setdiff(c(block, contrast), datasets_available())
  for (name in missing) {
    cat("Sem contingencia para ", name, ", calculando agora\n", sep = "")
    build_contingency(name)
  }

  configure_output(FIGURES_QUESTIONS)
  configure_tables(TABLES_QUESTIONS)
  start <- Sys.time()

  sim <- similarities(block, measures)
  cat("Bloco pareado: ", length(block), " (", paste(block, collapse = ", "), ")\n",
      sep = "")
  cat("Contraste: ", if (length(contrast) > 0) paste(contrast, collapse = ", ") else "-",
      "\n", sep = "")
  cat("Medidas: ", paste(measure_columns(sim), collapse = ", "), "\n", sep = "")
  cat("Pares no bloco: ", nrow(sim), "\n", sep = "")
  cat("Perguntas: ", paste(questions, collapse = ", "), "\n", sep = "")

  if (!is.null(save_table_later)) {
    save_table(matched_table(save_table_later), "q0-selecao-pareada")
  }

  if ("q1" %in% questions) question_1(sim)
  if ("q2" %in% questions) question_2(sim)
  profile <- if ("q3" %in% questions) question_3(sim) else NULL
  robustness <- if ("q4" %in% questions) question_4(sim, contrast) else NULL
  bias <- if ("q5" %in% questions) question_5(sim) else NULL
  if ("q6" %in% questions) question_6(sim, profile, robustness, bias, contrast)

  cat("\n", OUTPUT$total, " figura(s), ", TABLE_CONFIG$total, " tabela(s), ",
      round(as.numeric(difftime(Sys.time(), start, units = "secs")), 1), "s\n", sep = "")
}

## Só executa quando chamado pelo Rscript. Com source(), a partir de outro script,
## apenas define as funções das perguntas.
if (!interactive() && sys.nframe() == 0) {
  main()
}
