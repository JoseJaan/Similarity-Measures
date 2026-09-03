## Comparação entre medidas: concordância de valor contra concordância de ranking.
##
## Duas medidas podem dar números muito diferentes e ordenar os pares de rótulos da mesma
## forma, ou dar números parecidos e ordenar de forma distinta. As duas situações têm
## consequências opostas para quem usa a medida, e por isso são medidas separadamente.

DIVERGENCE_CUT <- 0.15

analysis_agreement <- function(mode) {
  cat("\n[agreement] valores e rankings\n")
  datasets <- datasets_for_mode(mode)
  labels <- measures_for_mode(mode)
  agreement <- agreement_per_dataset(mode, datasets)
  discrimination <- discrimination_per_dataset(mode, datasets)

  figure_distribution(mode, datasets)
  figure_distribution_per_dataset(mode, datasets)
  figure_value_against_ranking(agreement, labels)
  figure_top_agreement(agreement, labels)
  figure_discriminative_power(discrimination, labels)
  table_measures_summary(mode, datasets)
  table_agreement(agreement, labels, datasets)
  table_discriminative_power(discrimination, labels, datasets)
}

## Um bloco de estatísticas por conjunto de dados, calculado uma vez e reaproveitado.
agreement_per_dataset <- function(mode, datasets) {
  with_cache(paste0("agreement_", mode), {
    do.call(rbind, lapply(datasets, function(ds) {
      cbind(dataset = ds, agreement_between_measures(value_matrix(mode, ds)),
            stringsAsFactors = FALSE)
    }))
  })
}

discrimination_per_dataset <- function(mode, datasets) {
  with_cache(paste0("discrimination_", mode), {
    do.call(rbind, lapply(datasets, function(ds) {
      cbind(dataset = ds, discriminative_power(value_matrix(mode, ds)),
            stringsAsFactors = FALSE)
    }))
  })
}

order_by_median <- function(d) {
  medians <- tapply(d$median, d$measure_name, stats::median, na.rm = TRUE)
  names(sort(medians))
}

## Os quartis vêm do resumo gravado por 02-compute-similarities.R, calculado sobre todos
## os pares. Desenhar a caixa a partir deles é exato e evita reler centenas de milhares de
## linhas para recalcular uma estatística que já está pronta.
boxes_from_summary <- function(mode) {
  d <- load_consolidated(mode)
  d$measure_name <- factor(d$measure_name, levels = order_by_median(d))
  d
}

figure_distribution <- function(mode, datasets) {
  d <- boxes_from_summary(mode)
  aggregated <- do.call(rbind, lapply(split(d, d$measure_name, drop = TRUE),
    function(block) {
      data.frame(measure_name = as.character(block$measure_name[1]),
                 family = block$family[1],
                 min = min(block$min, na.rm = TRUE),
                 q1 = stats::median(block$q1, na.rm = TRUE),
                 median = stats::median(block$median, na.rm = TRUE),
                 q3 = stats::median(block$q3, na.rm = TRUE),
                 max = max(block$max, na.rm = TRUE),
                 stringsAsFactors = FALSE)
    }))
  aggregated$measure_name <- factor(aggregated$measure_name, levels = levels(d$measure_name))

  p <- ggplot(aggregated, aes(x = measure_name, fill = family)) +
    geom_boxplot(aes(ymin = min, lower = q1, middle = median, upper = q3,
                     ymax = max), stat = "identity", linewidth = 0.25,
                 colour = INK_SECONDARY, width = 0.62) +
    scale_family("fill") +
    scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.25),
                       labels = decimal_label(2)) +
    coord_flip() +
    labs(x = NULL, y = "Similaridade entre pares de rótulos",
         caption = paste0("Quartis calculados sobre todos os pares de cada conjunto e ",
                          "resumidos pela mediana dos ", length(datasets),
                          " conjuntos. As hastes vão ao menor mínimo e ao maior máximo ",
                          "observados.")) +
    theme_project() +
    theme(panel.grid.major.y = element_blank())
  save_figure(p, "medidas-distribuicao")
}

figure_distribution_per_dataset <- function(mode, datasets) {
  d <- boxes_from_summary(mode)
  p <- ggplot(d, aes(x = measure_name, fill = family)) +
    geom_boxplot(aes(ymin = min, lower = q1, middle = median, upper = q3,
                     ymax = max), stat = "identity", linewidth = 0.2,
                 colour = INK_SECONDARY, width = 0.65) +
    scale_family("fill") +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0), expand = expansion(mult = 0.08)) +
    coord_flip() +
    facet_wrap(~ dataset, ncol = 4) +
    labs(x = NULL, y = "Similaridade entre pares de rótulos",
         caption = paste0("Caixa do primeiro ao terceiro quartil, hastes até o mínimo e ",
                          "o máximo, sobre todos os pares de cada um dos ",
                          length(datasets), " conjuntos.")) +
    theme_project(base_size = 9) +
    theme(panel.grid.major.y = element_blank())
  save_figure(p, "medidas-distribuicao-por-dataset", height_cm = 16)
}

name_pair <- function(agreement, labels) {
  translate <- stats::setNames(labels$measure_name, labels$measure)
  paste(translate[agreement$measure_a], translate[agreement$measure_b], sep = " x ")
}

## O gráfico central do eixo. Cada ponto é um par de medidas dentro de um conjunto de
## dados. Acima da diagonal estão as medidas que ordenam os pares de forma parecida
## embora atribuam valores diferentes; abaixo dela, o caso oposto.
figure_value_against_ranking <- function(agreement, labels) {
  data <- agreement
  data$divergent <- abs(data$spearman - data$pearson) > DIVERGENCE_CUT

  p <- ggplot(data, aes(x = pearson, y = spearman)) +
    geom_abline(slope = 1, intercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_point(aes(colour = divergent), size = 1.1, alpha = 0.7, stroke = 0) +
    scale_colour_manual(NULL,
                        values = c(`FALSE` = INK_SOFT,
                                   `TRUE` = unname(FAMILY_COLORS[["Correlação"]])),
                        labels = c(`FALSE` = "Valor e ranking concordam",
                                   `TRUE` = "Valor e ranking divergem")) +
    scale_x_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5),
                       labels = decimal_label(1)) +
    scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5),
                       labels = decimal_label(1)) +
    labs(x = "Correlação de Pearson entre os valores",
         y = "Correlação de Spearman entre os rankings",
         caption = paste0("Um ponto por par de medidas em cada um dos ",
                          length(unique(data$dataset)), " conjuntos de dados, ",
                          nrow(data), " pontos. A reta é a identidade; divergência ",
                          "marcada acima de ", format(DIVERGENCE_CUT), ".")) +
    theme_project(base_size = 9)
  save_figure(p, "valor-contra-ranking", height_cm = 10)
}

## Espelha os pares de medidas numa matriz quadrada, resumindo os conjuntos pela mediana.
pair_matrix <- function(agreement, labels, column) {
  measures <- labels$measure
  M <- matrix(NA_real_, length(measures), length(measures),
              dimnames = list(labels$measure_name, labels$measure_name))
  aggregated <- stats::aggregate(agreement[[column]],
                                 by = list(a = agreement$measure_a,
                                           b = agreement$measure_b),
                                 FUN = stats::median, na.rm = TRUE)
  ia <- match(aggregated$a, measures)
  ib <- match(aggregated$b, measures)
  M[cbind(ia, ib)] <- aggregated$x
  M[cbind(ib, ia)] <- aggregated$x
  diag(M) <- 1
  M
}

matrix_heatmap <- function(M, name, scale_title, caption, limits = c(0, 1)) {
  data <- expand.grid(row = rownames(M), column = colnames(M),
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  data$value <- as.vector(M)
  data$row <- factor(data$row, levels = rev(rownames(M)))
  data$column <- factor(data$column, levels = colnames(M))

  p <- ggplot(data, aes(x = column, y = row, fill = value)) +
    geom_tile(colour = BACKGROUND, linewidth = 0.7) +
    geom_text(aes(label = formatC(value, format = "f", digits = 2, decimal.mark = ","),
                  colour = ink_on(abs(value), cut = 0.7)), size = 2) +
    scale_colour_identity() +
    scale_sequential(scale_title, limits = limits) +
    labs(x = NULL, y = NULL, caption = caption) +
    theme_project(base_size = 8) +
    theme(panel.grid.major = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.line = element_blank(), axis.ticks = element_blank())
  save_figure(p, name, width_cm = 16, height_cm = 12)
}

figure_top_agreement <- function(agreement, labels) {
  matrix_heatmap(
    pair_matrix(agreement, labels, "top"),
    "concordancia-topo", "Sobreposição",
    paste0("Sobreposição de Jaccard entre os ", TOP_SIZE,
           " pares de rótulos mais similares segundo cada medida, mediana dos ",
           length(unique(agreement$dataset)), " conjuntos de dados. Um valor baixo ",
           "significa que as duas medidas apontam rótulos diferentes como os mais ",
           "próximos."))
}

figure_discriminative_power <- function(discrimination, labels) {
  data <- discrimination
  data$measure_name <- stats::setNames(labels$measure_name, labels$measure)[data$measure]
  data$family <- stats::setNames(labels$family, labels$measure)[data$measure]
  order_ <- names(sort(tapply(data$entropy, data$measure_name, stats::median,
                              na.rm = TRUE)))
  data$measure_name <- factor(data$measure_name, levels = order_)

  p <- ggplot(data, aes(x = measure_name, y = entropy)) +
    stat_summary(fun = stats::median, geom = "crossbar", width = 0.55, linewidth = 0.25,
                 colour = INK_SECONDARY) +
    geom_point(aes(colour = family), size = 1.2, alpha = 0.8, stroke = 0) +
    scale_family("colour") +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       labels = decimal_label(2)) +
    coord_flip() +
    labs(x = NULL, y = "Entropia normalizada da distribuição dos valores",
         caption = paste0("Um ponto por conjunto de dados, traço na mediana dos ",
                          length(unique(data$dataset)), " conjuntos. Valores próximos ",
                          "de zero indicam que a medida concentra quase todos os pares ",
                          "na mesma faixa e perde poder de separação.")) +
    theme_project(base_size = 9) +
    theme(panel.grid.major.y = element_blank())
  save_figure(p, "poder-discriminativo", height_cm = 10)
}

table_measures_summary <- function(mode, datasets) {
  d <- load_consolidated(mode)
  order_ <- order_by_median(d)
  aggregate_ <- function(column, f = stats::median) {
    vapply(order_, function(name) f(d[[column]][d$measure_name == name], na.rm = TRUE),
           numeric(1))
  }
  table_ <- data.frame(
    measure = order_,
    family = vapply(order_, function(name) d$family[d$measure_name == name][1],
                    character(1)),
    median = aggregate_("median"),
    mean = aggregate_("mean"),
    sd = aggregate_("sd"),
    iqr = aggregate_("iqr"),
    min = aggregate_("min", min),
    max = aggregate_("max", max),
    prop_above_0_5 = aggregate_("prop_above_0_5"),
    stringsAsFactors = FALSE
  )
  save_table(
    table_[order(table_$median), , drop = FALSE], "resumo-medidas",
    caption = paste0("Comportamento das ", length(order_), " medidas. Cada coluna traz a ",
                     "mediana da estatística entre os ", length(datasets),
                     " conjuntos de dados, exceto mínimo e máximo, que são os extremos ",
                     "observados."),
    column_labels = c("Medida", "Família", "Mediana", "Média", "Desvio padrão",
                      "IQR", "Mínimo", "Máximo", "Acima de 0,5"),
    align = c("l", "l", "r", "r", "r", "r", "r", "r", "r"),
    size = "\\footnotesize"
  )
}

table_agreement <- function(agreement, labels, datasets) {
  blocks <- split(agreement, paste(agreement$measure_a, agreement$measure_b))
  aggregated <- do.call(rbind, lapply(blocks, function(block) {
    data.frame(pair = name_pair(block[1, , drop = FALSE], labels),
               pearson = stats::median(block$pearson, na.rm = TRUE),
               spearman = stats::median(block$spearman, na.rm = TRUE),
               kendall = stats::median(block$kendall, na.rm = TRUE),
               mae = stats::median(block$mae, na.rm = TRUE),
               wasserstein = stats::median(block$wasserstein, na.rm = TRUE),
               top = stats::median(block$top, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  aggregated$difference <- aggregated$spearman - aggregated$pearson
  aggregated <- aggregated[order(-abs(aggregated$difference)), , drop = FALSE]

  save_table(
    aggregated[, c("pair", "pearson", "spearman", "kendall", "mae", "wasserstein", "top",
                   "difference")],
    "concordancia-medidas",
    caption = paste0("Concordância entre pares de medidas, mediana dos ",
                     length(datasets), " conjuntos de dados, ordenada pela diferença ",
                     "entre ranking e valor. Wasserstein é a distância entre as duas ",
                     "distribuições depois de normalizadas para o intervalo unitário; ",
                     "topo é a sobreposição entre os ", TOP_SIZE, " pares mais ",
                     "similares; MAE é o erro absoluto médio par a par sobre as medidas ",
                     "normalizadas. Kendall é estimado sobre no máximo ", KENDALL_LIMIT,
                     " pares por conjunto."),
    column_labels = c("Par de medidas", "Pearson", "Spearman", "Kendall", "MAE",
                      "Wasserstein", "Topo", "Spearman menos Pearson"),
    align = c("l", "r", "r", "r", "r", "r", "r", "r"),
    size = "\\scriptsize"
  )
  cat("  ", sum(abs(aggregated$difference) > DIVERGENCE_CUT), " de ", nrow(aggregated),
      " pares de medidas com valor e ranking divergentes\n", sep = "")
}

table_discriminative_power <- function(discrimination, labels, datasets) {
  translate <- stats::setNames(labels$measure_name, labels$measure)
  aggregated <- do.call(rbind, lapply(split(discrimination, discrimination$measure),
    function(block) {
      data.frame(measure = translate[[block$measure[1]]],
                 sd = stats::median(block$sd, na.rm = TRUE),
                 iqr = stats::median(block$iqr, na.rm = TRUE),
                 prop_distinct = stats::median(block$prop_distinct, na.rm = TRUE),
                 entropy = stats::median(block$entropy, na.rm = TRUE),
                 stringsAsFactors = FALSE)
    }))
  aggregated <- aggregated[order(-aggregated$entropy), , drop = FALSE]

  save_table(
    aggregated, "poder-discriminativo",
    caption = paste0("Poder de discriminação das medidas, mediana dos ", length(datasets),
                     " conjuntos de dados. A proporção de valores distintos e a entropia ",
                     "normalizada indicam o quanto a medida separa os pares em vez de ",
                     "concentrá-los numa mesma faixa."),
    column_labels = c("Medida", "Desvio padrão", "IQR", "Valores distintos",
                      "Entropia normalizada"),
    align = c("l", "r", "r", "r", "r"),
    size = "\\footnotesize"
  )
}
