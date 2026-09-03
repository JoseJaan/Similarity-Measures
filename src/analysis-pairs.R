## Relação entre as medidas e as características dos dados, no nível do par de rótulos.
##
## No nível do conjunto de dados há uma observação por conjunto, o que não sustenta
## inferência. No nível do par há de centenas a centenas de milhares de observações por
## conjunto, e cada par tem as suas próprias características locais derivadas de
## (a, b, c, d): frequência dos dois rótulos, coocorrência, ausência conjunta, covariância
## e lift.
## É aqui que a pergunta sobre o efeito da esparsidade e dos rótulos raros pode ser
## respondida com evidência.

PAIR_FEATURES <- c("p_min", "p_max", "imbalance", "support",
                   "local_sparsity", "disagreement", "covariance", "lift")

SPARSITY_BINS <- 12
TERCILE_LABELS <- c("Raros", "Intermediários", "Frequentes")

analysis_pairs <- function(mode) {
  cat("\n[pairs] caracteristicas locais dos pares de rotulos\n")
  datasets <- datasets_for_mode(mode)
  labels <- measures_for_mode(mode)

  correlations <- correlation_with_features(mode, datasets)
  figure_feature_correlation(correlations, labels, datasets)
  figure_feature_consistency(correlations, labels, datasets)
  figure_frequency_bias(mode, datasets, labels)
  figure_joint_absence_effect(mode, datasets, labels)
  table_feature_correlation(correlations, labels, datasets)
}

## Spearman entre o valor de cada medida e cada característica local, dentro de cada
## conjunto de dados. O conjunto é a unidade de replicação: o que interessa é o sinal
## se repetir, não a magnitude num conjunto isolado.
correlation_with_features <- function(mode, datasets) {
  with_cache(paste0("feature_correlation_", mode), {
    measures <- measures_for_mode(mode)$measure
    do.call(rbind, lapply(datasets, function(ds) {
      pairs <- load_pairs(mode, ds)
      do.call(rbind, lapply(measures, function(measure) {
        value <- pairs[[measure]]
        do.call(rbind, lapply(PAIR_FEATURES, function(feature) {
          x <- pairs[[feature]]
          ok <- is.finite(value) & is.finite(x)
          rho <- if (sum(ok) > 2 && stats::sd(value[ok]) > 0 && stats::sd(x[ok]) > 0) {
            suppressWarnings(stats::cor(value[ok], x[ok], method = "spearman"))
          } else {
            NA_real_
          }
          data.frame(dataset = ds, measure = measure, feature = feature,
                     rho = rho, n = sum(ok), stringsAsFactors = FALSE)
        }))
      }))
    }))
  })
}

factor_feature <- function(x) {
  factor(unname(FEATURE_LABELS[x]),
         levels = unname(FEATURE_LABELS[PAIR_FEATURES]))
}

factor_measure <- function(x, labels) {
  translate <- stats::setNames(labels$measure_name, labels$measure)
  factor(unname(translate[x]), levels = rev(labels$measure_name))
}

figure_feature_correlation <- function(correlations, labels, datasets) {
  aggregated <- stats::aggregate(rho ~ measure + feature, data = correlations,
                                 FUN = stats::median, na.rm = TRUE,
                                 na.action = stats::na.omit)
  aggregated$feature <- factor_feature(aggregated$feature)
  aggregated$measure <- factor_measure(aggregated$measure, labels)

  p <- ggplot(aggregated, aes(x = feature, y = measure, fill = rho)) +
    geom_tile(colour = BACKGROUND, linewidth = 0.7) +
    geom_text(aes(label = formatC(rho, format = "f", digits = 2, decimal.mark = ","),
                  colour = ink_on(abs(rho), cut = 0.7)), size = 2.2) +
    scale_colour_identity() +
    scale_diverging("Correlação de Spearman") +
    labs(x = NULL, y = NULL,
         caption = paste0("Mediana, entre os ", length(datasets), " conjuntos de dados, ",
                          "da correlação calculada dentro de cada conjunto sobre todos ",
                          "os seus pares de rótulos. Cada conjunto contribui com uma ",
                          "correlação por célula.")) +
    theme_project(base_size = 8) +
    theme(panel.grid.major = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1),
          axis.line = element_blank(), axis.ticks = element_blank())
  save_figure(p, "pares-correlacao-caracteristicas", width_cm = 16, height_cm = 10)
}

## O heatmap mostra a mediana; esta figura mostra se o valor se repete entre conjuntos.
## Uma caixa estreita longe de zero é o resultado forte: o comportamento é da medida,
## não do conjunto de dados.
figure_feature_consistency <- function(correlations, labels, datasets) {
  data <- correlations[is.finite(correlations$rho), , drop = FALSE]
  data$feature <- factor_feature(data$feature)
  data$measure <- factor_measure(data$measure, labels)
  translate <- stats::setNames(labels$family, labels$measure)
  data$family <- translate[correlations$measure[is.finite(correlations$rho)]]

  p <- ggplot(data, aes(x = measure, y = rho, fill = family)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_boxplot(outlier.size = 0.3, outlier.stroke = 0, linewidth = 0.2,
                 colour = INK_SECONDARY, width = 0.65) +
    scale_family("fill") +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    coord_flip() +
    facet_wrap(~ feature, ncol = 3) +
    labs(x = NULL, y = "Correlação de Spearman com a característica do par",
         caption = paste0("Uma observação por conjunto de dados, ", length(datasets),
                          " no total. Caixas estreitas e afastadas de zero indicam ",
                          "comportamento próprio da medida, não do conjunto.")) +
    theme_project(base_size = 8) +
    theme(panel.grid.major.y = element_blank())
  save_figure(p, "pares-consistencia-caracteristicas", width_cm = 16, height_cm = 14)
}

## Quartis por faixa, calculados conjunto a conjunto e só depois reunidos, para não
## carregar todos os pares de todos os conjuntos ao mesmo tempo.
summarize_by_band <- function(mode, datasets, band_column, bands) {
  measures <- measures_for_mode(mode)$measure
  do.call(rbind, lapply(datasets, function(ds) {
    pairs <- load_pairs(mode, ds)
    group <- bands(pairs[[band_column]])
    do.call(rbind, lapply(measures, function(measure) {
      value <- pairs[[measure]]
      do.call(rbind, lapply(levels(group), function(level) {
        v <- value[group == level & is.finite(value)]
        if (length(v) == 0) return(NULL)
        q <- stats::quantile(v, c(0.25, 0.5, 0.75), names = FALSE)
        data.frame(dataset = ds, measure = measure, band = level,
                   q1 = q[1], median = q[2], q3 = q[3], n = length(v),
                   stringsAsFactors = FALSE)
      }))
    }))
  }))
}

## Tercis calculados dentro de cada conjunto: "raro" é relativo ao próprio conjunto,
## porque a frequência típica de um rótulo muda muito de um conjunto para outro.
terciles_of <- function(v) {
  cuts <- unique(stats::quantile(v, c(0, 1/3, 2/3, 1), na.rm = TRUE))
  if (length(cuts) < 4) {
    return(factor(rep(TERCILE_LABELS[2], length(v)), levels = TERCILE_LABELS))
  }
  cut(v, breaks = cuts, labels = TERCILE_LABELS, include.lowest = TRUE)
}

figure_frequency_bias <- function(mode, datasets, labels) {
  data <- summarize_by_band(mode, datasets, "p_min", terciles_of)
  data$band <- factor(data$band, levels = TERCILE_LABELS)
  data$measure <- factor_measure(data$measure, labels)

  p <- ggplot(data, aes(x = band, y = median, colour = band)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_linerange(aes(ymin = q1, ymax = q3), linewidth = 0.35, alpha = 0.55) +
    geom_point(size = 0.9, stroke = 0) +
    scale_colour_manual(NULL, values = stats::setNames(
      c(unname(FAMILY_COLORS[["Correlação"]]), INK_SOFT,
        unname(FAMILY_COLORS[["Coocorrência"]])), TERCILE_LABELS)) +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    facet_wrap(~ measure, ncol = 4) +
    labs(x = "Tercil do par pela frequência do seu rótulo mais raro",
         y = "Similaridade",
         caption = paste0("Ponto na mediana, haste do primeiro ao terceiro quartil. ",
                          "Um ponto por conjunto de dados e por tercil, ",
                          length(datasets), " conjuntos. Os tercis são calculados ",
                          "dentro de cada conjunto.")) +
    theme_project(base_size = 8) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  save_figure(p, "pares-vies-rotulos-raros", width_cm = 16, height_cm = 13)
}

sparsity_bands <- function(v) {
  cut(v, breaks = seq(0, 1, length.out = SPARSITY_BINS + 1), include.lowest = TRUE)
}

## Substitui o gráfico anterior de Jaccard contra as medidas que somam d: em vez de
## comparar duas medidas, mede diretamente como o valor de cada uma responde à fração
## de instâncias em que nenhum dos dois rótulos aparece.
figure_joint_absence_effect <- function(mode, datasets, labels) {
  data <- summarize_by_band(mode, datasets, "local_sparsity", sparsity_bands)
  data$center <- as.numeric(sub("^[\\[(]([0-9.e-]+),.*$", "\\1", data$band)) +
    0.5 / SPARSITY_BINS
  translate <- stats::setNames(labels$family, labels$measure)
  data$family <- translate[data$measure]
  data$measure <- factor_measure(data$measure, labels)

  p <- ggplot(data, aes(x = center, y = median, colour = family, group = dataset)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_line(linewidth = 0.3, alpha = 0.7) +
    scale_family("colour") +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                       labels = decimal_label(1)) +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    facet_wrap(~ measure, ncol = 4) +
    labs(x = "Ausência conjunta do par, d/n",
         y = "Mediana da similaridade na faixa",
         caption = paste0("Uma linha por conjunto de dados, ", length(datasets),
                          " no total, com os pares agrupados em ",
                          SPARSITY_BINS, " faixas de d/n. Medidas que somam d ",
                          "sobem com a ausência conjunta; as que o ignoram, não.")) +
    theme_project(base_size = 8)
  save_figure(p, "pares-efeito-ausencia-conjunta", width_cm = 16, height_cm = 13)
}

table_feature_correlation <- function(correlations, labels, datasets) {
  translate <- stats::setNames(labels$measure_name, labels$measure)
  blocks <- split(correlations, paste(correlations$measure, correlations$feature))
  aggregated <- do.call(rbind, lapply(blocks, function(block) {
    rho <- block$rho[is.finite(block$rho)]
    if (length(rho) == 0) return(NULL)
    data.frame(measure = translate[[block$measure[1]]],
               feature = unname(FEATURE_LABELS[block$feature[1]]),
               median = stats::median(rho),
               min = min(rho),
               max = max(rho),
               datasets = length(rho),
               same_sign = sum(sign(rho) == sign(stats::median(rho))),
               stringsAsFactors = FALSE)
  }))
  aggregated <- aggregated[order(-abs(aggregated$median)), , drop = FALSE]

  save_table(
    aggregated, "pares-correlacao-caracteristicas",
    caption = paste0("Correlação de Spearman entre o valor de cada medida e as ",
                     "características do par de rótulos, calculada dentro de cada um dos ",
                     length(datasets), " conjuntos de dados. A coluna de mesmo sinal diz ",
                     "em quantos conjuntos a correlação aponta na mesma direção da ",
                     "mediana, e é o critério de consistência adotado."),
    column_labels = c("Medida", "Característica do par", "Mediana", "Mínimo", "Máximo",
                      "Conjuntos", "Mesmo sinal"),
    align = c("l", "l", "r", "r", "r", "r", "r"),
    size = "\\scriptsize"
  )
  consistent <- sum(aggregated$same_sign == aggregated$datasets &
                      abs(aggregated$median) > 0.3)
  cat("  ", consistent, " de ", nrow(aggregated),
      " relacoes com |rho| acima de 0,3 e mesmo sinal em todos os conjuntos\n", sep = "")
}
