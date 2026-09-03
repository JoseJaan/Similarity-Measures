## Figuras.
##
## Toda função aqui recebe o resultado de `similarities()` e devolve um objeto ggplot.
## Nenhuma grava arquivo: para isso existe `save_figure(p, "nome")`, chamada à parte.
## Assim a mesma figura serve para olhar no console e para entrar no texto.

## Nomes das medidas como fator, na ordem pedida.
measure_factor <- function(ids, levels_ids, reverse = FALSE) {
  levels_ <- measure_name(levels_ids)
  if (reverse) levels_ <- rev(levels_)
  factor(measure_name(ids), levels = levels_)
}

## Rodapé com o número de conjuntos, presente em quase toda figura.
datasets_note <- function(sim, prefix = "Um ponto por conjunto de dados, ") {
  paste0(prefix, length(datasets_in(sim)), " no total.")
}

## ---------------------------------------------------------------------------------
## Distribuição dos valores
## ---------------------------------------------------------------------------------

## Caixa por medida, montada a partir dos quartis calculados dentro de cada conjunto e
## resumidos pela mediana. Desenhar a caixa a partir deles é exato e evita reprocessar
## centenas de milhares de pares.
plot_distribution <- function(sim, quantiles = measure_quantiles(sim)) {
  aggregated <- do.call(rbind, lapply(split(quantiles, quantiles$measure), function(b) {
    data.frame(measure = b$measure[1], family = b$family[1],
               min = min(b$min, na.rm = TRUE),
               q1 = stats::median(b$q1, na.rm = TRUE),
               median = stats::median(b$median, na.rm = TRUE),
               q3 = stats::median(b$q3, na.rm = TRUE),
               max = max(b$max, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  aggregated <- aggregated[order(aggregated$median), , drop = FALSE]
  aggregated$measure_name <- measure_factor(aggregated$measure, aggregated$measure)

  ggplot(aggregated, aes(x = measure_name, fill = family)) +
    geom_boxplot(aes(ymin = min, lower = q1, middle = median, upper = q3, ymax = max),
                 stat = "identity", linewidth = 0.25, colour = INK_SECONDARY,
                 width = 0.62) +
    scale_family("fill") +
    scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.25),
                       labels = decimal_label(2)) +
    coord_flip() +
    labs(x = NULL, y = "Similaridade entre pares de rótulos",
         caption = paste0("Quartis calculados sobre todos os pares de cada conjunto e ",
                          "resumidos pela mediana dos ", length(datasets_in(sim)),
                          " conjuntos. As hastes vão ao menor mínimo e ao maior máximo ",
                          "observados.")) +
    theme_project() +
    theme(panel.grid.major.y = element_blank())
}

plot_distribution_by_dataset <- function(sim, quantiles = measure_quantiles(sim)) {
  order_ <- names(sort(tapply(quantiles$median, quantiles$measure, stats::median,
                              na.rm = TRUE)))
  quantiles$measure_name <- measure_factor(quantiles$measure, order_)

  ggplot(quantiles, aes(x = measure_name, fill = family)) +
    geom_boxplot(aes(ymin = min, lower = q1, middle = median, upper = q3, ymax = max),
                 stat = "identity", linewidth = 0.2, colour = INK_SECONDARY,
                 width = 0.65) +
    scale_family("fill") +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0), expand = expansion(mult = 0.08)) +
    coord_flip() +
    facet_wrap(~ dataset, ncol = 4) +
    labs(x = NULL, y = "Similaridade entre pares de rótulos",
         caption = paste0("Caixa do primeiro ao terceiro quartil, hastes até o mínimo e ",
                          "o máximo, sobre todos os pares de cada um dos ",
                          length(datasets_in(sim)), " conjuntos.")) +
    theme_project(base_size = 9) +
    theme(panel.grid.major.y = element_blank())
}

## Contagem por faixa, feita conjunto a conjunto.
plot_density <- function(sim, bins = 60) {
  cuts <- seq(-1, 1, length.out = bins + 1)
  centers <- (utils::head(cuts, -1) + utils::tail(cuts, -1)) / 2
  data <- by_dataset(sim, function(block) {
    do.call(rbind, lapply(measure_columns(block), function(id) {
      v <- finite_values(block[[id]])
      if (length(v) == 0) return(NULL)
      count <- as.integer(table(cut(v, breaks = cuts, include.lowest = TRUE)))
      data.frame(measure = id, center = centers, proportion = count / length(v),
                 stringsAsFactors = FALSE)
    }))
  })
  data$family <- measure_family(data$measure)
  data$measure_name <- measure_factor(data$measure, order_by_median(sim))

  ggplot(data, aes(x = center, y = proportion, colour = family, group = dataset)) +
    geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_line(linewidth = 0.3, alpha = 0.8) +
    scale_family("colour") +
    scale_x_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    scale_y_continuous(labels = decimal_label(2)) +
    facet_wrap(~ measure_name, ncol = 4, scales = "free_y") +
    labs(x = "Similaridade entre pares de rótulos",
         y = "Proporção dos pares na faixa",
         caption = paste0("Uma linha por conjunto de dados, ", length(datasets_in(sim)),
                          " no total, com os valores agrupados em ", bins, " faixas. A ",
                          "escala vertical é livre por medida, porque a concentração dos ",
                          "valores varia por ordens de grandeza entre elas.")) +
    theme_project(base_size = 8)
}

## ---------------------------------------------------------------------------------
## Comparação entre medidas
## ---------------------------------------------------------------------------------

DIVERGENCE_CUT <- 0.15

## Duas medidas podem dar números muito diferentes e ordenar os pares da mesma forma, ou
## números parecidos e ordenações distintas. Acima da diagonal está o primeiro caso.
plot_agreement <- function(sim, ag = agreement(sim)) {
  ag$divergent <- abs(ag$spearman - ag$pearson) > DIVERGENCE_CUT

  ggplot(ag, aes(x = pearson, y = spearman)) +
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
                          length(unique(ag$dataset)), " conjuntos de dados, ", nrow(ag),
                          " pontos. A reta é a identidade; divergência marcada acima de ",
                          format(DIVERGENCE_CUT), ".")) +
    theme_project(base_size = 9)
}

## Heatmap de uma matriz quadrada medida x medida.
plot_matrix <- function(M, scale_title, caption = NULL, limits = c(0, 1),
                        diverging = FALSE, base_size = 8) {
  data <- data.frame(
    row = factor(rep(rownames(M), times = ncol(M)), levels = rev(rownames(M))),
    column = factor(rep(colnames(M), each = nrow(M)), levels = colnames(M)),
    value = as.vector(M),
    stringsAsFactors = FALSE
  )
  fill_scale <- if (diverging) {
    scale_diverging(scale_title, limits = limits)
  } else {
    scale_sequential(scale_title, limits = limits)
  }

  ggplot(data, aes(x = column, y = row, fill = value)) +
    geom_tile(colour = BACKGROUND, linewidth = 0.6) +
    geom_text(aes(label = formatC(value, format = "f", digits = 2, decimal.mark = ","),
                  colour = ink_on(abs(value), cut = 0.7)), size = 2) +
    scale_colour_identity() +
    fill_scale +
    labs(x = NULL, y = NULL, caption = caption) +
    theme_project(base_size = base_size) +
    theme(panel.grid.major = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.line = element_blank(), axis.ticks = element_blank())
}

## Correlação entre medidas, com a ordem definida pelo agrupamento hierárquico.
plot_correlation <- function(sim, clustering = cluster_measures(sim)) {
  rho <- clustering$rho
  order_ <- clustering$tree$labels[clustering$tree$order]
  plot_matrix(rho[order_, order_, drop = FALSE], "Correlação de Spearman",
              caption = paste0("Mediana da correlação calculada dentro de cada um dos ",
                               length(datasets_in(sim)), " conjuntos de dados. Ordem ",
                               "definida pelo agrupamento hierárquico."),
              limits = c(-1, 1), diverging = TRUE, base_size = 9)
}

plot_top_overlap <- function(sim, ag = agreement(sim)) {
  plot_matrix(agreement_matrix(sim, "top", ag), "Sobreposição",
              caption = paste0("Sobreposição de Jaccard entre os ", TOP_SIZE,
                               " pares de rótulos mais similares segundo cada medida, ",
                               "mediana dos ", length(datasets_in(sim)),
                               " conjuntos de dados. Um valor baixo significa que as ",
                               "duas medidas apontam rótulos diferentes como os mais ",
                               "próximos."))
}

## Converte um hclust em segmentos, para o dendrograma usar a mesma gramática gráfica
## das demais figuras.
dendrogram_segments <- function(hc) {
  n <- length(hc$order)
  position <- numeric(n)
  position[hc$order] <- seq_len(n)
  x <- numeric(n - 1)
  segments <- vector("list", n - 1)

  coordinate <- function(child) {
    if (child < 0) c(position[-child], 0) else c(x[child], hc$height[child])
  }

  for (k in seq_len(n - 1)) {
    left <- coordinate(hc$merge[k, 1])
    right <- coordinate(hc$merge[k, 2])
    height <- hc$height[k]
    x[k] <- (left[1] + right[1]) / 2
    segments[[k]] <- data.frame(
      x = c(left[1], right[1], left[1]),
      xend = c(left[1], right[1], right[1]),
      y = c(left[2], right[2], height),
      yend = c(height, height, height),
      stringsAsFactors = FALSE
    )
  }

  list(segments = do.call(rbind, segments),
       leaves = data.frame(label = hc$labels[hc$order], position = seq_len(n),
                           stringsAsFactors = FALSE))
}

plot_dendrogram <- function(sim, clustering = cluster_measures(sim)) {
  parts <- dendrogram_segments(clustering$tree)
  leaves <- parts$leaves
  families <- stats::setNames(measure_family(measure_columns(sim)),
                              measure_name(measure_columns(sim)))
  leaves$family <- unname(families[leaves$label])
  max_height <- max(parts$segments$yend)

  ggplot() +
    geom_segment(data = parts$segments, aes(x = x, xend = xend, y = y, yend = yend),
                 colour = INK_SECONDARY, linewidth = 0.3) +
    geom_point(data = leaves, aes(x = position, y = 0, colour = family),
               size = 1.2, stroke = 0) +
    geom_text(data = leaves, aes(x = position, y = -max_height * 0.02, label = label),
              hjust = 1, size = 2.4, colour = INK_PRIMARY) +
    scale_family("colour") +
    scale_y_continuous(limits = c(-max_height * 0.35, max_height * 1.02),
                       breaks = pretty(c(0, max_height), 4),
                       labels = decimal_label(2)) +
    scale_x_continuous(expand = expansion(add = 0.6)) +
    coord_flip() +
    labs(x = NULL, y = "Distância, 1 menos o módulo da correlação",
         caption = paste0("Ligação média sobre a distância 1 menos o módulo da ",
                          "correlação de Spearman, calculada dentro de cada um dos ",
                          length(datasets_in(sim)), " conjuntos e resumida pela ",
                          "mediana.")) +
    theme_project(base_size = 9) +
    theme(panel.grid.major.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.line.y = element_blank())
}

## Uma correlação por par de medidas e por conjunto, para separar redundância real de
## coincidência num conjunto só. Caixa estreita significa que a redundância se repete.
plot_stability <- function(sim, ag = agreement(sim)) {
  data <- ag[is.finite(ag$spearman), , drop = FALSE]
  data$pair <- paste(measure_name(data$measure_a), measure_name(data$measure_b),
                     sep = " x ")
  medians <- tapply(data$spearman, data$pair, stats::median, na.rm = TRUE)
  data$pair <- factor(data$pair, levels = names(sort(medians)))

  ggplot(data, aes(x = pair, y = spearman)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_boxplot(fill = FAMILY_COLORS[["Coocorrência"]], alpha = 0.25,
                 colour = INK_SECONDARY, linewidth = 0.25,
                 outlier.size = 0.4, outlier.stroke = 0, width = 0.65) +
    scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5),
                       labels = decimal_label(1)) +
    coord_flip() +
    labs(x = NULL, y = "Correlação de Spearman entre as duas medidas",
         caption = datasets_note(sim, "Uma observação por conjunto de dados, ")) +
    theme_project(base_size = 7) +
    theme(panel.grid.major.y = element_blank())
}

plot_discrimination <- function(sim, disc = discrimination(sim)) {
  disc$family <- measure_family(disc$measure)
  order_ <- names(sort(tapply(disc$entropy, disc$measure, stats::median, na.rm = TRUE)))
  disc$measure_name <- measure_factor(disc$measure, order_)

  ggplot(disc, aes(x = measure_name, y = entropy)) +
    stat_summary(fun = stats::median, geom = "crossbar", width = 0.55, linewidth = 0.25,
                 colour = INK_SECONDARY) +
    geom_point(aes(colour = family), size = 1.2, alpha = 0.8, stroke = 0) +
    scale_family("colour") +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       labels = decimal_label(2)) +
    coord_flip() +
    labs(x = NULL, y = "Entropia normalizada da distribuição dos valores",
         caption = paste0("Um ponto por conjunto de dados, traço na mediana dos ",
                          length(datasets_in(sim)), " conjuntos. Valores próximos de ",
                          "zero indicam que a medida concentra quase todos os pares na ",
                          "mesma faixa e perde poder de separação.")) +
    theme_project(base_size = 9) +
    theme(panel.grid.major.y = element_blank())
}

plot_ranking_position <- function(sim, positions = ranking_position(sim)) {
  measures <- measure_columns(sim)
  aggregated <- stats::aggregate(percentile ~ source + target, data = positions,
                                 FUN = stats::median, na.rm = TRUE)
  aggregated$source <- measure_factor(aggregated$source, measures, reverse = TRUE)
  aggregated$target <- measure_factor(aggregated$target, measures)

  ggplot(aggregated, aes(x = target, y = source, fill = percentile)) +
    geom_tile(colour = BACKGROUND, linewidth = 0.7) +
    geom_text(aes(label = formatC(percentile, format = "f", digits = 2,
                                  decimal.mark = ","),
                  colour = ink_on(1 - percentile, cut = 0.7)), size = 2) +
    scale_colour_identity() +
    scale_sequential("Percentil mediano", limits = c(0, 1)) +
    labs(x = "Posição no ranking desta medida", y = "Topo definido por esta medida",
         caption = paste0("Mediana, entre os ", length(datasets_in(sim)),
                          " conjuntos de dados, do percentil que os ", TOP_SIZE,
                          " pares mais similares de cada medida ocupam no ranking das ",
                          "demais. Zero significa que a outra medida também os coloca no ",
                          "topo; 0,5 que os joga para o meio da distribuição.")) +
    theme_project(base_size = 8) +
    theme(panel.grid.major = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.line = element_blank(), axis.ticks = element_blank())
}

## Duas medidas uma contra a outra, sobre os pares de rótulos. É a figura mais direta
## para olhar onde exatamente duas medidas discordam.
plot_scatter <- function(sim, x, y, max_points = 4000) {
  data <- sim[is.finite(sim[[x]]) & is.finite(sim[[y]]), , drop = FALSE]
  if (nrow(data) > max_points) {
    set.seed(SAMPLE_SEED)
    data <- data[sort(sample.int(nrow(data), max_points)), , drop = FALSE]
  }

  ggplot(data, aes(x = .data[[x]], y = .data[[y]], colour = local_sparsity)) +
    geom_abline(slope = 1, intercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_point(size = 0.8, alpha = 0.6, stroke = 0) +
    scale_colour_gradientn(colours = SEQUENTIAL_RAMP, name = "Ausência conjunta",
                           labels = decimal_label(2)) +
    facet_wrap(~ dataset, scales = "free") +
    labs(x = measure_name(x), y = measure_name(y),
         caption = paste0("Um ponto por par de rótulos, no máximo ", max_points,
                          " por figura. A reta é a identidade.")) +
    theme_project(base_size = 9)
}

## ---------------------------------------------------------------------------------
## Medidas contra características dos dados
## ---------------------------------------------------------------------------------

feature_factor <- function(x, features = names(FEATURE_LABELS)) {
  factor(unname(FEATURE_LABELS[x]), levels = unname(FEATURE_LABELS[features]))
}

plot_feature_correlation <- function(sim, correlations = feature_correlation(sim)) {
  aggregated <- stats::aggregate(rho ~ measure + feature, data = correlations,
                                 FUN = stats::median, na.rm = TRUE,
                                 na.action = stats::na.omit)
  aggregated$feature <- feature_factor(aggregated$feature)
  aggregated$measure_name <- measure_factor(aggregated$measure, measure_columns(sim),
                                            reverse = TRUE)

  ggplot(aggregated, aes(x = feature, y = measure_name, fill = rho)) +
    geom_tile(colour = BACKGROUND, linewidth = 0.7) +
    geom_text(aes(label = formatC(rho, format = "f", digits = 2, decimal.mark = ","),
                  colour = ink_on(abs(rho), cut = 0.7)), size = 2.2) +
    scale_colour_identity() +
    scale_diverging("Correlação de Spearman") +
    labs(x = NULL, y = NULL,
         caption = paste0("Mediana, entre os ", length(datasets_in(sim)),
                          " conjuntos de dados, da correlação calculada dentro de cada ",
                          "conjunto sobre todos os seus pares de rótulos.")) +
    theme_project(base_size = 8) +
    theme(panel.grid.major = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1),
          axis.line = element_blank(), axis.ticks = element_blank())
}

## O heatmap mostra a mediana; esta figura mostra se o valor se repete entre conjuntos.
## Caixa estreita longe de zero é o resultado forte: o comportamento é da medida, não do
## conjunto de dados.
plot_feature_consistency <- function(sim, correlations = feature_correlation(sim)) {
  data <- correlations[is.finite(correlations$rho), , drop = FALSE]
  data$family <- measure_family(data$measure)
  data$feature <- feature_factor(data$feature)
  data$measure_name <- measure_factor(data$measure, measure_columns(sim), reverse = TRUE)

  ggplot(data, aes(x = measure_name, y = rho, fill = family)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_boxplot(outlier.size = 0.3, outlier.stroke = 0, linewidth = 0.2,
                 colour = INK_SECONDARY, width = 0.65) +
    scale_family("fill") +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    coord_flip() +
    facet_wrap(~ feature, ncol = 3) +
    labs(x = NULL, y = "Correlação de Spearman com a característica do par",
         caption = paste0(datasets_note(sim, "Uma observação por conjunto de dados, "),
                          " Caixas estreitas e afastadas de zero indicam comportamento ",
                          "próprio da medida, não do conjunto.")) +
    theme_project(base_size = 8) +
    theme(panel.grid.major.y = element_blank())
}

## Mediana de cada medida por faixa de uma característica do par. Com `local_sparsity`
## responde à pergunta sobre o efeito da ausência conjunta; com `p_min`, à pergunta
## sobre viés a favor de rótulos raros.
plot_by_feature <- function(sim, feature = "local_sparsity", bands = NULL,
                            summary = NULL) {
  if (is.null(bands)) bands <- equal_bands()
  if (is.null(summary)) summary <- band_summary(sim, feature, bands)
  numeric_band <- !is.na(band_center(summary$band[1]))

  summary$family <- measure_family(summary$measure)
  summary$measure_name <- measure_factor(summary$measure, measure_columns(sim))
  label <- unname(FEATURE_LABELS[feature])
  if (is.na(label)) label <- feature

  if (numeric_band) {
    summary$center <- band_center(summary$band)
    p <- ggplot(summary, aes(x = center, y = median, colour = family, group = dataset)) +
      geom_line(linewidth = 0.3, alpha = 0.7) +
      scale_family("colour") +
      scale_x_continuous(labels = compact_label)
  } else {
    summary$band <- factor(summary$band, levels = unique(summary$band))
    p <- ggplot(summary, aes(x = band, y = median, colour = band)) +
      geom_linerange(aes(ymin = q1, ymax = q3), linewidth = 0.35, alpha = 0.55) +
      geom_point(size = 0.9, stroke = 0) +
      scale_colour_manual(NULL, values = grDevices::colorRampPalette(
        c(FAMILY_COLORS[["Correlação"]], INK_SOFT,
          FAMILY_COLORS[["Coocorrência"]]))(length(unique(summary$band))))
  }

  p +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    facet_wrap(~ measure_name, ncol = 4) +
    labs(x = label, y = "Mediana da similaridade na faixa",
         caption = paste0(datasets_note(sim, "Uma linha por conjunto de dados, "),
                          " Os pares são agrupados em faixas da característica, e cada ",
                          "faixa é resumida pela mediana dentro do conjunto.")) +
    theme_project(base_size = 8)
}

## Divergência entre duas medidas em função de uma característica do par, uma linha por
## conjunto de dados e uma linha grossa na mediana dos conjuntos.
##
## Responde de uma vez a duas coisas que o número único de correlação não separa: o
## tamanho da discordância entre as duas medidas, e se ela cresce com o termo suspeito.
## Linhas paralelas e subindo juntas significam que o efeito é da fórmula, não do
## conjunto de dados.
##
## `identity_line` desenha a reta y = x. Só faz sentido quando a divergência e a
## característica estão na mesma escala, como em Jaccard contra Sokal-Michener sobre d/n:
## ali a reta é a previsão analítica, porque com a pequeno Jaccard tende a zero e
## Sokal-Michener tende a d/n, de modo que a diferença tende à própria d/n.
plot_divergence <- function(sim, x, y, feature = "local_sparsity", bands = equal_bands(),
                            summary = NULL, identity_line = FALSE) {
  if (is.null(summary)) summary <- divergence_by_band(sim, x, y, feature, bands)
  overall <- do.call(rbind, lapply(split(summary, summary$band), function(block) {
    data.frame(center = block$center[1],
               median = stats::median(block$median, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  label <- unname(FEATURE_LABELS[feature])
  if (is.na(label)) label <- feature

  ggplot(summary, aes(x = center, y = median)) +
    (if (identity_line) {
      geom_abline(slope = 1, intercept = 0, colour = AXIS, linewidth = 0.3,
                  linetype = "22")
    } else {
      NULL
    }) +
    geom_line(aes(group = dataset, colour = dataset), linewidth = 0.4, alpha = 0.75) +
    geom_point(aes(colour = dataset), size = 0.9, stroke = 0) +
    geom_line(data = overall, linewidth = 1, colour = INK_PRIMARY) +
    scale_colour_manual(NULL, values = grDevices::colorRampPalette(
      SEQUENTIAL_RAMP)(length(unique(summary$dataset)))) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                       labels = decimal_label(1)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       labels = decimal_label(2)) +
    labs(x = label,
         y = paste0("Divergência mediana entre ", measure_name(x), " e ", measure_name(y)),
         caption = paste0("Módulo da diferença entre as duas medidas sobre o mesmo par ",
                          "de rótulos, resumido pela mediana dentro de cada faixa. Uma ",
                          "linha fina por conjunto de dados, ", length(unique(summary$dataset)),
                          " no total, e a linha grossa na mediana dos conjuntos.")) +
    theme_project(base_size = 9)
}

## ---------------------------------------------------------------------------------
## Medidas contra propriedades globais do conjunto de dados
## ---------------------------------------------------------------------------------

plot_property <- function(sim, property = "density", quantiles = NULL) {
  d <- if (is.null(quantiles)) measures_with_properties(sim) else quantiles
  d$measure_name <- measure_factor(d$measure, measure_columns(sim))
  label <- unname(PROPERTY_LABELS[property])
  if (is.na(label)) label <- property

  ggplot(d, aes(x = .data[[property]], y = median, colour = family,
                group = measure_name)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_line(linewidth = 0.35, alpha = 0.8) +
    geom_point(size = 1.1, stroke = 0) +
    scale_family("colour") +
    scale_x_log10(labels = compact_label) +
    scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5),
                       labels = decimal_label(1)) +
    facet_wrap(~ measure_name, ncol = 4) +
    labs(x = paste0(label, ", escala logarítmica"),
         y = "Mediana da similaridade entre pares",
         caption = paste0(datasets_note(sim), " A linha liga os pontos de uma mesma ",
                          "medida e serve apenas de apoio à leitura.")) +
    theme_project(base_size = 8)
}

plot_property_association <- function(sim, associations = property_association(sim)) {
  data <- associations[is.finite(associations$rho), , drop = FALSE]
  data$measure_name <- measure_factor(data$measure, measure_columns(sim), reverse = TRUE)
  data$property_name <- factor(data$property_name,
                               levels = unname(PROPERTY_LABELS[unique(data$property)]))

  ggplot(data, aes(x = property_name, y = measure_name, fill = rho)) +
    geom_tile(colour = BACKGROUND, linewidth = 0.7) +
    geom_text(aes(label = formatC(rho, format = "f", digits = 2, decimal.mark = ","),
                  colour = ink_on(abs(rho), cut = 0.7)), size = 2) +
    scale_colour_identity() +
    scale_diverging("Correlação de Spearman") +
    labs(x = NULL, y = NULL,
         caption = paste0("Uma observação por conjunto de dados, n = ",
                          length(datasets_in(sim)), ". Com amostra desse tamanho a ",
                          "associação é descritiva: não há teste de significância, e o ",
                          "intervalo por reamostragem está na tabela correspondente.")) +
    theme_project(base_size = 8) +
    theme(panel.grid.major = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.line = element_blank(), axis.ticks = element_blank())
}

## ---------------------------------------------------------------------------------
## Grades controladas
## ---------------------------------------------------------------------------------

## Valor da medida contra qualquer coluna de controle de uma grade de src/synthetic.R,
## com uma linha por nível de uma segunda coluna. Cobre todo o experimento controlado:
## o eixo é a grandeza que se quis isolar, e as facetas são as medidas.
plot_curve <- function(sim, x, colour = NULL, log_x = FALSE, colour_title = colour,
                       digits = 2) {
  long <- stack_measures(sim, keep = intersect(c(x, colour), names(sim)))
  long$measure_name <- measure_factor(long$measure, measure_columns(sim))

  if (is.null(colour)) {
    long$level <- factor("")
    values <- stats::setNames(unname(FAMILY_COLORS[["Coocorrência"]]), "")
    guide <- "none"
  } else {
    levels_ <- sort(unique(long[[colour]]))
    long$level <- factor(formatC(long[[colour]], format = "f", digits = digits,
                                 decimal.mark = ","),
                         levels = formatC(levels_, format = "f", digits = digits,
                                          decimal.mark = ","))
    values <- grDevices::colorRampPalette(
      c(NEGATIVE_POLE, MIDPOINT, POSITIVE_POLE))(length(levels_))
    guide <- "legend"
  }

  p <- ggplot(long, aes(x = .data[[x]], y = value, colour = level, group = level)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_line(linewidth = 0.4) +
    scale_colour_manual(colour_title, values = values, guide = guide) +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    facet_wrap(~ measure_name, ncol = 4) +
    labs(x = x, y = "Valor da medida") +
    theme_project(base_size = 8)

  if (log_x) p + scale_x_log10(labels = compact_label) else p
}
