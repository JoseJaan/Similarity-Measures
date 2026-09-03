## Distribuição dos valores e posição dos pares no ranking de cada medida.
##
## São as três perguntas que o resumo por quartis não alcança: como cada medida espalha
## os valores, quais pares ela coloca no topo, e onde esses mesmos pares aparecem quando
## se troca de medida. A última é a versão quantitativa da pergunta sobre um par sair do
## topo ao mudar o cálculo: se ele cai para o meio da distribuição, as duas medidas não
## discordam de grau, discordam do que conta como proximidade.

DENSITY_BINS <- 60

## Subconjunto mostrado na tabela impressa, um representante por família, para a tabela
## caber na largura da página. O CSV traz todas as medidas.
MEASURES_IN_TOP_TABLE <- c("jaccard", "ochiai", "russel_rao", "sokal_michener",
                           "yule_q", "phi")

analysis_ranking <- function(mode) {
  cat("\n[ranking] distribuicao dos valores e posicao dos pares\n")
  datasets <- datasets_for_mode(mode)
  labels <- measures_for_mode(mode)

  figure_density(mode, datasets)
  figure_ranking_position(mode, datasets, labels)
  table_top_and_bottom(mode, datasets, labels)
}

## Contagem por faixa, feita conjunto a conjunto, para não depender de carregar todos os
## pares de todos os conjuntos de uma vez.
density_per_measure <- function(mode, datasets, bins = DENSITY_BINS) {
  measures <- measures_for_mode(mode)
  cuts <- seq(-1, 1, length.out = bins + 1)
  centers <- (utils::head(cuts, -1) + utils::tail(cuts, -1)) / 2
  do.call(rbind, lapply(datasets, function(ds) {
    pairs <- load_pairs(mode, ds)
    do.call(rbind, lapply(seq_len(nrow(measures)), function(k) {
      v <- pairs[[measures$measure[k]]]
      v <- v[is.finite(v)]
      if (length(v) == 0) return(NULL)
      count <- as.integer(table(cut(v, breaks = cuts, include.lowest = TRUE)))
      data.frame(dataset = ds, measure_name = measures$measure_name[k],
                 family = measures$family[k], center = centers,
                 proportion = count / length(v), stringsAsFactors = FALSE)
    }))
  }))
}

figure_density <- function(mode, datasets) {
  data <- density_per_measure(mode, datasets)
  data$measure_name <- factor(data$measure_name,
                              levels = order_by_median(load_consolidated(mode)))

  p <- ggplot(data, aes(x = center, y = proportion, colour = family, group = dataset)) +
    geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_line(linewidth = 0.3, alpha = 0.8) +
    scale_family("colour") +
    scale_x_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    scale_y_continuous(labels = decimal_label(2)) +
    facet_wrap(~ measure_name, ncol = 4, scales = "free_y") +
    labs(x = "Similaridade entre pares de rótulos",
         y = "Proporção dos pares na faixa",
         caption = paste0("Uma linha por conjunto de dados, ", length(datasets),
                          " no total, com os valores agrupados em ", DENSITY_BINS,
                          " faixas. A escala vertical é livre por medida, porque a ",
                          "concentração dos valores varia por ordens de grandeza entre ",
                          "elas.")) +
    theme_project(base_size = 8)
  save_figure(p, "medidas-densidade", width_cm = 16, height_cm = 13)
}

figure_ranking_position <- function(mode, datasets, labels) {
  translate <- stats::setNames(labels$measure_name, labels$measure)
  data <- do.call(rbind, lapply(datasets, function(ds) {
    rows <- relative_top_position(value_matrix(mode, ds))
    if (is.null(rows)) return(NULL)
    cbind(dataset = ds, rows, stringsAsFactors = FALSE)
  }))
  aggregated <- stats::aggregate(percentile ~ source + target, data = data,
                                 FUN = stats::median, na.rm = TRUE)
  aggregated$source <- factor(unname(translate[aggregated$source]),
                              levels = rev(labels$measure_name))
  aggregated$target <- factor(unname(translate[aggregated$target]),
                              levels = labels$measure_name)

  p <- ggplot(aggregated, aes(x = target, y = source, fill = percentile)) +
    geom_tile(colour = BACKGROUND, linewidth = 0.7) +
    geom_text(aes(label = formatC(percentile, format = "f", digits = 2,
                                  decimal.mark = ","),
                  colour = ink_on(1 - percentile, cut = 0.7)), size = 2) +
    scale_colour_identity() +
    scale_sequential("Percentil mediano", limits = c(0, 1)) +
    labs(x = "Posição no ranking desta medida",
         y = "Topo definido por esta medida",
         caption = paste0("Mediana, entre os ", length(datasets), " conjuntos de dados, ",
                          "do percentil que os ", TOP_SIZE, " pares mais similares ",
                          "de cada medida ocupam no ranking das demais. Zero significa ",
                          "que a outra medida também os coloca no topo; 0,5 que os joga ",
                          "para o meio da distribuição.")) +
    theme_project(base_size = 8) +
    theme(panel.grid.major = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.line = element_blank(), axis.ticks = element_blank())
  save_figure(p, "posicao-no-ranking", width_cm = 16, height_cm = 12)
}

## Conjunto de referência da tabela de exemplo: o de número mediano de rótulos entre os
## selecionados, para não ser nem o menor nem o maior.
median_dataset <- function(mode, datasets) {
  d <- load_consolidated(mode)
  labels_per_ds <- vapply(datasets, function(ds) d$n_labels[d$dataset == ds][1],
                          numeric(1))
  datasets[which.min(abs(labels_per_ds - stats::median(labels_per_ds)))]
}

table_top_and_bottom <- function(mode, datasets, labels) {
  ds <- median_dataset(mode, datasets)
  pairs <- load_pairs(mode, ds)
  measures <- labels$measure

  full <- rbind(
    cbind(extreme = "topo",
          pair_ranking(pairs, measures, "jaccard", largest = TRUE)),
    cbind(extreme = "base",
          pair_ranking(pairs, measures, "jaccard", largest = FALSE)))
  utils::write.csv(full, file.path(TABLE_CONFIG$dir, "ranking-completo.csv"),
                   row.names = FALSE, fileEncoding = "UTF-8")

  reduce <- function(raw) {
    out <- data.frame(pair = paste(raw$label_i, raw$label_j, sep = " / "),
                      a = raw$a, d = raw$d, stringsAsFactors = FALSE)
    for (measure in MEASURES_IN_TOP_TABLE) out[[measure]] <- raw[[measure]]
    out
  }

  shared_caption <- paste0(" do conjunto ", ds, ", ordenados por Jaccard. As colunas de ",
                           "medida trazem a posição do par no ranking daquela medida, de ",
                           "1, o mais similar, a ", nrow(pairs), ". Quanto mais a posição ",
                           "muda de uma coluna para outra, mais as duas medidas discordam ",
                           "sobre o que conta como um par próximo.")
  column_labels <- c("Par de rótulos", "a", "d", "Jaccard", "Ochiai", "Russel-Rao",
                     "Sokal-Michener", "Yule Q", "Phi")
  align <- c("l", "r", "r", "r", "r", "r", "r", "r", "r")

  save_table(reduce(pair_ranking(pairs, measures, "jaccard", largest = TRUE)),
             "ranking-topo",
             caption = paste0("Os ", TOP_SIZE, " pares mais similares", shared_caption),
             column_labels = column_labels, align = align,
             digits = 0, size = "\\scriptsize")
  save_table(reduce(pair_ranking(pairs, measures, "jaccard", largest = FALSE)),
             "ranking-base",
             caption = paste0("Os ", TOP_SIZE, " pares menos similares", shared_caption),
             column_labels = column_labels, align = align,
             digits = 0, size = "\\scriptsize")
  cat("  conjunto de referencia do ranking: ", ds, "\n", sep = "")
}
