## Agrupamento de medidas redundantes, seguindo CHA (2007): correlação de Spearman,
## distância 1 menos o módulo da correlação e ligação média.
##
## A correlação entre duas medidas é calculada **dentro** de cada conjunto de dados e
## depois resumida pela mediana. Empilhar os pares de todos os conjuntos numa matriz só
## mistura a variação entre conjuntos com a variação entre medidas e infla a correlação:
## nos dados deste trabalho, Jaccard e Simpson passam de 0,917 na mediana por conjunto
## para 0,998 no empilhado, o que colocaria quase todas as medidas num único grupo
## redundante. A pergunta de interesse é se duas medidas ordenam da mesma forma os pares
## de um mesmo espaço de rótulos, e essa é a versão por conjunto.

REDUNDANCY_CUT <- 0.01

analysis_clustering <- function(mode) {
  cat("\n[clustering] medidas redundantes\n")
  datasets <- datasets_for_mode(mode)
  labels <- measures_for_mode(mode)
  families <- stats::setNames(labels$family, labels$measure_name)
  agreement <- agreement_per_dataset(mode, datasets)

  rho <- pair_matrix(agreement, labels, "spearman")
  rho <- without_missing_correlations(rho)
  hc <- cluster_measures(rho)

  p <- plot_correlation_heatmap(rho, hc$labels[hc$order]) +
    labs(caption = paste0("Mediana da correlação calculada dentro de cada um dos ",
                          length(datasets), " conjuntos de dados. Ordem definida pelo ",
                          "agrupamento hierárquico."))
  save_figure(p, "correlacao-medidas", height_cm = 11)

  pd <- plot_dendrogram(hc, families) +
    labs(caption = paste0("Ligação média sobre a distância 1 menos o módulo da ",
                          "correlação de Spearman."))
  save_figure(pd, "dendrograma-medidas")

  figure_stability(agreement, labels, datasets)
  table_clusters(hc, rho, families)
}

## Descarta as medidas cuja correlação com todas as demais é indefinida. A comparação
## precisa ignorar a diagonal da própria coluna, não a primeira posição do vetor.
without_missing_correlations <- function(rho) {
  missing <- vapply(colnames(rho), function(column) {
    all(is.na(rho[setdiff(rownames(rho), column), column]))
  }, logical(1))
  if (any(missing)) {
    cat("  medidas sem correlacao definida, fora do agrupamento: ",
        paste(colnames(rho)[missing], collapse = ", "), "\n", sep = "")
  }
  kept <- colnames(rho)[!missing]
  rho[kept, kept, drop = FALSE]
}

cluster_measures <- function(rho) {
  stats::hclust(stats::as.dist(1 - abs(rho)), method = "average")
}

## Converte um hclust em segmentos, para desenhar o dendrograma com a mesma gramática
## gráfica das demais figuras.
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

plot_dendrogram <- function(hc, families) {
  parts <- dendrogram_segments(hc)
  leaves <- parts$leaves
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
    labs(x = NULL, y = "Distância, 1 menos o módulo da correlação") +
    theme_project(base_size = 9) +
    theme(panel.grid.major.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.line.y = element_blank())
}

plot_correlation_heatmap <- function(rho, order_) {
  rho <- rho[order_, order_, drop = FALSE]
  data <- data.frame(
    row = factor(rep(rownames(rho), times = ncol(rho)), levels = rev(rownames(rho))),
    column = factor(rep(colnames(rho), each = nrow(rho)), levels = colnames(rho)),
    value = as.vector(rho),
    stringsAsFactors = FALSE
  )

  ggplot(data, aes(x = column, y = row, fill = value)) +
    geom_tile(colour = BACKGROUND, linewidth = 0.5) +
    geom_text(aes(label = formatC(value, format = "f", digits = 2, decimal.mark = ","),
                  colour = ink_on(abs(value), cut = 0.7)), size = 2) +
    scale_colour_identity() +
    scale_diverging("Correlação de Spearman") +
    labs(x = NULL, y = NULL) +
    theme_project(base_size = 9) +
    theme(panel.grid.major = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.line = element_blank(), axis.ticks = element_blank())
}

## Uma correlação por par de medidas e por conjunto de dados, para separar redundância
## real de coincidência num conjunto só. Caixa estreita significa que a redundância se
## repete; caixa larga, que depende do conjunto.
figure_stability <- function(agreement, labels, datasets) {
  data <- agreement[is.finite(agreement$spearman), , drop = FALSE]
  data$pair <- name_pair(data, labels)
  medians <- tapply(data$spearman, data$pair, stats::median, na.rm = TRUE)
  data$pair <- factor(data$pair, levels = names(sort(medians)))

  p <- ggplot(data, aes(x = pair, y = spearman)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_boxplot(fill = FAMILY_COLORS[["Coocorrência"]], alpha = 0.25,
                 colour = INK_SECONDARY, linewidth = 0.25,
                 outlier.size = 0.4, outlier.stroke = 0, width = 0.65) +
    scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5),
                       labels = decimal_label(1)) +
    coord_flip() +
    labs(x = NULL, y = "Correlação de Spearman entre as duas medidas",
         caption = paste0("Uma observação por conjunto de dados, ", length(datasets),
                          " ao todo.")) +
    theme_project(base_size = 7) +
    theme(panel.grid.major.y = element_blank())
  save_figure(p, "estabilidade-correlacao", height_cm = 18)
}

groups_at <- function(hc) {
  group <- stats::cutree(hc, h = REDUNDANCY_CUT)
  data.frame(measure = names(group), group = as.integer(group), stringsAsFactors = FALSE)
}

cut_caption <- function() {
  paste0("corte da árvore em ",
         formatC(REDUNDANCY_CUT, format = "f", digits = 2, decimal.mark = ","),
         ", equivalente a correlação de Spearman em módulo de pelo menos ",
         formatC(1 - REDUNDANCY_CUT, format = "f", digits = 2, decimal.mark = ","))
}

table_clusters <- function(hc, rho, families) {
  groups <- groups_at(hc)
  groups$family <- unname(families[groups$measure])
  sizes <- table(groups$group)
  groups$group_size <- as.integer(sizes[as.character(groups$group)])

  redundant <- groups[groups$group_size > 1, , drop = FALSE]
  summary_df <- do.call(rbind, lapply(split(redundant, redundant$group), function(g) {
    block <- abs(rho[g$measure, g$measure, drop = FALSE])
    data.frame(group = g$group[1], size = nrow(g),
               mean_internal_rho = mean(block[upper.tri(block)]),
               measures = paste(g$measure, collapse = ", "),
               stringsAsFactors = FALSE)
  }))
  if (is.null(summary_df)) {
    summary_df <- data.frame(group = integer(0), size = integer(0),
                             mean_internal_rho = numeric(0), measures = character(0),
                             stringsAsFactors = FALSE)
  } else {
    summary_df <- summary_df[order(-summary_df$size, summary_df$group), , drop = FALSE]
  }

  save_table(
    summary_df, "grupos-redundantes",
    caption = paste0("Grupos de medidas mutuamente redundantes, obtidos por ",
                     cut_caption(), " sobre a mediana das correlações calculadas dentro ",
                     "de cada conjunto de dados."),
    column_labels = c("Grupo", "Tamanho", "Correlação média interna", "Medidas"),
    align = c("r", "r", "r", "p{7cm}"),
    type = "quadro", size = "\\footnotesize"
  )

  cat("  ", nrow(summary_df), " grupos redundantes reunindo ",
      sum(summary_df$size), " de ", nrow(groups), " medidas\n", sep = "")
  invisible(groups)
}
