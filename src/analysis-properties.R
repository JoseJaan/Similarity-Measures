## Propriedades globais do conjunto de dados contra o comportamento das medidas.
##
## Este eixo tem uma observação por conjunto de dados. Com uma amostra desse tamanho não
## há teste de hipótese honesto, então nada aqui reporta valor-p: o que se reporta é a
## magnitude da associação, o intervalo obtido por reamostragem e, sobretudo, se o sinal
## se repete entre os conjuntos. A inferência sobre o efeito das características dos
## dados fica com src/analysis-pairs.R, que trabalha no nível do par, e com o experimento
## controlado de src/synthetic.R.

N_RESAMPLES <- 2000
RESAMPLE_SEED <- 20260830
MIN_DATASETS_PROPERTIES <- 4

analysis_properties <- function(mode) {
  cat("\n[properties] conjuntos de dados\n")
  d <- load_consolidated(mode)
  datasets <- unique(d$dataset)
  if (length(datasets) < MIN_DATASETS_PROPERTIES) {
    cat("  menos de ", MIN_DATASETS_PROPERTIES,
        " conjuntos de dados, etapa ignorada\n", sep = "")
    return(invisible(NULL))
  }
  properties <- intersect(PROPERTY_COLUMNS, names(d))
  properties <- properties[vapply(properties, function(column) {
    length(unique(d[[column]][is.finite(d[[column]])])) > 2
  }, logical(1))]

  associations <- association_with_properties(d, properties, datasets)
  figure_median_by_density(d, datasets)
  figure_property_association(associations, datasets)
  figure_property_scatter(d, properties, datasets)
  table_property_association(associations, datasets)
}

## Intervalo por reamostragem dos conjuntos de dados. Com dez conjuntos o intervalo sai
## largo, e essa largura é o próprio resultado a ser reportado.
spearman_interval <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < MIN_DATASETS_PROPERTIES) return(c(NA_real_, NA_real_, NA_real_))
  x <- x[ok]
  y <- y[ok]
  rho <- suppressWarnings(stats::cor(x, y, method = "spearman"))
  set.seed(RESAMPLE_SEED)
  resamples <- vapply(seq_len(N_RESAMPLES), function(k) {
    index <- sample.int(length(x), replace = TRUE)
    if (length(unique(x[index])) < 3 || length(unique(y[index])) < 3) return(NA_real_)
    suppressWarnings(stats::cor(x[index], y[index], method = "spearman"))
  }, numeric(1))
  resamples <- resamples[is.finite(resamples)]
  if (length(resamples) < N_RESAMPLES / 10) return(c(rho, NA_real_, NA_real_))
  c(rho, unname(stats::quantile(resamples, c(0.025, 0.975))))
}

association_with_properties <- function(d, properties, datasets) {
  do.call(rbind, lapply(unique(d$measure_name), function(measure) {
    block <- d[d$measure_name == measure, , drop = FALSE]
    do.call(rbind, lapply(properties, function(prop) {
      span <- spearman_interval(block[[prop]], block$median)
      data.frame(measure = measure, family = block$family[1],
                 property = unname(PROPERTY_LABELS[[prop]]),
                 column = prop, n = length(datasets),
                 rho = span[1], lower = span[2], upper = span[3],
                 stringsAsFactors = FALSE)
    }))
  }))
}

## A densidade é a propriedade com maior amplitude entre os conjuntos selecionados e a
## que a hipótese liga diretamente ao termo de ausência conjunta, então ganha a figura
## principal do eixo.
figure_median_by_density <- function(d, datasets) {
  p <- ggplot(d, aes(x = density, y = median, colour = family, group = measure_name)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_line(linewidth = 0.35, alpha = 0.8) +
    geom_point(size = 1.1, stroke = 0) +
    scale_family("colour") +
    scale_x_log10(labels = compact_label) +
    scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5),
                       labels = decimal_label(1)) +
    facet_wrap(~ measure_name, ncol = 4) +
    labs(x = "Densidade do conjunto de dados, escala logarítmica",
         y = "Mediana da similaridade entre pares",
         caption = paste0("Um ponto por conjunto de dados, ", length(datasets),
                          " no total. A linha liga os pontos de uma mesma medida e ",
                          "serve apenas de apoio à leitura.")) +
    theme_project(base_size = 8)
  save_figure(p, "propriedades-mediana-por-densidade", width_cm = 16, height_cm = 13)
}

figure_property_association <- function(associations, datasets) {
  data <- associations[is.finite(associations$rho), , drop = FALSE]
  data$measure <- factor(data$measure, levels = rev(sort(unique(data$measure))))
  data$property <- factor(data$property, levels = unname(PROPERTY_LABELS))

  p <- ggplot(data, aes(x = property, y = measure, fill = rho)) +
    geom_tile(colour = BACKGROUND, linewidth = 0.7) +
    geom_text(aes(label = formatC(rho, format = "f", digits = 2, decimal.mark = ","),
                  colour = ink_on(abs(rho), cut = 0.7)), size = 2) +
    scale_colour_identity() +
    scale_diverging("Correlação de Spearman") +
    labs(x = NULL, y = NULL,
         caption = paste0("Uma observação por conjunto de dados, n = ", length(datasets),
                          ". Com amostra desse tamanho a associação é descritiva: não há ",
                          "teste de significância, e o intervalo por reamostragem está ",
                          "na tabela correspondente.")) +
    theme_project(base_size = 8) +
    theme(panel.grid.major = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.line = element_blank(), axis.ticks = element_blank())
  save_figure(p, "propriedades-associacao", width_cm = 16, height_cm = 10)
}

figure_property_scatter <- function(d, properties, datasets) {
  data <- do.call(rbind, lapply(properties, function(prop) {
    data.frame(property = unname(PROPERTY_LABELS[[prop]]),
               x = d[[prop]], y = d$median, family = d$family,
               stringsAsFactors = FALSE)
  }))
  data$property <- factor(data$property, levels = unname(PROPERTY_LABELS[properties]))

  p <- ggplot(data, aes(x = x, y = y, colour = family)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_point(size = 0.9, alpha = 0.8, stroke = 0) +
    scale_family("colour") +
    scale_x_continuous(breaks = scales::pretty_breaks(3), labels = compact_label,
                       expand = expansion(mult = 0.09)) +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    facet_wrap(~ property, scales = "free_x", ncol = 3) +
    labs(x = NULL, y = "Mediana da similaridade entre pares",
         caption = paste0("Um ponto por conjunto de dados e por medida, ",
                          length(datasets), " conjuntos. Faceta com menos pontos: a ",
                          "propriedade não está registrada para algum conjunto. Sem reta ",
                          "de ajuste, porque com essa amostra a reta sugeriria uma ",
                          "precisão que os dados não têm.")) +
    theme_project(base_size = 9)
  save_figure(p, "propriedades-dispersao", height_cm = 13)
}

table_property_association <- function(associations, datasets) {
  relevant <- associations[is.finite(associations$rho) & abs(associations$rho) >= 0.6,
                           , drop = FALSE]
  relevant <- relevant[order(-abs(relevant$rho)), , drop = FALSE]
  relevant$interval <- sprintf("[%s; %s]",
    formatC(relevant$lower, format = "f", digits = 2, decimal.mark = ","),
    formatC(relevant$upper, format = "f", digits = 2, decimal.mark = ","))

  save_table(
    relevant[, c("measure", "family", "property", "n", "rho", "interval")],
    "propriedades-associacao",
    caption = paste0("Associações entre propriedades dos conjuntos de dados e a mediana ",
                     "das medidas, com correlação de Spearman em módulo a partir de 0,6, ",
                     "sobre ", length(datasets), " conjuntos. O intervalo vem de ",
                     N_RESAMPLES, " reamostragens dos conjuntos e mostra a incerteza ",
                     "que essa amostra comporta. Não há teste de significância: com n = ",
                     length(datasets), " o resultado é descritivo."),
    column_labels = c("Medida", "Família", "Propriedade", "n", "Rho de Spearman",
                      "Intervalo de 95\\%"),
    align = c("l", "l", "l", "r", "r", "r"),
    size = "\\footnotesize"
  )
  cat("  ", nrow(relevant), " de ", nrow(associations),
      " associacoes com |rho| a partir de 0,6\n", sep = "")
}
