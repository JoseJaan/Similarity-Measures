#!/usr/bin/env Rscript
##
## Experimento controlado: aplica as medidas a tabelas de contingência construídas com
## frequências marginais e força de associação fixadas de antemão. Não lê results/ e
## não depende de nenhum dataset.
##
## Uso:
##   Rscript experiments/04-controlled-experiment.R

ROOT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  here <- if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
  normalizePath(file.path(here, ".."), mustWork = TRUE)
})
source(file.path(ROOT_DIR, "config.R"))
load_modules("similarities", "synthetic", "visualization", "tables")

measure_order <- function(data) {
  unique(data$measure_name[order(match(data$measure,
                                       vapply(CURATED_REGISTRY, function(m) m$id,
                                              character(1))))])
}

## Figura central: frequência dos dois rótulos variando junta, com a associação mantida
## constante em cada linha. Se o valor da medida sobe quando os rótulos ficam mais raros,
## sem que a dependência entre eles mude, o que a medida está captando é a esparsidade.
figure_frequency_effect <- function() {
  grid <- controlled_grid()
  data <- apply_measures(grid[abs(grid$p_i - grid$p_j) < 1e-12, , drop = FALSE])
  data$measure_name <- factor(data$measure_name, levels = measure_order(data))
  data$association <- factor(formatC(data$q, format = "f", digits = 1,
                                     decimal.mark = ","),
                             levels = formatC(ASSOCIATIONS, format = "f", digits = 1,
                                              decimal.mark = ","))

  p <- ggplot(data, aes(x = p_i, y = value, colour = association, group = association)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_line(linewidth = 0.4) +
    scale_colour_manual("Q de Yule", values = grDevices::colorRampPalette(
      c(NEGATIVE_POLE, MIDPOINT, POSITIVE_POLE))(length(ASSOCIATIONS))) +
    scale_x_log10(breaks = FREQUENCIES, labels = compact_label) +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    facet_wrap(~ measure_name, ncol = 4) +
    labs(x = "Frequência de cada rótulo, iguais entre si, em escala logarítmica",
         y = "Valor da medida",
         caption = paste0("Tabelas de contingência construídas com n = ", SYNTHETIC_N,
                          ". Em cada linha a força da associação entre os rótulos é ",
                          "constante, só a frequência muda. Uma medida cuja linha sobe ",
                          "da esquerda para a direita responde à esparsidade, não à ",
                          "dependência.")) +
    theme_project(base_size = 8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_figure(p, "controlado-efeito-frequencia", width_cm = 16, height_cm = 13)
}

## Segunda figura: a associação varia e as frequências ficam fixas. Mostra quais medidas
## de fato acompanham a dependência entre os rótulos.
figure_association_effect <- function() {
  grid <- controlled_grid()
  data <- apply_measures(grid[abs(grid$p_i - grid$p_j) < 1e-12, , drop = FALSE])
  data$measure_name <- factor(data$measure_name, levels = measure_order(data))
  data$frequency <- factor(formatC(data$p_i, format = "g", digits = 2,
                                   decimal.mark = ","),
                           levels = formatC(FREQUENCIES, format = "g", digits = 2,
                                            decimal.mark = ","))

  p <- ggplot(data, aes(x = q, y = value, colour = frequency, group = frequency)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_line(linewidth = 0.4) +
    scale_colour_manual("Frequência", values = SEQUENTIAL_RAMP[
      round(seq(2, length(SEQUENTIAL_RAMP), length.out = length(FREQUENCIES)))]) +
    scale_x_continuous(breaks = c(-0.9, 0, 0.9), labels = decimal_label(1)) +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    facet_wrap(~ measure_name, ncol = 4) +
    labs(x = "Força da associação entre os rótulos, Q de Yule",
         y = "Valor da medida",
         caption = paste0("Tabelas de contingência construídas com n = ", SYNTHETIC_N,
                          ". Em cada linha as frequências dos dois rótulos são fixas, ",
                          "só a dependência entre eles muda.")) +
    theme_project(base_size = 8)
  save_figure(p, "controlado-efeito-associacao", width_cm = 16, height_cm = 13)
}

table_scenarios <- function() {
  table_ <- scenario_table()
  utils::write.csv(table_, file.path(TABLES_DIR, "controlado-cenarios-completa.csv"),
                   row.names = FALSE, fileEncoding = "UTF-8")

  columns <- c("scenario", "a", "b", "c", "d", "Jaccard", "Ochiai (cosseno)",
               "Russel-Rao", "Sokal-Michener", "Yule Q", "Phi (Pearson-Heron I)")
  save_table(
    table_[, columns], "controlado-cenarios",
    caption = paste0("Cinco cenários construídos, com n = ", SYNTHETIC_N,
                     ". Os cenários A e B têm a mesma força de associação e diferem ",
                     "apenas na frequência dos rótulos; a comparação entre as duas ",
                     "linhas isola o efeito da esparsidade sobre cada medida."),
    column_labels = c("Cenário", "a", "b", "c", "d", "Jaccard", "Ochiai", "Russel-Rao",
                      "Sokal-Michener", "Yule Q", "Phi"),
    align = c("l", "r", "r", "r", "r", "r", "r", "r", "r", "r", "r"),
    size = "\\scriptsize"
  )
  print(table_[, c("scenario", "a", "b", "c", "d", "Jaccard", "Sokal-Michener", "Yule Q")],
        row.names = FALSE, digits = 3)
}

main <- function() {
  require_packages("ggplot2")
  configure_output(FIGURES_DIR, OVERLEAF_IMGS_DIR)
  configure_tables(TABLES_DIR)

  cat("Experimento controlado: n = ", SYNTHETIC_N, ", ", length(FREQUENCIES),
      " frequencias, ", length(ASSOCIATIONS), " niveis de associacao\n", sep = "")
  table_scenarios()
  figure_frequency_effect()
  figure_association_effect()
  cat("\n", OUTPUT$total, " figura(s), ", TABLE_CONFIG$total, " tabela(s)\n", sep = "")
}

if (!interactive()) {
  main()
}
