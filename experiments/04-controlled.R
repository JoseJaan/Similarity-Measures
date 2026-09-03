#!/usr/bin/env Rscript
##
## Experimento controlado: aplica as medidas a tabelas de contingência construídas com
## frequências marginais e força de associação fixadas de antemão. Não lê results/ e não
## depende de nenhum conjunto de dados.
##
## As grades vêm de src/synthetic.R e entram em similarities() como qualquer conjunto
## real, então as mesmas funções de figura servem aos dois casos.
##
## Uso:
##   Rscript experiments/04-controlled.R

ROOT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  here <- if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
  normalizePath(file.path(here, ".."), mustWork = TRUE)
})
source(file.path(ROOT_DIR, "start.R"))

main <- function() {
  configure_output()
  configure_tables()
  start <- Sys.time()

  grid <- controlled_grid()
  same_frequency <- grid[abs(grid$p_i - grid$p_j) < 1e-12, , drop = FALSE]

  ## Frequência dos dois rótulos variando junta, com a associação constante em cada
  ## linha. Se o valor sobe quando os rótulos ficam mais raros, sem que a dependência
  ## mude, o que a medida capta é a esparsidade.
  sim <- similarities(same_frequency)
  p <- plot_curve(sim, "p_i", colour = "q", log_x = TRUE, colour_title = "Q de Yule",
                  digits = 1) +
    labs(x = "Frequência de cada rótulo, iguais entre si, em escala logarítmica",
         caption = paste0("Tabelas de contingência construídas com n = ", SYNTHETIC_N,
                          ". Em cada linha a força da associação entre os rótulos é ",
                          "constante, só a frequência muda. Uma medida cuja linha sobe ",
                          "da esquerda para a direita responde à esparsidade, não à ",
                          "dependência."))
  save_figure(p, "controlado-efeito-frequencia", width_cm = 16, height_cm = 13)

  ## A associação varia e as frequências ficam fixas. Mostra quais medidas de fato
  ## acompanham a dependência entre os rótulos.
  p <- plot_curve(sim, "q", colour = "p_i", colour_title = "Frequência", digits = 2) +
    labs(x = "Q de Yule, força e sinal da associação entre os rótulos",
         caption = paste0("Cada linha fixa a frequência dos dois rótulos e varre a ",
                          "associação, com n = ", SYNTHETIC_N, ". Uma medida que ",
                          "acompanha a dependência cresce da esquerda para a direita em ",
                          "todas as linhas."))
  save_figure(p, "controlado-efeito-associacao", width_cm = 16, height_cm = 13)

  ## d puro: (a, b, c) ficam fixos e só se acrescentam instâncias em que nenhum dos dois
  ## rótulos aparece. As medidas sem d na fórmula têm de ficar constantes.
  absence <- similarities(absence_grid())
  p <- plot_curve(absence, "local_sparsity") +
    labs(x = "Ausência conjunta, d/n",
         caption = paste0("a = ", ABSENCE_BASE$a, ", b = ", ABSENCE_BASE$b, " e c = ",
                          ABSENCE_BASE$c, " constantes em toda a curva; só d cresce. ",
                          "Qualquer variação é resposta ao tamanho do conjunto, não à ",
                          "relação entre os rótulos."))
  save_figure(p, "controlado-d-puro", width_cm = 16, height_cm = 13)

  ## Repartição da discordância entre b e c, com a soma constante em cada linha.
  disagreement <- similarities(disagreement_grid())
  p <- plot_curve(disagreement, "split", colour = "s", colour_title = "b + c",
                  digits = 0) +
    labs(x = "Repartição da discordância entre os dois rótulos, b / (b + c)",
         caption = paste0("n = ", DISAGREEMENT_N, " e a = ", DISAGREEMENT_A,
                          " constantes. Toda medida do registro é simétrica em b e c, o ",
                          "que não é o mesmo que ser indiferente à repartição: linha ",
                          "plana significa dependência apenas da soma."))
  save_figure(p, "controlado-reparticao-discordancia", width_cm = 16, height_cm = 13)

  ## Os cenários nomeados, um por linha da tabela.
  scenarios <- similarities(scenario_grid())
  save_table(table_scenarios(scenarios), "controlado-cenarios")

  cat("\n", OUTPUT$total, " figura(s), ", TABLE_CONFIG$total, " tabela(s), ",
      round(as.numeric(difftime(Sys.time(), start, units = "secs")), 1), "s\n", sep = "")
}

if (!interactive()) {
  main()
}
