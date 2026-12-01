## Figuras e tabelas das cinco perguntas de pesquisa.
##
## Mesma convenção do resto do repositório: as funções `plot_*` devolvem um ggplot e as
## `table_*` devolvem um data frame descrito por `described()`. Nenhuma grava arquivo;
## isso é `save_figure()` e `save_table()`, chamadas à parte em
## experiments/06-questions.R e experiments/07-tcc.R.
##
## O que separa este módulo de src/plots.R e src/reports.R é o recorte: aqui cada saída
## existe para responder a uma pergunta declarada, e a legenda diz qual.

QUESTION_LABELS <- c(
  q1 = "Q1. Impacto de considerar apenas a coocorrência (a)",
  q2 = "Q2. Efeito da penalização das discordâncias (b, c)",
  q3 = "Q3. Sensibilidade a cada componente",
  q4 = "Q4. Robustez à esparsidade",
  q5 = "Q5. Rótulos raros e rótulos frequentes"
)

## ---------------------------------------------------------------------------------
## Q1. Impacto de considerar apenas a coocorrência (a)
## ---------------------------------------------------------------------------------

## Marginais fixas: b, c e d ficam determinados por a, então toda variação na curva é
## resposta a a e a mais nada.
plot_fixed_marginals <- function(measures) {
  grid <- similarities(cooccurrence_grid(), measures)
  plot_curve(grid, "a_relative", colour = "p_j", colour_title = "Frequência de j",
             digits = 2) +
    labs(x = "Coocorrência a, como fração do máximo possível min(a+b, a+c)",
         caption = paste0("As duas frequências marginais ficam fixas em cada linha e só ",
                          "a varia, dentro dos limites de Fréchet, com n = ",
                          COOCCURRENCE_N, ". Como as marginais não se mexem, b, c e d ",
                          "são determinados por a. Curvas monótonas significam que, com ",
                          "marginais fixas, a medida ordena os pares exatamente como a ",
                          "coocorrência: a diferença entre as medidas não está em a, e ",
                          "sim em como cada uma normaliza pelas marginais."))
}

## Deslocamento de posição de cada par entre a medida de referência e cada uma das
## medidas-alvo presentes em `sim`.
rank_displacements <- function(sim, reference = "russel_rao",
                               targets = c("jaccard", "ochiai", "phi")) {
  do.call(rbind, lapply(targets, function(target) {
    if (!target %in% measure_columns(sim)) return(NULL)
    rank_displacement(sim, reference, target)
  }))
}

## Teto de Russel-Rao. Como a nunca passa de min(a+b, a+c), o valor da medida nunca passa
## de min(p_i, p_j): um par de rótulos raros não pode ser considerado muito similar por
## ela, por mais que os dois sempre apareçam juntos.
##
## A figura põe a reta y = x, que é o teto, e mostra quanto dos pares encostam nele.
plot_frequency_ceiling <- function(sim, measure = "russel_rao", max_points = 4000) {
  data <- sim[is.finite(sim[[measure]]) & is.finite(sim$p_min), , drop = FALSE]
  data$value <- data[[measure]]
  ## Os eixos são logarítmicos porque as frequências varrem ordens de grandeza. Os pares
  ## que nunca coocorrem têm valor zero e não cabem nessa escala: ficam de fora da figura
  ## e são contados na legenda, em vez de sumirem sem aviso.
  zeros <- sum(data$value <= 0 | data$p_min <= 0)
  data <- data[data$value > 0 & data$p_min > 0, , drop = FALSE]
  if (nrow(data) > max_points) {
    set.seed(SAMPLE_SEED)
    data <- data[sort(sample.int(nrow(data), max_points)), , drop = FALSE]
  }

  ggplot(data, aes(x = p_min, y = value)) +
    geom_abline(slope = 1, intercept = 0, colour = AXIS, linewidth = 0.4,
                linetype = "22") +
    geom_point(aes(colour = dataset), size = 0.5, stroke = 0, alpha = 0.6) +
    scale_colour_manual(NULL, values = grDevices::colorRampPalette(
      SEQUENTIAL_RAMP)(length(datasets_in(data)))) +
    scale_x_log10(labels = compact_label) +
    scale_y_log10(labels = compact_label) +
    labs(x = unname(FEATURE_LABELS[["p_min"]]),
         y = paste0("Valor de ", measure_name(measure)),
         caption = paste0("A reta tracejada é o teto min(p_i, p_j), que ",
                          measure_name(measure), " não pode ultrapassar porque a ",
                          "coocorrência a nunca excede a menor das duas marginais. Um ",
                          "par de rótulos raros fica preso na parte de baixo do eixo, ",
                          "ainda que os dois rótulos sempre apareçam juntos. ",
                          datasets_note(sim, "Um ponto por par de rótulos, "),
                          " Eixos em escala logarítmica; os ", zeros, " pares que nunca ",
                          "coocorrem valem zero e não aparecem.")) +
    theme_project(base_size = 9) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
}

## Deslocamento de posição entre duas medidas contra a característica que o explica.
plot_rank_displacement <- function(displacement, feature = "p_min", max_points = 4000) {
  data <- displacement[is.finite(displacement$displacement) &
                         is.finite(displacement[[feature]]) &
                         displacement[[feature]] > 0, , drop = FALSE]
  if (nrow(data) > max_points) {
    set.seed(SAMPLE_SEED)
    data <- data[sort(sample.int(nrow(data), max_points)), , drop = FALSE]
  }
  label <- unname(FEATURE_LABELS[feature])
  if (is.na(label)) label <- feature
  reference <- measure_name(data$reference[1])
  target <- measure_name(data$target[1])

  ggplot(data, aes(x = .data[[feature]], y = displacement)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_point(aes(colour = dataset), size = 0.5, stroke = 0, alpha = 0.6) +
    scale_colour_manual(NULL, values = grDevices::colorRampPalette(
      SEQUENTIAL_RAMP)(length(unique(data$dataset)))) +
    scale_x_log10(labels = compact_label) +
    scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5),
                       labels = decimal_label(1)) +
    labs(x = label,
         y = paste0("Posição em ", target, " menos posição em ", reference),
         caption = paste0("Posição relativa de cada par de rótulos, de 0 no topo a 1 na ",
                          "base. Acima de zero, ", target, " rebaixa o par que ",
                          reference, " promove; abaixo, o contrário. Se o deslocamento ",
                          "depende da frequência dos rótulos, a diferença entre as duas ",
                          "medidas é diferença de tratamento da frequência, não de ",
                          "coocorrência.")) +
    theme_project(base_size = 9) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
}

## Composição do topo de cada medida por tercil de frequência, com a composição do
## conjunto inteiro como referência.
plot_top_composition <- function(sim, composition = top_composition(sim)) {
  aggregated <- do.call(rbind, lapply(split(composition,
                                            paste(composition$measure, composition$band)),
                                      function(block) {
    data.frame(measure = block$measure[1], band = block$band[1],
               share = mean(block$share), share_all = mean(block$share_all),
               stringsAsFactors = FALSE)
  }))
  aggregated$measure_name <- measure_factor(aggregated$measure, measure_columns(sim),
                                            reverse = TRUE)
  aggregated$band <- factor(aggregated$band, levels = TERCILE_LABELS)

  ggplot(aggregated, aes(x = share, y = measure_name, fill = band)) +
    geom_col(width = 0.65) +
    scale_fill_manual("Tercil de frequência", values = grDevices::colorRampPalette(
      c(FAMILY_COLORS[["Correlação"]], INK_SOFT,
        FAMILY_COLORS[["Coocorrência"]]))(length(TERCILE_LABELS))) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       labels = decimal_label(2), expand = c(0, 0)) +
    labs(x = paste0("Composição dos ", TOP_SIZE, " pares do topo"), y = NULL,
         caption = paste0("Os rótulos são divididos em tercis de frequência dentro de ",
                          "cada conjunto, e a barra mostra de que tercis vêm os pares ",
                          "que cada medida coloca no topo, na média dos ",
                          length(datasets_in(sim)), " conjuntos. Um terço em cada faixa ",
                          "seria a composição de um topo indiferente à frequência.")) +
    theme_project(base_size = 9) +
    theme(panel.grid.major.y = element_blank())
}

## ---------------------------------------------------------------------------------
## Q2. Efeito da penalização das discordâncias (b, c)
## ---------------------------------------------------------------------------------

## Magnitude: b + c cresce e a repartição entre os dois fica equilibrada.
plot_disagreement_magnitude <- function(measures) {
  disagreement <- similarities(disagreement_grid(), measures)
  balanced <- disagreement[abs(disagreement$split - 0.5) < 1e-9, , drop = FALSE]
  plot_curve(balanced, "disagreement") +
    labs(x = "Discordância (b + c) / n, repartida em partes iguais entre b e c",
         caption = paste0("n = ", DISAGREEMENT_N, " e a = ", DISAGREEMENT_A,
                          " constantes; d absorve o resto. O que muda ao longo da curva ",
                          "é só o quanto os dois rótulos discordam. Uma medida cuja ",
                          "curva desce penaliza a discordância; uma curva plana é ",
                          "indiferente a ela."))
}

## Repartição: b + c fica constante em cada linha e só a divisão entre b e c muda.
plot_disagreement_split <- function(measures) {
  disagreement <- similarities(disagreement_grid(), measures)
  plot_curve(disagreement, "split", colour = "s", colour_title = "b + c",
             digits = 0) +
    labs(x = "Repartição da discordância entre os dois rótulos, b / (b + c)",
         caption = paste0("n = ", DISAGREEMENT_N, " e a = ", DISAGREEMENT_A,
                          " constantes, e a soma b + c constante em cada linha. Toda ",
                          "medida do registro é simétrica em b e c, o que não é o mesmo ",
                          "que ser indiferente à repartição: linha plana significa que a ",
                          "medida depende só da soma, e linha curva, que ela depende de ",
                          "como a discordância se reparte entre os dois rótulos."))
}

## ---------------------------------------------------------------------------------
## Q3. Sensibilidade a cada componente
## ---------------------------------------------------------------------------------

## Perfil de sensibilidade: quanto de toda a resposta da medida vem de cada célula.
##
## A leitura padrão é a elasticidade, variação relativa da medida por variação relativa
## da célula. É ela que separa as fórmulas, porque não depende do tamanho da célula. A
## leitura por instância, em `standardized`, responde a outra pergunta e é dominada pelo
## fato de a ser pequeno em dados esparsos: uma instância a mais em a é uma mudança
## enorme em termos relativos, e em d é desprezível.
SENSITIVITY_CAPTIONS <- c(
  elasticity = paste0("Elasticidade: quanto o valor da medida varia, em termos ",
                      "relativos, quando a célula cresce em termos relativos. Não ",
                      "depende do tamanho da célula, e por isso compara as fórmulas ",
                      "entre si."),
  standardized = paste0("Deslocamento do valor da medida quando uma única instância é ",
                        "acrescentada à célula, padronizado pelo desvio padrão da medida ",
                        "no conjunto. Depende do tamanho da célula: em dados esparsos a ",
                        "é pequeno, e uma instância a mais em a pesa muito mais do que ",
                        "em d.")
)

plot_component_sensitivity <- function(profile, ids = unique(profile$measure),
                                       column = "elasticity") {
  profile$measure_name <- measure_factor(profile$measure, ids, reverse = TRUE)
  profile$component_name <- factor(unname(COMPONENT_LABELS[profile$component]),
                                   levels = unname(COMPONENT_LABELS[COMPONENTS]))

  ggplot(profile, aes(x = component_name, y = measure_name, fill = share)) +
    geom_tile(colour = BACKGROUND, linewidth = 0.6) +
    geom_text(aes(label = formatC(share, format = "f", digits = 2, decimal.mark = ","),
                  colour = ink_on(share, cut = 0.55)), size = 2.2) +
    scale_colour_identity() +
    scale_sequential("Fração da sensibilidade", limits = c(0, 1)) +
    labs(x = NULL, y = NULL,
         caption = paste0(unname(SENSITIVITY_CAPTIONS[column]), " A linha soma um: o que ",
                          "se lê é para onde vai a resposta da medida, não a magnitude ",
                          "dela. Mediana de ", max(profile$n_datasets),
                          " conjuntos de dados.")) +
    theme_project(base_size = 9) +
    theme(panel.grid.major = element_blank(), axis.line = element_blank(),
          axis.ticks = element_blank())
}

## Consistência do perfil entre conjuntos: uma linha por conjunto, para mostrar que a
## assinatura é da fórmula e não do dado.
plot_sensitivity_consistency <- function(sensitivity, column = "elasticity") {
  data <- do.call(rbind, lapply(split(sensitivity,
                                      paste(sensitivity$dataset, sensitivity$measure)),
                                function(block) {
    total <- sum(block[[column]][is.finite(block[[column]])])
    block$share <- if (is.finite(total) && total > 0) block[[column]] / total else NA_real_
    block
  }))
  data$component_name <- factor(unname(COMPONENT_LABELS[data$component]),
                                levels = unname(COMPONENT_LABELS[COMPONENTS]))
  data$measure_name <- measure_factor(data$measure, unique(sensitivity$measure))

  ggplot(data, aes(x = component_name, y = share, colour = dataset, group = dataset)) +
    geom_line(linewidth = 0.4, alpha = 0.8) +
    geom_point(size = 0.9, stroke = 0) +
    scale_colour_manual(NULL, values = grDevices::colorRampPalette(
      SEQUENTIAL_RAMP)(length(unique(data$dataset)))) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.5),
                       labels = decimal_label(1)) +
    facet_wrap(~ measure_name, ncol = 4) +
    labs(x = NULL, y = "Fração da sensibilidade",
         caption = paste0("Uma linha por conjunto de dados, ",
                          length(unique(data$dataset)), " no total. Linhas sobrepostas ",
                          "significam que o perfil de sensibilidade é propriedade da ",
                          "fórmula e se repete em domínios diferentes.")) +
    theme_project(base_size = 8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

## ---------------------------------------------------------------------------------
## Q4. Robustez à esparsidade
## ---------------------------------------------------------------------------------

## Instâncias vazias acrescentadas na inflação de ausência conjunta, como fração do
## tamanho original do conjunto.
PADDING_FRACTIONS <- c(0, 0.25, 0.5, 1, 2, 4, 9)

## d puro, sintético: a, b e c fixos e só d crescendo. Resposta exata, sem ruído.
plot_absence_synthetic <- function(measures) {
  absence <- similarities(absence_grid(), measures)
  plot_curve(absence, "local_sparsity") +
    labs(x = "Ausência conjunta, d / n",
         caption = paste0("a = ", ABSENCE_BASE$a, ", b = ", ABSENCE_BASE$b, " e c = ",
                          ABSENCE_BASE$c, " constantes em toda a curva; só d cresce. ",
                          "Qualquer variação é resposta ao tamanho do conjunto, não à ",
                          "relação entre os rótulos."))
}

## A mesma inflação sobre os conjuntos reais: acrescentam-se instâncias em que nenhum
## dos dois rótulos aparece, sem alterar nenhuma coocorrência observada.
padding_robustness <- function(sim, fractions = PADDING_FRACTIONS) {
  padded <- do.call(rbind, lapply(datasets_in(sim), function(name) {
    ct <- contingency(name)
    cbind(dataset = name,
          pad_contingency(ct, round(fractions * ct$n[1])),
          stringsAsFactors = FALSE)
  }))
  padded <- similarities(padded, measure_columns(sim))
  sparsity_robustness(padded, measure_columns(sim))
}

## Valor mediano de cada medida à medida que se acrescentam instâncias vazias ao
## conjunto real. Nenhuma coocorrência muda ao longo da curva.
plot_padding_value <- function(robustness) {
  robustness$measure_name <- measure_factor(robustness$measure,
                                            unique(robustness$measure))

  ggplot(robustness, aes(x = padding, y = median, colour = dataset, group = dataset)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_line(linewidth = 0.4) +
    geom_point(size = 0.7, stroke = 0) +
    scale_colour_manual(NULL, values = grDevices::colorRampPalette(
      SEQUENTIAL_RAMP)(length(unique(robustness$dataset)))) +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    facet_wrap(~ measure_name, ncol = 4) +
    labs(x = "Instâncias vazias acrescentadas, como fração do conjunto original",
         y = "Mediana da medida",
         caption = paste0("Cada instância acrescentada não contém nenhum dos dois ",
                          "rótulos, então a, b e c ficam intactos e só d e n crescem. ",
                          "Linha horizontal significa invariância à ausência conjunta. ",
                          "Uma linha por conjunto de dados, ",
                          length(unique(robustness$dataset)), " no total.")) +
    theme_project(base_size = 8)
}

## Estabilidade da ordenação sob a mesma inflação. Separada do valor de propósito: uma
## medida pode mudar muito de escala e não trocar nenhum par de lugar.
plot_padding_stability <- function(robustness) {
  robustness$measure_name <- measure_factor(robustness$measure,
                                            unique(robustness$measure))

  ggplot(robustness, aes(x = padding, y = spearman, colour = dataset, group = dataset)) +
    geom_hline(yintercept = 1, colour = AXIS, linewidth = 0.3) +
    geom_line(linewidth = 0.4) +
    geom_point(size = 0.7, stroke = 0) +
    scale_colour_manual(NULL, values = grDevices::colorRampPalette(
      SEQUENTIAL_RAMP)(length(unique(robustness$dataset)))) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3, linetype = "22") +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    facet_wrap(~ measure_name, ncol = 4) +
    labs(x = "Instâncias vazias acrescentadas, como fração do conjunto original",
         y = "Spearman com a ordenação original",
         caption = paste0("Correlação de posto entre a ordenação dos pares depois da ",
                          "inflação e a ordenação antes dela. Um valor de 1 significa ",
                          "que a medida mudou de escala sem trocar nenhum par de lugar, ",
                          "que é robustez de ranking sem robustez de valor. Abaixo de ",
                          "zero a ordenação se inverte: a medida passa a apontar como ",
                          "mais próximos justamente os pares que antes apontava como ",
                          "mais distantes, sem que nenhuma coocorrência tenha mudado.")) +
    theme_project(base_size = 8)
}

## Colapso: fração de pares grudados no máximo da medida, conjunto a conjunto, contra a
## densidade do conjunto.
plot_collapse <- function(collapse, properties) {
  data <- merge(collapse, properties[, c("dataset", "density")], by = "dataset")
  data$measure_name <- measure_factor(data$measure, unique(collapse$measure))

  ggplot(data, aes(x = density, y = near_max, colour = measure_name)) +
    geom_line(aes(group = measure_name), linewidth = 0.4, alpha = 0.8) +
    geom_point(size = 1.2, stroke = 0) +
    scale_colour_manual(NULL, values = grDevices::colorRampPalette(
      c(FAMILY_COLORS[["Coocorrência"]], FAMILY_COLORS[["Casamento"]],
        FAMILY_COLORS[["Correlação"]], FAMILY_COLORS[["Informação"]]))(
          length(unique(data$measure_name)))) +
    scale_x_log10(labels = compact_label) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       labels = decimal_label(2)) +
    labs(x = "Densidade do conjunto de dados",
         y = "Fração de pares a menos de 0,01 do máximo",
         caption = paste0("Um ponto por conjunto e medida, ",
                          length(unique(data$dataset)), " conjuntos numa escada de ",
                          "densidade de duas ordens de grandeza. Quanto mais alta a ",
                          "fração, menos a medida distingue os pares entre si naquele ",
                          "conjunto.")) +
    theme_project(base_size = 9)
}

## ---------------------------------------------------------------------------------
## Q5. Rótulos raros e rótulos frequentes
## ---------------------------------------------------------------------------------

## Valor de cada medida sobre a tabela de independência, contra a frequência dos
## rótulos. É o viés de frequência em estado puro: nenhum par aqui tem associação
## nenhuma, então tudo o que a curva mostrar é resposta à marginal.
plot_independence_reference <- function(paired, max_points = 4000) {
  data <- paired[is.finite(paired$expected) & is.finite(paired$p_min), , drop = FALSE]
  if (nrow(data) > max_points * length(unique(data$measure))) {
    set.seed(SAMPLE_SEED)
    keep <- sample.int(nrow(data), max_points * length(unique(data$measure)))
    data <- data[sort(keep), , drop = FALSE]
  }
  data$measure_name <- measure_factor(data$measure, unique(paired$measure))

  ggplot(data, aes(x = p_min, y = expected)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_point(aes(colour = dataset), size = 0.4, stroke = 0, alpha = 0.5) +
    scale_colour_manual(NULL, values = grDevices::colorRampPalette(
      SEQUENTIAL_RAMP)(length(unique(data$dataset)))) +
    scale_x_log10(labels = compact_label) +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = decimal_label(0)) +
    facet_wrap(~ measure_name, ncol = 4) +
    labs(x = unname(FEATURE_LABELS[["p_min"]]),
         y = "Valor sob independência",
         caption = paste0("Para cada par de rótulos monta-se a tabela de contingência ",
                          "que ele teria se os dois rótulos fossem independentes, com as ",
                          "marginais que de fato tem, e avalia-se a medida nela. Uma ",
                          "curva plana em zero significa que a medida não responde à ",
                          "frequência; qualquer inclinação é viés embutido na fórmula.")) +
    theme_project(base_size = 8) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
}

## Associação com a frequência antes e depois de descontar o valor sob independência.
plot_frequency_bias <- function(bias) {
  long <- rbind(
    data.frame(measure = bias$measure, dataset = bias$dataset,
               kind = "Valor bruto", rho = bias$rho_observed, stringsAsFactors = FALSE),
    data.frame(measure = bias$measure, dataset = bias$dataset,
               kind = "Sob independência", rho = bias$rho_expected,
               stringsAsFactors = FALSE),
    data.frame(measure = bias$measure, dataset = bias$dataset,
               kind = "Corrigido por acaso", rho = bias$rho_excess,
               stringsAsFactors = FALSE))
  long$kind <- factor(long$kind, levels = c("Valor bruto", "Sob independência",
                                            "Corrigido por acaso"))
  long$measure_name <- measure_factor(long$measure, unique(bias$measure), reverse = TRUE)

  ggplot(long, aes(x = rho, y = measure_name, colour = kind)) +
    geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_point(size = 1.4, stroke = 0, alpha = 0.8,
               position = position_dodge(width = 0.6)) +
    scale_colour_manual(NULL, values = c("Valor bruto" = FAMILY_COLORS[["Casamento"]],
                                         "Sob independência" = INK_SOFT,
                                         "Corrigido por acaso" =
                                           FAMILY_COLORS[["Coocorrência"]])) +
    scale_x_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5),
                       labels = decimal_label(1)) +
    labs(x = "Spearman com a frequência do rótulo mais raro do par", y = NULL,
         caption = paste0("Um ponto por conjunto de dados, ",
                          length(unique(bias$dataset)), " no total. A distância entre o ",
                          "valor bruto e o corrigido por acaso é a parte da associação ",
                          "com a frequência que vem da fórmula, não dos dados. Onde a ",
                          "referência sob independência já está longe de zero, a medida ",
                          "responde à frequência mesmo sem nenhuma associação entre os ",
                          "rótulos.")) +
    theme_project(base_size = 9) +
    theme(panel.grid.major.y = element_blank())
}

## Mediana de cada medida nas células cruzadas de frequência.
plot_frequency_cells <- function(cells, ids = unique(cells$measure)) {
  aggregated <- do.call(rbind, lapply(split(cells, paste(cells$measure, cells$cell)),
                                      function(block) {
    data.frame(measure = block$measure[1], cell = block$cell[1],
               low = block$low[1], high = block$high[1],
               median = stats::median(block$median, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  aggregated$measure_name <- measure_factor(aggregated$measure, ids)
  aggregated$low <- factor(aggregated$low, levels = TERCILE_LABELS)
  aggregated$high <- factor(aggregated$high, levels = rev(TERCILE_LABELS))

  ggplot(aggregated, aes(x = low, y = high, fill = median)) +
    geom_tile(colour = BACKGROUND, linewidth = 0.5) +
    scale_diverging("Mediana da medida", limits = c(-1, 1)) +
    facet_wrap(~ measure_name, ncol = 4) +
    labs(x = "Tercil do rótulo mais raro do par", y = "Tercil do mais frequente",
         caption = paste0("Mediana entre os ", length(unique(cells$dataset)),
                          " conjuntos de dados. Os tercis são calculados dentro de cada ",
                          "conjunto, porque a frequência típica de um rótulo muda muito ",
                          "de um conjunto para outro. A diagonal de baixo à esquerda são ",
                          "os pares de rótulos raros; a de cima à direita, os de rótulos ",
                          "frequentes.")) +
    theme_project(base_size = 8) +
    theme(panel.grid.major = element_blank(), axis.line = element_blank(),
          axis.ticks = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))
}

## ---------------------------------------------------------------------------------
## Tabelas
## ---------------------------------------------------------------------------------

table_component_sensitivity <- function(profile, column = "elasticity") {
  ids <- unique(profile$measure)
  wide <- do.call(rbind, lapply(ids, function(id) {
    block <- profile[profile$measure == id, , drop = FALSE]
    share <- stats::setNames(block$share, block$component)
    data.frame(measure = measure_name(id), family = measure_family(id),
               a = share[["a"]], b = share[["b"]], c = share[["c"]], d = share[["d"]],
               dominant = unname(COMPONENT_LABELS[block$component[which.max(block$share)]]),
               stringsAsFactors = FALSE)
  }))
  wide <- wide[order(-wide$a, -wide$d), , drop = FALSE]
  described(wide,
    caption = paste0("Perfil de sensibilidade das medidas aos termos da tabela de ",
                     "contingência. ", unname(SENSITIVITY_CAPTIONS[column]),
                     " As quatro colunas somam um. Mediana de ",
                     max(profile$n_datasets), " conjuntos de dados."),
    column_labels = c("Medida", "Família", "a", "b", "c", "d", "Componente dominante"),
    align = c("l", "l", "r", "r", "r", "r", "l"), size = "\\footnotesize")
}

table_sparsity_robustness <- function(robustness) {
  ids <- unique(robustness$measure)
  last <- max(robustness$padding)
  d <- do.call(rbind, lapply(ids, function(id) {
    block <- robustness[robustness$measure == id, , drop = FALSE]
    final <- block[block$padding == last, , drop = FALSE]
    data.frame(measure = measure_name(id), family = measure_family(id),
               start = stats::median(block$median[block$padding == 0], na.rm = TRUE),
               final = stats::median(final$median, na.rm = TRUE),
               drift = stats::median(final$drift, na.rm = TRUE),
               spearman = stats::median(final$spearman, na.rm = TRUE),
               spearman_min = min(final$spearman, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  d <- d[order(abs(d$drift)), , drop = FALSE]
  described(d,
    caption = paste0("Resposta das medidas à inflação de ausência conjunta. Acrescentam-",
                     "se instâncias vazias ao conjunto real até ", format(last),
                     " vezes o seu tamanho, sem alterar nenhuma coocorrência. A deriva é ",
                     "a variação da mediana e o Spearman é a correlação com a ordenação ",
                     "original. Mediana de ", length(unique(robustness$dataset)),
                     " conjuntos de dados."),
    column_labels = c("Medida", "Família", "Mediana inicial", "Mediana final", "Deriva",
                      "Spearman", "Spearman mínimo"),
    align = c("l", "l", rep("r", 5)), size = "\\footnotesize")
}

table_frequency_bias <- function(bias) {
  ids <- unique(bias$measure)
  d <- do.call(rbind, lapply(ids, function(id) {
    block <- bias[bias$measure == id, , drop = FALSE]
    middle <- function(column) stats::median(block[[column]], na.rm = TRUE)
    data.frame(measure = measure_name(id), family = measure_family(id),
               rho_observed = middle("rho_observed"),
               rho_expected = middle("rho_expected"),
               rho_excess = middle("rho_excess"),
               ## Diferença com sinal, não em módulo: em Jaccard a correlação passa de
               ## positiva a negativa, e um módulo esconderia justamente isso.
               shift = middle("rho_observed") - middle("rho_excess"),
               top = middle("top"),
               stringsAsFactors = FALSE)
  }))
  d <- d[order(-abs(d$rho_expected)), , drop = FALSE]
  described(d,
    caption = paste0("Viés de frequência das medidas. A coluna sob independência é a ",
                     "correlação entre o valor que a medida daria a pares sem nenhuma ",
                     "associação e a frequência do rótulo mais raro do par: onde ela é ",
                     "alta, a medida responde à frequência e não à relação entre os ",
                     "rótulos. O deslocamento é a diferença com sinal entre o valor ",
                     "bruto e o corrigido, e mede o tamanho do artefato. A sobreposição ",
                     "é entre os ", TOP_SIZE, " pares do topo antes e depois da ",
                     "correção por acaso. Mediana de ", length(unique(bias$dataset)),
                     " conjuntos de dados."),
    column_labels = c("Medida", "Família", "Valor bruto", "Sob independência",
                      "Corrigido", "Deslocamento", "Topo em comum"),
    align = c("l", "l", rep("r", 5)), size = "\\footnotesize")
}

table_displacement <- function(drivers) {
  d <- do.call(rbind, lapply(split(drivers, paste(drivers$target, drivers$feature)),
                             function(block) {
    data.frame(pair = paste(measure_name(block$reference[1]),
                            measure_name(block$target[1]), sep = " x "),
               feature = unname(FEATURE_LABELS[block$feature[1]]),
               rho = stats::median(block$rho, na.rm = TRUE),
               rho_min = min(block$rho, na.rm = TRUE),
               rho_max = max(block$rho, na.rm = TRUE),
               median_abs = stats::median(block$median_abs, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  d <- d[order(d$pair, -abs(d$rho)), , drop = FALSE]
  described(d,
    caption = paste0("O que explica o deslocamento de posição dos pares entre duas ",
                     "medidas. A correlação é entre o deslocamento e a característica ",
                     "do par, calculada dentro de cada conjunto e resumida pela mediana ",
                     "de ", length(unique(drivers$dataset)), " conjuntos de dados."),
    column_labels = c("Par de medidas", "Característica", "Spearman", "Mínimo", "Máximo",
                      "Deslocamento mediano"),
    align = c("l", "l", rep("r", 4)), size = "\\footnotesize")
}

table_top_composition <- function(composition) {
  ids <- unique(composition$measure)
  d <- do.call(rbind, lapply(ids, function(id) {
    block <- composition[composition$measure == id, , drop = FALSE]
    share <- function(band, column = "share") {
      stats::median(block[[column]][block$band == band], na.rm = TRUE)
    }
    rare <- block$share[block$band == TERCILE_LABELS[1]]
    data.frame(measure = measure_name(id), family = measure_family(id),
               rare = share(TERCILE_LABELS[1]), middle = share(TERCILE_LABELS[2]),
               frequent = share(TERCILE_LABELS[3]),
               rare_all = share(TERCILE_LABELS[1], "share_all"),
               rare_min = min(rare), rare_max = max(rare),
               stringsAsFactors = FALSE)
  }))
  d <- d[order(-d$frequent), , drop = FALSE]
  described(d,
    caption = paste0("Composição dos ", composition$k[1], " pares de maior valor de cada ",
                     "medida por tercil de frequência do rótulo mais raro do par, com os ",
                     "tercis calculados dentro de cada conjunto. A coluna de referência é ",
                     "a fração de todos os pares no tercil dos raros. Mediana de ",
                     length(unique(composition$dataset)), " conjuntos de dados, com mínimo ",
                     "e máximo da fração de raros entre os conjuntos."),
    column_labels = c("Medida", "Família", "Raros", "Intermediários", "Frequentes",
                      "Raros, todos os pares", "Raros, mínimo", "Raros, máximo"),
    align = c("l", "l", rep("r", 6)), digits = 3, size = "\\footnotesize")
}

table_frequency_cells <- function(cells) {
  ids <- unique(cells$measure)
  keep <- c(paste(TERCILE_LABELS[1], TERCILE_LABELS[1], sep = " / "),
            paste(TERCILE_LABELS[1], TERCILE_LABELS[3], sep = " / "),
            paste(TERCILE_LABELS[3], TERCILE_LABELS[3], sep = " / "))
  d <- do.call(rbind, lapply(ids, function(id) {
    block <- cells[cells$measure == id, , drop = FALSE]
    value <- vapply(keep, function(level) {
      stats::median(block$median[block$cell == level], na.rm = TRUE)
    }, numeric(1))
    data.frame(measure = measure_name(id), family = measure_family(id),
               rare_rare = value[[1]], rare_frequent = value[[2]],
               frequent_frequent = value[[3]],
               spread = max(value, na.rm = TRUE) - min(value, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  d <- d[order(-d$spread), , drop = FALSE]
  described(d,
    caption = paste0("Mediana de cada medida por classe de frequência do par de rótulos. ",
                     "Os rótulos são divididos em tercis dentro de cada conjunto. A ",
                     "amplitude é a diferença entre a maior e a menor das três colunas e ",
                     "mede o quanto a medida depende da frequência. Mediana de ",
                     length(unique(cells$dataset)), " conjuntos de dados."),
    column_labels = c("Medida", "Família", "Raro com raro", "Raro com frequente",
                      "Frequente com frequente", "Amplitude"),
    align = c("l", "l", rep("r", 4)), size = "\\footnotesize")
}

table_collapse <- function(collapse, discrimination_) {
  ids <- unique(collapse$measure)
  d <- do.call(rbind, lapply(ids, function(id) {
    block <- collapse[collapse$measure == id, , drop = FALSE]
    disc <- discrimination_[discrimination_$measure == id, , drop = FALSE]
    data.frame(measure = measure_name(id), family = measure_family(id),
               near_max = stats::median(block$near_max, na.rm = TRUE),
               near_max_worst = max(block$near_max, na.rm = TRUE),
               span = stats::median(block$span, na.rm = TRUE),
               entropy = stats::median(disc$entropy, na.rm = TRUE),
               prop_distinct = stats::median(disc$prop_distinct, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  d <- d[order(d$near_max), , drop = FALSE]
  described(d,
    caption = paste0("Colapso e poder discriminativo das medidas na escada de densidade. ",
                     "A fração junto ao máximo conta os pares que a medida coloca a ",
                     "menos de 0,01 do seu maior valor no conjunto; o pior caso é o ",
                     "conjunto mais esparso. Mediana de ",
                     length(unique(collapse$dataset)), " conjuntos de dados."),
    column_labels = c("Medida", "Família", "Junto ao máximo", "Pior caso", "Amplitude",
                      "Entropia", "Valores distintos"),
    align = c("l", "l", rep("r", 5)), size = "\\footnotesize")
}

## A carteira de identidade das medidas: uma linha por medida com o que cada pergunta
## descobriu sobre ela. É o produto de recomendação do trabalho.
table_measure_profile <- function(profile, robustness, bias, collapse) {
  ids <- unique(profile$measure)
  last <- max(robustness$padding)

  d <- do.call(rbind, lapply(ids, function(id) {
    shares <- profile[profile$measure == id, , drop = FALSE]
    share <- stats::setNames(shares$share, shares$component)
    final <- robustness[robustness$measure == id & robustness$padding == last, ,
                        drop = FALSE]
    bias_rows <- bias[bias$measure == id, , drop = FALSE]
    collapse_rows <- collapse[collapse$measure == id, , drop = FALSE]

    data.frame(
      measure = measure_name(id),
      family = measure_family(id),
      formula = measure_info(id)$formula,
      dominant = unname(COMPONENT_LABELS[shares$component[which.max(shares$share)]]),
      uses_d = if (isTRUE(share[["d"]] > 1e-9)) "sim" else "não",
      drift = stats::median(final$drift, na.rm = TRUE),
      spearman = stats::median(final$spearman, na.rm = TRUE),
      bias = stats::median(bias_rows$rho_expected, na.rm = TRUE),
      near_max = stats::median(collapse_rows$near_max, na.rm = TRUE),
      stringsAsFactors = FALSE)
  }))
  d <- d[order(abs(d$bias), abs(d$drift)), , drop = FALSE]
  described(d,
    caption = paste0("Síntese do comportamento das ", length(ids), " medidas. A deriva e ",
                     "o Spearman vêm da inflação de ausência conjunta até ", format(last),
                     " vezes o tamanho do conjunto; o viés é a correlação com a ",
                     "frequência dos rótulos sob independência; a fração junto ao máximo ",
                     "mede o colapso. Uma medida com viés próximo de zero, deriva ",
                     "próxima de zero e Spearman igual a um é indiferente tanto à ",
                     "frequência dos rótulos quanto ao tamanho do conjunto."),
    column_labels = c("Medida", "Família", "Fórmula", "Componente dominante", "Usa d",
                      "Deriva", "Spearman", "Viés", "Junto ao máximo"),
    align = c("l", "l", "l", "l", "c", rep("r", 4)), digits = 3,
    type = "quadro", size = "\\scriptsize")
}
