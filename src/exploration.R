## Figuras e tabelas das questões exploratórias do TCC, QP1 a QP7 e a síntese, gravadas
## por experiments/07-tcc.R.
##
## Mesma convenção de src/questions.R: `plot_*` devolve um ggplot e `table_*` devolve um
## data frame descrito por `described()`. Os cálculos vêm dos verbos do fim de
## src/compare.R; nada aqui grava arquivo.

## Mediana entre conjuntos de cada coluna numérica, agrupando pelas colunas `by`.
median_by <- function(d, by, columns) {
  out <- stats::aggregate(d[, columns, drop = FALSE], by = d[, by, drop = FALSE],
                          FUN = stats::median, na.rm = TRUE)
  out
}

## Acrescenta densidade e número de rótulos a uma tabela por conjunto, ordenando pela
## densidade, que é o eixo de esparsidade do trabalho.
with_density <- function(d) {
  properties <- properties_table(unique(d$dataset))[, c("dataset", "n_labels", "density")]
  d <- merge(properties, d, by = "dataset")
  d[order(d$density), , drop = FALSE]
}

pair_label <- function(x, y) paste(measure_name(x), measure_name(y), sep = " x ")

## ---------------------------------------------------------------------------------
## QP2. Identidades das medidas excluídas
## ---------------------------------------------------------------------------------

## `sim` precisa conter as medidas dos dois lados de cada identidade.
IDENTITY_PAIRS <- list(
  list(measure = "dice", base = "jaccard", formula = "2J / (1 + J)",
       f = function(p) 2 * p$jaccard / (1 + p$jaccard)),
  list(measure = "sokal_sneath_1", base = "jaccard", formula = "J / (2 - J)",
       f = function(p) p$jaccard / (2 - p$jaccard)),
  list(measure = "rogers_tanimoto", base = "sokal_michener", formula = "SM / (2 - SM)",
       f = function(p) p$sokal_michener / (2 - p$sokal_michener)),
  list(measure = "hamann", base = "sokal_michener", formula = "2 SM - 1",
       f = function(p) 2 * p$sokal_michener - 1)
)

identity_check <- function(sim) {
  do.call(rbind, lapply(IDENTITY_PAIRS, function(identity) {
    by_dataset(sim, function(block) {
      left <- block[[identity$measure]]
      right <- identity$f(block)
      ok <- is.finite(left) & is.finite(right)
      data.frame(measure = identity$measure, base = identity$base,
                 formula = identity$formula,
                 deviation = max(abs(left[ok] - right[ok])),
                 spearman = paired_spearman(left, block[[identity$base]]),
                 top = top_overlap(left, block[[identity$base]]),
                 pearson = suppressWarnings(stats::cor(left[ok], block[[identity$base]][ok])),
                 stringsAsFactors = FALSE)
    })
  }))
}

table_identities <- function(check) {
  d <- do.call(rbind, lapply(split(check, check$measure), function(b) {
    data.frame(measure = measure_name(b$measure[1]), base = measure_name(b$base[1]),
               formula = b$formula[1], deviation = max(b$deviation),
               spearman = min(b$spearman), top = min(b$top), pearson = min(b$pearson),
               stringsAsFactors = FALSE)
  }))
  rownames(d) <- NULL
  described(d,
    caption = paste0("Medidas excluídas por serem função monótona de outra do conjunto. ",
                     "Desvio é a maior diferença absoluta entre a medida e a expressão ",
                     "em função da base, sobre todos os pares dos ",
                     length(unique(check$dataset)), " conjuntos; Spearman, topo e ",
                     "Pearson são os menores valores entre os conjuntos."),
    column_labels = c("Medida", "Base", "Expressão", "Desvio máximo", "Spearman mínimo",
                      "Topo mínimo", "Pearson mínimo"),
    align = c("l", "l", "l", rep("r", 4)), size = "\\footnotesize")
}

## ---------------------------------------------------------------------------------
## QP2. Concordância
## ---------------------------------------------------------------------------------

table_concordance <- function(concordance, consistency) {
  d <- with_density(concordance)
  d <- d[, c("dataset", "n_labels", "density", "n_pairs", "w", "chi2", "p")]
  described(d,
    caption = paste0("Concordância das ", concordance$n_measures[1], " medidas na ",
                     "ordenação dos pares de rótulos, pelo W de Kendall, dentro de cada ",
                     "conjunto (0 é nenhuma concordância e 1 é ordenação idêntica). Entre ",
                     "conjuntos, a ordem dos ", consistency$n_measure_pairs[1],
                     " pares de medidas por correlação de Spearman tem W = ",
                     formatC(consistency$w, format = "f", digits = 3, decimal.mark = ","),
                     " (p = ", formatC(consistency$p, format = "e", digits = 1,
                                       decimal.mark = ","), ")."),
    column_labels = c("Conjunto", "Rótulos", "Densidade", "Pares", "W de Kendall",
                      "Qui-quadrado", "p"),
    align = c("l", rep("r", 6)), digits = 4, size = "\\footnotesize")
}

table_agreement_full <- function(ag) {
  blocks <- split(ag, paste(ag$measure_a, ag$measure_b))
  d <- do.call(rbind, lapply(blocks, function(block) {
    middle <- function(column) stats::median(block[[column]], na.rm = TRUE)
    data.frame(pair = pair_label(block$measure_a[1], block$measure_b[1]),
               pearson = middle("pearson"), spearman = middle("spearman"),
               kendall = middle("kendall"), mae = middle("mae"),
               wasserstein = middle("wasserstein"), top = middle("top"),
               bottom = middle("bottom"),
               spearman_min = min(block$spearman, na.rm = TRUE),
               spearman_max = max(block$spearman, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  d$difference <- d$spearman - d$pearson
  d <- d[order(-d$spearman), , drop = FALSE]
  rownames(d) <- NULL
  described(d,
    caption = paste0("Concordância entre os pares de medidas, mediana dos ",
                     length(unique(ag$dataset)), " conjuntos. Pearson compara valores; ",
                     "Spearman e Kendall, ordens; MAE e Wasserstein, valores ",
                     "normalizados par a par e distribuições; topo e base, a ",
                     "sobreposição de Jaccard entre os ", TOP_SIZE, " pares mais e menos ",
                     "similares. Spearman mínimo e máximo são os extremos entre os ",
                     "conjuntos; a última coluna separa concordância de ordem de ",
                     "concordância de valor."),
    column_labels = c("Par de medidas", "Pearson", "Spearman", "Kendall", "MAE",
                      "Wasserstein", "Topo", "Base", "Spearman mín.", "Spearman máx.",
                      "Spearman menos Pearson"),
    align = c("l", rep("r", 10)), digits = 3, size = "\\scriptsize")
}

## Kulczynski II e Simpson combinam as mesmas proporções condicionais de Ochiai,
## a/(a + b) e a/(a + c), uma pela média aritmética e a outra pelo máximo.
table_excluded_cooccurrence <- function(ag) {
  d <- table_agreement_full(ag)
  attr(d, "caption") <- paste0("Concordância entre Ochiai, Kulczynski II e Simpson, que ",
                               "combinam as mesmas proporções condicionais a/(a+b) e ",
                               "a/(a+c) pela média geométrica, pela média aritmética e ",
                               "pelo máximo. Mediana dos ", length(unique(ag$dataset)),
                               " conjuntos; Spearman mínimo e máximo são os extremos ",
                               "entre os conjuntos.")
  d
}

## ---------------------------------------------------------------------------------
## QP3. Efeito de d
## ---------------------------------------------------------------------------------

table_d_effect <- function(effect, test) {
  d <- with_density(effect)
  d <- d[, c("dataset", "density", "spearman_with_d", "spearman_without_d",
             "top_with_d", "top_without_d")]
  reference <- measure_name(effect$reference[1])
  with_d <- measure_name(effect$with_d[1])
  without_d <- measure_name(effect$without_d[1])
  described(d,
    caption = paste0("Concordância de ", reference, " com ", with_d, ", que usa d, e com ",
                     without_d, ", que também ignora d. Wilcoxon pareado sobre os ",
                     test[["n"]], " conjuntos: V = ", format(test[["v"]]), ", p = ",
                     formatC(test[["p"]], format = "f", digits = 4, decimal.mark = ","),
                     "; a concordância sem d é maior em ", test[["positive"]], " de ",
                     test[["n"]], " conjuntos."),
    column_labels = c("Conjunto", "Densidade", paste("Spearman com", with_d),
                      paste("Spearman com", without_d), paste("Topo com", with_d),
                      paste("Topo com", without_d)),
    align = c("l", rep("r", 5)), digits = 3, size = "\\footnotesize")
}

table_d_groups <- function(groups) {
  wide <- stats::reshape(groups[, c("dataset", "relation", "spearman")],
                         idvar = "dataset", timevar = "relation", direction = "wide")
  names(wide) <- sub("^spearman\\.", "", names(wide))
  d <- with_density(wide)
  columns <- intersect(c("Ambas ignoram d", "Entre grupos", "Ambas usam d"), names(d))
  d <- d[, c("dataset", "density", columns)]
  described(d,
    caption = paste0("Mediana do módulo da correlação de Spearman entre pares de medidas, ",
                     "separada pela relação com d: as duas medidas ignoram d, uma ignora ",
                     "e a outra usa, ou as duas usam."),
    column_labels = c("Conjunto", "Densidade", columns),
    align = c("l", rep("r", 1 + length(columns))), digits = 3, size = "\\footnotesize")
}

plot_d_effect <- function(effect) {
  data <- with_density(effect)
  data$dataset <- factor(data$dataset, levels = data$dataset)
  long <- rbind(
    data.frame(dataset = data$dataset, measure = measure_name(data$with_d),
               spearman = data$spearman_with_d),
    data.frame(dataset = data$dataset, measure = measure_name(data$without_d),
               spearman = data$spearman_without_d))
  ggplot(long, aes(x = spearman, y = dataset)) +
    geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_line(aes(group = dataset), colour = AXIS, linewidth = 0.5) +
    geom_point(aes(colour = measure), size = 2) +
    scale_colour_manual(NULL, values = c(FAMILY_COLORS[["Casamento"]],
                                         FAMILY_COLORS[["Coocorrência"]])) +
    scale_x_continuous(limits = c(-1, 1), labels = decimal_label(1)) +
    labs(x = paste("Correlação de Spearman com", measure_name(effect$reference[1])),
         y = NULL,
         caption = paste0("Um par de pontos por conjunto, ordenados por densidade ",
                          "crescente de baixo para cima. A distância entre os pontos é o ",
                          "efeito de contar a ausência conjunta como concordância.")) +
    theme_project(base_size = 9) +
    theme(legend.position = "top")
}

## ---------------------------------------------------------------------------------
## QP5. Coocorrência e dependência
## ---------------------------------------------------------------------------------

table_cooccurrence_dependence <- function(cd) {
  d <- with_density(cd)
  d <- d[, c("dataset", "density", "spearman", "n_top_cooccurrence", "weak_dependence",
             "negative_dependence", "n_top_dependence", "outside_cooccurrence")]
  x <- measure_name(cd$cooccurrence[1])
  y <- measure_name(cd$dependence[1])
  described(d,
    caption = paste0("Coocorrência e dependência. Entre os ", cd$n_top_cooccurrence[1],
                     " pares de maior ", x, ", a fração com |", y, "| < ",
                     formatC(WEAK_ASSOCIATION, format = "f", digits = 1, decimal.mark = ","),
                     ", correlação desprezível segundo SCHOBER, BOER e SCHWARTE (2018), e a ",
                     "fração com ", y, " negativo; entre os ", cd$n_top_dependence[1],
                     " pares de maior ", y, ", a fração que fica fora do topo de ", x, "."),
    column_labels = c("Conjunto", "Densidade", paste("Spearman", x, "x", y),
                      paste("Pares no topo de", x), "Com dependência fraca",
                      "Com dependência negativa", paste("Pares no topo de", y),
                      paste("Fora do topo de", x)),
    align = c("l", rep("r", 7)), digits = 3, size = "\\footnotesize")
}

## ---------------------------------------------------------------------------------
## QP1. Valores indefinidos
## ---------------------------------------------------------------------------------

table_undefined <- function(undefined) {
  wide <- stats::reshape(undefined[, c("dataset", "measure", "share_undefined")],
                         idvar = "measure", timevar = "dataset", direction = "wide")
  names(wide) <- sub("^share_undefined\\.", "", names(wide))
  order_ <- with_density(data.frame(dataset = unique(undefined$dataset)))$dataset
  wide <- wide[, c("measure", order_)]
  wide$measure <- measure_name(wide$measure)
  rownames(wide) <- NULL
  described(wide,
    caption = paste0("Fração de pares em que a medida fica indefinida, divisão de zero ",
                     "por zero, por conjunto, em ordem crescente de densidade."),
    column_labels = c("Medida", order_),
    align = c("l", rep("r", length(order_))), digits = 4, size = "\\footnotesize")
}

## ---------------------------------------------------------------------------------
## QP4 a QP6. Raridade, teto de Russell-Rao, sinal da NMI e saturação de Yule Q
## ---------------------------------------------------------------------------------

table_rarity <- function(rarity) {
  d <- with_density(rarity)
  d <- d[, c("dataset", "density", "share_never", "rho_all", "rho_cooccurring",
             "rho_never")]
  described(d,
    caption = paste0("Correlação de Spearman entre ", measure_name(rarity$measure[1]),
                     " e a raridade do par, $-(p_i + p_j)$, em todos os pares, nos que ",
                     "coocorrem ao menos uma vez e nos que nunca coocorrem (a = 0)."),
    column_labels = c("Conjunto", "Densidade", "Pares com a = 0", "Todos os pares",
                      "Com a > 0", "Com a = 0"),
    align = c("l", rep("r", 5)), digits = 4, size = "\\footnotesize")
}

table_ceiling <- function(ceiling) {
  d <- with_density(ceiling)
  d <- d[, c("dataset", "density", "rho_p_min", "ceiling_used", "share_at_ceiling",
             "above_ceiling")]
  described(d,
    caption = paste0("Teto de ", measure_name(ceiling$measure[1]), ". Correlação de ",
                     "Spearman com a frequência do rótulo mais raro do par; mediana, entre ",
                     "os pares que coocorrem, da fração do teto $\\min(p_i, p_j)$ ",
                     "atingida; fração de pares no teto, isto é, em que o rótulo raro só ",
                     "aparece junto com o outro; e número de pares acima do teto, que tem ",
                     "de ser zero."),
    column_labels = c("Conjunto", "Densidade", "Spearman com p_min", "Fração do teto",
                      "No teto", "Acima do teto"),
    align = c("l", rep("r", 5)), digits = 4, size = "\\footnotesize")
}

table_sign_blindness <- function(sign) {
  d <- with_density(sign)
  d <- d[, c("dataset", "density", "share_negative", "negative_in_top", "never_in_top",
             "rho_signed", "rho_absolute")]
  x <- measure_name(sign$information[1])
  y <- measure_name(sign$signed[1])
  described(d,
    caption = paste0("Cegueira de ", x, " ao sinal. Fração dos pares com ", y,
                     " negativo no conjunto e entre os ", sign$k[1], " pares de maior ", x,
                     "; fração desses pares que nunca coocorrem; e Spearman de ", x,
                     " com ", y, " e com |", y, "|."),
    column_labels = c("Conjunto", "Densidade", paste(y, "< 0, todos"),
                      paste(y, "< 0, topo"), "a = 0, topo", paste("Spearman com", y),
                      paste0("Spearman com |", y, "|")),
    align = c("l", rep("r", 6)), digits = 3, size = "\\footnotesize")
}

table_saturation <- function(sat) {
  d <- with_density(sat)
  d <- d[, c("dataset", "density", "share_never", "share_minus_one", "share_plus_one",
             "share_undefined", "prop_distinct")]
  described(d,
    caption = paste0("Saturação de ", measure_name(sat$measure[1]), ": fração de pares ",
                     "que nunca coocorrem, fração com valor exatamente -1 e exatamente 1, ",
                     "fração indefinida e proporção de valores distintos entre os pares."),
    column_labels = c("Conjunto", "Densidade", "a = 0", "Igual a -1", "Igual a 1",
                      "Indefinido", "Valores distintos"),
    align = c("l", rep("r", 6)), digits = 4, size = "\\footnotesize")
}

plot_rarity <- function(sim, measure = "sokal_michener", max_points = 4000) {
  data <- sim[is.finite(sim[[measure]]), , drop = FALSE]
  data$marginals <- data$p_i + data$p_j
  data$value <- data[[measure]]
  data$kind <- ifelse(data$a == 0, "Nunca coocorrem (a = 0)", "Coocorrem (a > 0)")
  if (nrow(data) > max_points) {
    set.seed(SAMPLE_SEED)
    data <- data[sort(sample.int(nrow(data), max_points)), , drop = FALSE]
  }
  ggplot(data, aes(x = marginals, y = value, colour = kind)) +
    geom_abline(slope = -1, intercept = 1, colour = AXIS, linewidth = 0.4,
                linetype = "22") +
    geom_point(size = 0.6, stroke = 0, alpha = 0.6) +
    scale_colour_manual(NULL, values = c(FAMILY_COLORS[["Coocorrência"]],
                                         FAMILY_COLORS[["Casamento"]])) +
    scale_x_continuous(labels = decimal_label(2)) +
    scale_y_continuous(labels = decimal_label(2)) +
    labs(x = "Soma das frequências dos dois rótulos, p_i + p_j",
         y = paste("Valor de", measure_name(measure)),
         caption = paste0("A reta tracejada é 1 - (p_i + p_j), o valor exato de ",
                          measure_name(measure), " quando a = 0. ",
                          datasets_note(sim, "Um ponto por par de rótulos, "),
                          " Amostra de até ", max_points, " pares.")) +
    theme_project(base_size = 9) +
    theme(legend.position = "top") +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
}

## ---------------------------------------------------------------------------------
## QP1 e QP7. Interpretação dos valores e pares exemplares
## ---------------------------------------------------------------------------------

table_interpretation <- function(bands) {
  d <- median_by(bands, "measure", c("expected", "p50", "p75", "p90", "p99",
                                     "above_expected"))
  d$measure <- measure_name(d$measure)
  d <- d[order(d$p50), , drop = FALSE]
  rownames(d) <- NULL
  described(d,
    caption = paste0("Referência de interpretação de cada medida, mediana dos ",
                     length(unique(bands$dataset)), " conjuntos. Esperado é o valor ",
                     "mediano que a medida teria se os dois rótulos de cada par fossem ",
                     "independentes com as mesmas frequências; os percentis são do valor ",
                     "observado; a última coluna é a fração de pares acima do esperado ",
                     "sob independência."),
    column_labels = c("Medida", "Esperado sob independência", "P50", "P75", "P90", "P99",
                      "Acima do esperado"),
    align = c("l", rep("r", 6)), digits = 3, size = "\\footnotesize")
}

table_example_pairs <- function(examples, measures) {
  d <- examples[, c("dataset", "label_i", "label_j", "a", "b", "c", "d", measures)]
  described(d,
    caption = paste0("Em cada conjunto, o par de rótulos com o maior deslocamento de ",
                     "posição entre Jaccard e Sokal-Michener, com sua tabela de ",
                     "contingência e sua posição relativa no ranking de cada medida ",
                     "(0 é o par mais similar do conjunto e 1 o menos similar)."),
    column_labels = c("Conjunto", "Rótulo i", "Rótulo j", "a", "b", "c", "d",
                      measure_name(measures)),
    align = c("l", "l", "l", rep("r", 4 + length(measures))), digits = 2,
    size = "\\scriptsize")
}

## ---------------------------------------------------------------------------------
## QP2 e QP7. Partições das medidas e dos rótulos
## ---------------------------------------------------------------------------------

table_measure_partitions <- function(partitions, agreement_) {
  wide <- stats::reshape(partitions, idvar = "measure", timevar = "dataset",
                         direction = "wide")
  names(wide) <- sub("^group\\.", "", names(wide))
  order_ <- with_density(data.frame(dataset = unique(partitions$dataset)))$dataset
  wide <- wide[, c("measure", order_)]
  wide$measure <- measure_name(wide$measure)
  rownames(wide) <- NULL
  described(wide,
    caption = paste0("Grupos de medidas em cada conjunto, por agrupamento hierárquico ",
                     "com ligação média sobre 1 - |Spearman| e corte em ",
                     formatC(STRONG_CORRELATION_CUT, format = "f", digits = 1,
                             decimal.mark = ","),
                     " (correlação de pelo menos 0,7 em módulo). Os números identificam ",
                     "grupos só dentro da coluna. ARI mediano entre as partições dos ",
                     "conjuntos: ",
                     formatC(stats::median(agreement_$ari, na.rm = TRUE), format = "f",
                             digits = 3, decimal.mark = ","),
                     " (mínimo ", formatC(min(agreement_$ari, na.rm = TRUE), format = "f",
                                           digits = 3, decimal.mark = ","), ")."),
    column_labels = c("Medida", order_),
    align = c("l", rep("r", length(order_))), digits = 0, size = "\\footnotesize")
}

neighbor_agreement_matrix <- function(agreement_, measures) {
  aggregated <- median_by(agreement_, c("measure_a", "measure_b"), "overlap")
  labels <- measure_name(measures)
  M <- matrix(NA_real_, length(measures), length(measures),
              dimnames = list(labels, labels))
  ia <- match(aggregated$measure_a, measures)
  ib <- match(aggregated$measure_b, measures)
  M[cbind(ia, ib)] <- aggregated$overlap
  M[cbind(ib, ia)] <- aggregated$overlap
  diag(M) <- 1
  M
}

table_neighbor_agreement <- function(agreement_) {
  d <- median_by(agreement_, c("measure_a", "measure_b"), c("overlap", "same"))
  spread <- stats::aggregate(agreement_$overlap,
                             by = list(measure_a = agreement_$measure_a,
                                       measure_b = agreement_$measure_b),
                             FUN = function(v) c(min(v, na.rm = TRUE),
                                                 max(v, na.rm = TRUE)))
  d <- merge(d, data.frame(spread[, 1:2], min = spread$x[, 1], max = spread$x[, 2]),
             by = c("measure_a", "measure_b"))
  d <- data.frame(pair = pair_label(d$measure_a, d$measure_b), overlap = d$overlap,
                  min = d$min, max = d$max, same = d$same, stringsAsFactors = FALSE)
  d <- d[order(-d$overlap), , drop = FALSE]
  rownames(d) <- NULL
  described(d,
    caption = paste0("Concordância entre as medidas quanto ao vizinho mais próximo de cada ",
                     "rótulo, isto é, o rótulo de maior similaridade com ele. Sobreposição ",
                     "é a média, sobre os rótulos, da sobreposição de Jaccard entre os ",
                     "vizinhos segundo as duas medidas (empates entram todos); mediana, ",
                     "mínimo e máximo entre os ", length(unique(agreement_$dataset)),
                     " conjuntos. A última coluna é a fração mediana de rótulos com ",
                     "exatamente os mesmos vizinhos."),
    column_labels = c("Par de medidas", "Sobreposição mediana", "Mínimo", "Máximo",
                      "Mesmo vizinho"),
    align = c("l", rep("r", 4)), digits = 3, size = "\\footnotesize")
}

## Sobreposição média de cada medida com as demais, em cada conjunto.
table_neighbor_by_dataset <- function(agreement_) {
  both <- rbind(agreement_[, c("dataset", "measure_a", "overlap")],
                stats::setNames(agreement_[, c("dataset", "measure_b", "overlap")],
                                c("dataset", "measure_a", "overlap")))
  d <- stats::aggregate(overlap ~ dataset + measure_a, data = both, FUN = mean)
  wide <- stats::reshape(d, idvar = "measure_a", timevar = "dataset", direction = "wide")
  names(wide) <- sub("^overlap\\.", "", names(wide))
  order_ <- with_density(data.frame(dataset = unique(d$dataset)))$dataset
  wide <- wide[, c("measure_a", order_)]
  wide$measure_a <- measure_name(wide$measure_a)
  rownames(wide) <- NULL
  described(wide,
    caption = paste0("Sobreposição média dos vizinhos mais próximos de cada medida com ",
                     "os das outras ", length(unique(d$measure_a)) - 1, " medidas, em ",
                     "cada conjunto, em ordem crescente de densidade."),
    column_labels = c("Medida", order_),
    align = c("l", rep("r", length(order_))), digits = 2, size = "\\footnotesize")
}

plot_neighbor_agreement <- function(agreement_, measures) {
  plot_matrix(neighbor_agreement_matrix(agreement_, measures), "Sobreposição",
              caption = paste0("Sobreposição entre os vizinhos mais próximos de cada ",
                               "rótulo segundo cada par de medidas, média sobre os rótulos ",
                               "e mediana dos ", length(unique(agreement_$dataset)),
                               " conjuntos. 1 é o mesmo vizinho para todos os rótulos."))
}

## ---------------------------------------------------------------------------------
## QP6. Estabilidade amostral
## ---------------------------------------------------------------------------------

bootstrap_summary <- function(boot) {
  median_by(boot, c("dataset", "measure", "stratum"), c("spearman", "top"))
}

table_bootstrap <- function(boot) {
  per_dataset <- bootstrap_summary(boot)
  d <- median_by(per_dataset, c("measure", "stratum"), "spearman")
  wide <- stats::reshape(d, idvar = "measure", timevar = "stratum", direction = "wide")
  names(wide) <- sub("^spearman\\.", "", names(wide))
  top <- median_by(per_dataset[per_dataset$stratum == "Todos", , drop = FALSE],
                   "measure", "top")
  wide <- merge(wide, top, by = "measure")
  columns <- c("Todos", TERCILE_LABELS)
  wide <- wide[order(-wide$Todos), c("measure", columns, "top")]
  wide$measure <- measure_name(wide$measure)
  rownames(wide) <- NULL
  described(wide,
    caption = paste0("Estabilidade de cada medida sob reamostragem das instâncias com ",
                     "reposição, ", max(boot$replicate), " réplicas por conjunto. ",
                     "Spearman entre o valor original e o reamostrado nos mesmos pares, em ",
                     "todos os pares e por tercil de frequência do rótulo mais raro; topo ",
                     "é a sobreposição dos ", TOP_SIZE, " pares mais similares. Mediana ",
                     "das réplicas e depois dos ", length(unique(boot$dataset)),
                     " conjuntos."),
    column_labels = c("Medida", "Todos os pares", "Raros", "Intermediários", "Frequentes",
                      "Topo"),
    align = c("l", rep("r", 5)), digits = 3, size = "\\footnotesize")
}

plot_bootstrap <- function(boot) {
  per_dataset <- bootstrap_summary(boot)
  per_dataset <- per_dataset[per_dataset$stratum != "Todos", , drop = FALSE]
  per_dataset$stratum <- factor(per_dataset$stratum, levels = TERCILE_LABELS)
  per_dataset$measure_name <- measure_factor(per_dataset$measure,
                                             unique(per_dataset$measure))
  per_dataset$family <- measure_family(per_dataset$measure)
  ggplot(per_dataset, aes(x = stratum, y = spearman)) +
    geom_line(aes(group = dataset), colour = AXIS, linewidth = 0.3) +
    geom_point(aes(colour = family), size = 1.2) +
    facet_wrap(~ measure_name, nrow = 1) +
    scale_family("colour") +
    scale_y_continuous(labels = decimal_label(2)) +
    labs(x = "Tercil de frequência do rótulo mais raro do par",
         y = "Spearman entre original e reamostrado",
         caption = paste0("Mediana de ", max(boot$replicate), " réplicas por conjunto; ",
                          "uma linha por conjunto de dados.")) +
    theme_project(base_size = 8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
}

## ---------------------------------------------------------------------------------
## Síntese. Friedman e Nemenyi
## ---------------------------------------------------------------------------------

## `criteria` é uma lista nomeada; cada item traz a matriz conjuntos x medidas, o sentido
## e a descrição do critério.
table_friedman <- function(criteria) {
  rows <- lapply(names(criteria), function(name) {
    item <- criteria[[name]]
    result <- friedman_nemenyi(item$matrix, item$larger_is_better)
    if (is.null(result)) return(NULL)
    ranks <- as.data.frame(as.list(result$mean_rank))
    cbind(data.frame(criterion = item$label, n = result$n_datasets,
                     chi2 = result$statistic, p = result$p_value, cd = result$cd,
                     stringsAsFactors = FALSE), ranks)
  })
  d <- do.call(rbind, rows)
  measures <- setdiff(names(d), c("criterion", "n", "chi2", "p", "cd"))
  described(d,
    caption = paste0("Rank médio de cada medida por critério, entre os conjuntos de dados ",
                     "(1 é a melhor), com o teste de Friedman e a diferença crítica de ",
                     "Nemenyi a 5\\% (DEMŠAR, 2006). Duas medidas só diferem ",
                     "significativamente quando seus ranks médios se afastam mais do que ",
                     "a diferença crítica."),
    column_labels = c("Critério", "Conjuntos", "Qui-quadrado", "p", "Diferença crítica",
                      measure_name(measures)),
    align = c("p{3cm}", rep("r", 4 + length(measures))), digits = 2,
    size = "\\scriptsize")
}

## Uma linha por critério, conjunto e medida, com o valor que entrou no teste.
criteria_long <- function(criteria) {
  do.call(rbind, lapply(names(criteria), function(name) {
    M <- criteria[[name]]$matrix
    data.frame(criterion = criteria[[name]]$label,
               dataset = rep(rownames(M), times = ncol(M)),
               measure = rep(colnames(M), each = nrow(M)),
               value = as.vector(M), stringsAsFactors = FALSE)
  }))
}

## Mediana entre os conjuntos de cada critério, por medida: o perfil que acompanha os
## ranks de table_friedman().
table_criteria_profile <- function(criteria) {
  medians <- sapply(criteria, function(item) apply(item$matrix, 2, stats::median,
                                                   na.rm = TRUE))
  d <- data.frame(measure = measure_name(rownames(medians)), medians, row.names = NULL,
                  check.names = FALSE, stringsAsFactors = FALSE)
  described(d,
    caption = paste0("Mediana entre os conjuntos de cada critério da síntese, por medida, ",
                     "na escala original de cada critério."),
    column_labels = c("Medida", vapply(criteria, `[[`, "", "label")),
    align = c("l", rep("r", length(criteria))), digits = 3, size = "\\scriptsize")
}

## ---------------------------------------------------------------------------------
## QP4. Intervenções sobre as características do conjunto
## ---------------------------------------------------------------------------------

## Mediana, extremos e consistência de sinal de uma estatística calculada por conjunto,
## para cada medida. Mesmo critério de table_feature_correlation(): em quantos conjuntos
## o sinal coincide com o da mediana.
rho_by_measure <- function(d, column = "rho") {
  do.call(rbind, lapply(unique(d$measure), function(id) {
    v <- finite_values(d[[column]][d$measure == id])
    if (length(v) == 0) {
      return(data.frame(measure = id, median = NA_real_, min = NA_real_, max = NA_real_,
                        datasets = 0L, same_sign = NA_integer_))
    }
    data.frame(measure = id, median = stats::median(v), min = min(v), max = max(v),
               datasets = length(v), same_sign = sum(sign(v) == sign(stats::median(v))))
  }))
}

## O ponto da subamostragem em que todos os conjuntos têm o mesmo número de instâncias.
equalized_point <- function(summary) {
  last <- stats::aggregate(fraction ~ dataset, data = summary, FUN = min)
  merge(summary, last, by = c("dataset", "fraction"))
}

table_subsampling <- function(summary) {
  point <- equalized_point(summary)
  point$drift <- point$median_after - point$median_before
  rho <- rho_by_measure(point, "spearman")
  drift <- stats::aggregate(drift ~ measure, data = point, FUN = stats::median)
  d <- merge(rho[, c("measure", "median", "min", "datasets")], drift, by = "measure")
  d <- d[order(-d$median), , drop = FALSE]
  d$measure <- measure_name(d$measure)
  rownames(d) <- NULL
  described(d,
    caption = paste0("Subamostragem sem reposição das instâncias até o número de ",
                     "instâncias do menor conjunto, ", min(point$instances), ". Spearman ",
                     "entre o valor no conjunto completo e na subamostra, nos mesmos ",
                     "pares, e deriva da mediana da medida. Mediana das réplicas e depois ",
                     "dos conjuntos."),
    column_labels = c("Medida", "Spearman", "Mínimo", "Conjuntos", "Deriva"),
    align = c("l", rep("r", 4)), digits = 3, size = "\\footnotesize")
}

table_subsampling_pairs <- function(summary) {
  point <- equalized_point(summary)
  d <- stats::aggregate(cbind(instances, never_before, never_after, undefined_after) ~
                          dataset, data = point, FUN = max)
  d <- with_density(d)
  d <- d[, c("dataset", "density", "instances", "never_before", "never_after",
             "undefined_after")]
  described(d,
    caption = paste0("Pares sem coocorrência no conjunto completo e na subamostra com o ",
                     "número de instâncias do menor conjunto, e fração de pares em que ",
                     "alguma medida fica indefinida na subamostra. Mediana das réplicas."),
    column_labels = c("Conjunto", "Densidade", "Instâncias", "a = 0, completo",
                      "a = 0, subamostra", "Indefinidos"),
    align = c("l", rep("r", 5)), digits = 4, size = "\\footnotesize")
}

plot_subsampling <- function(summary) {
  summary$measure_name <- measure_factor(summary$measure, unique(summary$measure))
  ggplot(summary, aes(x = instances, y = spearman, colour = dataset, group = dataset)) +
    geom_hline(yintercept = 1, colour = AXIS, linewidth = 0.3) +
    geom_line(linewidth = 0.4) +
    geom_point(size = 0.8, stroke = 0) +
    scale_colour_manual(NULL, values = grDevices::colorRampPalette(
      SEQUENTIAL_RAMP)(length(unique(summary$dataset)))) +
    scale_x_log10(labels = function(v) formatC(v, format = "d", big.mark = ".",
                                               decimal.mark = ",")) +
    scale_y_continuous(labels = decimal_label(1)) +
    facet_wrap(~ measure_name, ncol = 4) +
    labs(x = "Instâncias na subamostra (escala logarítmica)",
         y = "Spearman com o conjunto completo") +
    theme_project(base_size = 8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

## Uma linha por medida, com a mediana dos conjuntos em que a regra removeu instâncias.
table_filter_measures <- function(filtered, rule) {
  changed <- filtered[filtered$removed > 0, , drop = FALSE]
  rho <- rho_by_measure(changed, "spearman")
  medians <- stats::aggregate(cbind(median_before, median_after) ~ measure,
                              data = changed, FUN = stats::median)
  d <- merge(rho[, c("measure", "median", "min", "datasets")], medians, by = "measure")
  d <- d[order(-d$median), , drop = FALSE]
  d$measure <- measure_name(d$measure)
  rownames(d) <- NULL
  described(d,
    caption = paste0("Efeito da remoção das instâncias ", rule, " sobre cada medida, nos ",
                     "conjuntos em que havia instâncias a remover. Spearman entre o valor ",
                     "antes e depois da remoção, nos mesmos pares, e mediana da medida ",
                     "antes e depois. Mediana dos conjuntos."),
    column_labels = c("Medida", "Spearman", "Mínimo", "Conjuntos", "Mediana antes",
                      "Mediana depois"),
    align = c("l", rep("r", 5)), digits = 4, size = "\\footnotesize")
}

## Uma linha por conjunto: o que a remoção mudou no conjunto.
table_filter_properties <- function(filtered, rule) {
  d <- filtered[!duplicated(filtered$dataset), , drop = FALSE]
  d <- d[order(d$density_before), c("dataset", "removed", "density_before",
                                    "density_after", "cardinality_before",
                                    "cardinality_after", "mean_ir_before",
                                    "mean_ir_after", "never_before", "never_after")]
  rownames(d) <- NULL
  described(d,
    caption = paste0("Propriedades de cada conjunto antes e depois da remoção das ",
                     "instâncias ", rule, ", e fração de pares sem coocorrência."),
    column_labels = c("Conjunto", "Removidas", "Densidade antes", "Densidade depois",
                      "Cardinalidade antes", "Cardinalidade depois", "MeanIR antes",
                      "MeanIR depois", "a = 0 antes", "a = 0 depois"),
    align = c("l", rep("r", 9)), digits = 4, size = "\\scriptsize")
}

table_attainable <- function(attainable) {
  width <- stats::aggregate(cbind(width, position) ~ measure, data = attainable,
                            FUN = stats::median)
  rho <- rho_by_measure(attainable, "rho_ratio")
  d <- merge(width, rho[, c("measure", "median", "min", "max", "same_sign")],
             by = "measure")
  d <- d[order(d$width), c("measure", "width", "median", "min", "max", "same_sign",
                           "position")]
  d$measure <- measure_name(d$measure)
  rownames(d) <- NULL
  described(d,
    caption = paste0("Faixa de valores que cada medida pode atingir dadas as frequências ",
                     "dos dois rótulos do par. Largura mediana da faixa como fração da ",
                     "escala da medida; Spearman entre a largura e a razão entre a ",
                     "frequência do rótulo mais frequente e a do mais raro; e posição ",
                     "mediana do valor observado na faixa, de 0 no mínimo a 1 no máximo. ",
                     "Mediana dos conjuntos; mesmo sinal conta os conjuntos com o sinal ",
                     "da mediana."),
    column_labels = c("Medida", "Largura", "Spearman", "Mínimo", "Máximo", "Mesmo sinal",
                      "Posição"),
    align = c("l", rep("r", 6)), digits = 3, size = "\\footnotesize")
}

## Tabela comum às correlações calculadas por conjunto e medida.
table_rho_by_measure <- function(d, caption, column = "rho") {
  out <- rho_by_measure(d, column)
  out <- out[order(-abs(out$median)), , drop = FALSE]
  out$measure <- measure_name(out$measure)
  rownames(out) <- NULL
  described(out, caption = caption,
    column_labels = c("Medida", "Mediana", "Mínimo", "Máximo", "Conjuntos",
                      "Mesmo sinal"),
    align = c("l", rep("r", 5)), digits = 3, size = "\\footnotesize")
}

table_imbalanced_cooccurrence <- function(ic) {
  table_rho_by_measure(ic,
    paste0("Correlação de Spearman entre o valor de cada medida e a razão entre a ",
           "frequência do rótulo mais frequente e a do mais raro, apenas nos pares que ",
           "coocorrem, calculada em cada conjunto."))
}

table_marginal_share <- function(ms) {
  table_rho_by_measure(ms,
    paste0("Correlação de Spearman entre o valor observado de cada medida e o valor que ",
           "ela teria se os dois rótulos fossem independentes, com as mesmas frequências, ",
           "calculada em cada conjunto. Fica indefinida quando o valor sob independência ",
           "é o mesmo em todos os pares."))
}

table_density_cardinality <- function(associations) {
  wide <- stats::reshape(associations[, c("measure", "property", "rho")],
                         idvar = "measure", timevar = "property", direction = "wide")
  names(wide) <- sub("^rho\\.", "", names(wide))
  wide <- wide[, c("measure", "density", "cardinality")]
  wide$measure <- measure_name(wide$measure)
  rownames(wide) <- NULL
  described(wide,
    caption = paste0("Correlação de Spearman, entre os ", associations$n[1], " conjuntos, ",
                     "da mediana de cada medida com a densidade e com a cardinalidade do ",
                     "conjunto. Com essa quantidade de conjuntos, o valor é descritivo."),
    column_labels = c("Medida", "Densidade", "Cardinalidade"),
    align = c("l", "r", "r"), digits = 2, size = "\\footnotesize")
}

## Uma linha por medida e uma coluna por intervenção, com o Spearman mediano entre os
## conjuntos. As três primeiras comparam a ordem dos pares antes e depois da intervenção;
## as duas últimas medem quanto a medida acompanha as frequências dos rótulos.
table_qp4_synthesis <- function(subsampled, robustness, isolated, attainable, marginal) {
  last <- robustness[robustness$padding == max(robustness$padding), , drop = FALSE]
  parts <- list(
    subsample = rho_by_measure(equalized_point(subsampled), "spearman"),
    padding = rho_by_measure(last, "spearman"),
    isolated = rho_by_measure(isolated[isolated$removed > 0, , drop = FALSE], "spearman"),
    attainable = rho_by_measure(attainable, "rho_ratio"),
    marginal = rho_by_measure(marginal, "rho"))
  d <- Reduce(function(x, y) merge(x, y, by = "measure", all = TRUE),
              lapply(names(parts), function(name) {
                stats::setNames(parts[[name]][, c("measure", "median")],
                                c("measure", name))
              }))
  d$measure <- measure_name(d$measure)
  described(d,
    caption = paste0("Síntese da QP4, com o Spearman mediano entre os conjuntos. ",
                     "Subamostragem, inflação de instâncias vazias e remoção das ",
                     "instâncias com um único rótulo comparam a ordem dos pares antes e ",
                     "depois da intervenção; faixa atingível é a correlação da largura da ",
                     "faixa com o desbalanceamento do par; parte marginal é a correlação ",
                     "com o valor sob independência."),
    column_labels = c("Medida", "Subamostragem", "Inflação de vazias",
                      "Remoção de isoladas", "Faixa atingível", "Parte marginal"),
    align = c("l", rep("r", 5)), digits = 3, size = "\\footnotesize")
}
