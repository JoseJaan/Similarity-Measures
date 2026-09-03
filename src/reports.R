## Tabelas.
##
## Cada função recebe o resultado de `similarities()` e devolve um data frame pronto para
## leitura, com a legenda e o formato de coluna guardados como atributos. Gravar é uma
## chamada à parte: `save_table(table_summary(sim), "resumo-medidas")`.

## Anexa ao data frame o que `save_table()` precisa saber para escrever o LaTeX.
described <- function(d, caption, column_labels, align = NULL, digits = 4,
                      type = "table", size = NULL) {
  attr(d, "caption") <- caption
  attr(d, "column_labels") <- column_labels
  attr(d, "align") <- align
  attr(d, "digits") <- digits
  attr(d, "type") <- type
  attr(d, "size") <- size
  d
}

## Mediana entre conjuntos de uma coluna de measure_quantiles(), por medida.
summarize_across_datasets <- function(quantiles, column, f = stats::median) {
  vapply(split(quantiles[[column]], quantiles$measure),
         function(v) as.numeric(f(v, na.rm = TRUE)), numeric(1))
}

table_summary <- function(sim, quantiles = measure_quantiles(sim)) {
  ids <- names(sort(summarize_across_datasets(quantiles, "median")))
  pick <- function(column, f = stats::median) {
    unname(summarize_across_datasets(quantiles, column, f)[ids])
  }
  d <- data.frame(
    measure = measure_name(ids),
    family = measure_family(ids),
    median = pick("median"),
    mean = pick("mean"),
    sd = pick("sd"),
    iqr = pick("iqr"),
    min = pick("min", min),
    max = pick("max", max),
    prop_above_0_5 = pick("prop_above_0_5"),
    stringsAsFactors = FALSE
  )
  described(d,
    caption = paste0("Comportamento das ", length(ids), " medidas. Cada coluna traz a ",
                     "mediana da estatística entre os ", length(datasets_in(sim)),
                     " conjuntos de dados, exceto mínimo e máximo, que são os extremos ",
                     "observados."),
    column_labels = c("Medida", "Família", "Mediana", "Média", "Desvio padrão", "IQR",
                      "Mínimo", "Máximo", "Acima de 0,5"),
    align = c("l", "l", rep("r", 7)), size = "\\footnotesize")
}

table_agreement <- function(sim, ag = agreement(sim)) {
  blocks <- split(ag, paste(ag$measure_a, ag$measure_b))
  d <- do.call(rbind, lapply(blocks, function(block) {
    middle <- function(column) stats::median(block[[column]], na.rm = TRUE)
    data.frame(pair = paste(measure_name(block$measure_a[1]),
                            measure_name(block$measure_b[1]), sep = " x "),
               pearson = middle("pearson"), spearman = middle("spearman"),
               kendall = middle("kendall"), mae = middle("mae"),
               wasserstein = middle("wasserstein"), top = middle("top"),
               stringsAsFactors = FALSE)
  }))
  d$difference <- d$spearman - d$pearson
  d <- d[order(-abs(d$difference)), , drop = FALSE]
  rownames(d) <- NULL

  described(d,
    caption = paste0("Concordância entre pares de medidas, mediana dos ",
                     length(datasets_in(sim)), " conjuntos de dados, ordenada pela ",
                     "diferença entre ranking e valor. Wasserstein é a distância entre ",
                     "as duas distribuições depois de normalizadas para o intervalo ",
                     "unitário; topo é a sobreposição entre os ", TOP_SIZE,
                     " pares mais similares; MAE é o erro absoluto médio par a par sobre ",
                     "as medidas normalizadas. Kendall é estimado sobre no máximo ",
                     KENDALL_LIMIT, " pares por conjunto."),
    column_labels = c("Par de medidas", "Pearson", "Spearman", "Kendall", "MAE",
                      "Wasserstein", "Topo", "Spearman menos Pearson"),
    align = c("l", rep("r", 7)), size = "\\scriptsize")
}

table_discrimination <- function(sim, disc = discrimination(sim)) {
  d <- do.call(rbind, lapply(split(disc, disc$measure), function(block) {
    middle <- function(column) stats::median(block[[column]], na.rm = TRUE)
    data.frame(measure = measure_name(block$measure[1]),
               sd = middle("sd"), iqr = middle("iqr"),
               prop_distinct = middle("prop_distinct"), entropy = middle("entropy"),
               stringsAsFactors = FALSE)
  }))
  d <- d[order(-d$entropy), , drop = FALSE]
  rownames(d) <- NULL

  described(d,
    caption = paste0("Poder de discriminação das medidas, mediana dos ",
                     length(datasets_in(sim)), " conjuntos de dados. A proporção de ",
                     "valores distintos e a entropia normalizada indicam o quanto a ",
                     "medida separa os pares em vez de concentrá-los numa mesma faixa."),
    column_labels = c("Medida", "Desvio padrão", "IQR", "Valores distintos",
                      "Entropia normalizada"),
    align = c("l", rep("r", 4)), size = "\\footnotesize")
}

table_clusters <- function(sim, clustering = cluster_measures(sim),
                           cut = REDUNDANCY_CUT) {
  groups <- redundant_groups(clustering, cut)
  sizes <- table(groups$group)
  groups$group_size <- as.integer(sizes[as.character(groups$group)])
  redundant <- groups[groups$group_size > 1, , drop = FALSE]

  d <- do.call(rbind, lapply(split(redundant, redundant$group), function(g) {
    block <- abs(clustering$rho[g$measure, g$measure, drop = FALSE])
    data.frame(group = g$group[1], size = nrow(g),
               mean_internal_rho = mean(block[upper.tri(block)]),
               measures = paste(g$measure, collapse = ", "),
               stringsAsFactors = FALSE)
  }))
  if (is.null(d)) {
    d <- data.frame(group = integer(0), size = integer(0),
                    mean_internal_rho = numeric(0), measures = character(0),
                    stringsAsFactors = FALSE)
  } else {
    d <- d[order(-d$size, d$group), , drop = FALSE]
  }
  rownames(d) <- NULL

  described(d,
    caption = paste0("Grupos de medidas mutuamente redundantes, obtidos por corte da ",
                     "árvore em ", formatC(cut, format = "f", digits = 2,
                                           decimal.mark = ","),
                     ", equivalente a correlação de Spearman em módulo de pelo menos ",
                     formatC(1 - cut, format = "f", digits = 2, decimal.mark = ","),
                     ", sobre a mediana das correlações calculadas dentro de cada ",
                     "conjunto de dados."),
    column_labels = c("Grupo", "Tamanho", "Correlação média interna", "Medidas"),
    align = c("r", "r", "r", "p{7cm}"), type = "quadro", size = "\\footnotesize")
}

table_feature_correlation <- function(sim, correlations = feature_correlation(sim)) {
  blocks <- split(correlations, paste(correlations$measure, correlations$feature))
  d <- do.call(rbind, lapply(blocks, function(block) {
    rho <- finite_values(block$rho)
    if (length(rho) == 0) return(NULL)
    data.frame(measure = measure_name(block$measure[1]),
               feature = unname(FEATURE_LABELS[block$feature[1]]),
               median = stats::median(rho), min = min(rho), max = max(rho),
               datasets = length(rho),
               same_sign = sum(sign(rho) == sign(stats::median(rho))),
               stringsAsFactors = FALSE)
  }))
  d <- d[order(-abs(d$median)), , drop = FALSE]
  rownames(d) <- NULL

  described(d,
    caption = paste0("Correlação de Spearman entre o valor de cada medida e as ",
                     "características do par de rótulos, calculada dentro de cada um dos ",
                     length(datasets_in(sim)), " conjuntos de dados. A coluna de mesmo ",
                     "sinal diz em quantos conjuntos a correlação aponta na mesma ",
                     "direção da mediana, e é o critério de consistência adotado."),
    column_labels = c("Medida", "Característica do par", "Mediana", "Mínimo", "Máximo",
                      "Conjuntos", "Mesmo sinal"),
    align = c("l", "l", rep("r", 5)), size = "\\scriptsize")
}

table_property_association <- function(sim, associations = property_association(sim),
                                       cut = 0.6) {
  d <- associations[is.finite(associations$rho) & abs(associations$rho) >= cut, ,
                    drop = FALSE]
  d <- d[order(-abs(d$rho)), , drop = FALSE]
  d$interval <- sprintf("[%s; %s]",
                        formatC(d$lower, format = "f", digits = 2, decimal.mark = ","),
                        formatC(d$upper, format = "f", digits = 2, decimal.mark = ","))
  out <- d[, c("measure_name", "family", "property_name", "n", "rho", "interval")]
  rownames(out) <- NULL

  described(out,
    caption = paste0("Associações entre propriedades dos conjuntos de dados e a mediana ",
                     "das medidas, com correlação de Spearman em módulo a partir de ",
                     formatC(cut, format = "f", digits = 1, decimal.mark = ","),
                     ", sobre ", length(datasets_in(sim)), " conjuntos. O intervalo vem ",
                     "de ", N_RESAMPLES, " reamostragens dos conjuntos e mostra a ",
                     "incerteza que essa amostra comporta. Não há teste de ",
                     "significância: com n = ", length(datasets_in(sim)),
                     " o resultado é descritivo."),
    column_labels = c("Medida", "Família", "Propriedade", "n", "Rho de Spearman",
                      "Intervalo de 95\\%"),
    align = c("l", "l", "l", "r", "r", "r"), size = "\\footnotesize")
}

## Os pares extremos de um conjunto, com a posição deles no ranking de cada medida.
## `columns` reduz a tabela impressa; o data frame completo sai no CSV.
table_top_pairs <- function(sim, reference = "jaccard", k = TOP_SIZE, largest = TRUE,
                            dataset = median_dataset(sim), columns = NULL) {
  raw <- top_pairs(sim, reference, k, largest, dataset)
  if (is.null(columns)) columns <- measure_columns(sim)
  n_pairs <- sum(sim$dataset == dataset)

  d <- data.frame(pair = paste(raw$label_i, raw$label_j, sep = " / "),
                  a = raw$a, d = raw$d, stringsAsFactors = FALSE)
  for (id in columns) d[[id]] <- raw[[id]]

  described(d,
    caption = paste0("Os ", k, if (largest) " pares mais similares" else
                     " pares menos similares", " do conjunto ", dataset,
                     ", ordenados por ", measure_name(reference), ". As colunas de ",
                     "medida trazem a posição do par no ranking daquela medida, de 1, o ",
                     "mais similar, a ", n_pairs, ". Quanto mais a posição muda de uma ",
                     "coluna para outra, mais as duas medidas discordam sobre o que ",
                     "conta como um par próximo."),
    column_labels = c("Par de rótulos", "a", "d", measure_name(columns)),
    align = c("l", rep("r", 2 + length(columns))), digits = 0, size = "\\scriptsize")
}

## A divergência entre duas medidas por faixa de uma característica do par, com a
## dispersão entre conjuntos de dados. É a versão numérica de plot_divergence().
table_divergence <- function(sim, x, y, feature = "local_sparsity",
                             bands = equal_bands(),
                             summary = NULL) {
  if (is.null(summary)) summary <- divergence_by_band(sim, x, y, feature, bands)
  blocks <- split(summary, summary$center)

  d <- do.call(rbind, lapply(blocks, function(block) {
    data.frame(band = block$band[1],
               median = stats::median(block$median, na.rm = TRUE),
               min = min(block$median, na.rm = TRUE),
               max = max(block$median, na.rm = TRUE),
               datasets = nrow(block),
               pairs = sum(block$n),
               stringsAsFactors = FALSE)
  }))
  d <- d[order(as.numeric(names(blocks))), , drop = FALSE]
  rownames(d) <- NULL

  label <- unname(FEATURE_LABELS[feature])
  if (is.na(label)) label <- feature

  described(d,
    caption = paste0("Divergência entre ", measure_name(x), " e ", measure_name(y),
                     ", em módulo, por faixa de ", tolower(label), ". Cada conjunto de ",
                     "dados contribui com a mediana dos seus pares dentro da faixa, e a ",
                     "coluna central é a mediana desses valores nos conjuntos. Mínimo e ",
                     "máximo são os conjuntos extremos, e mostram se o padrão se repete."),
    column_labels = c(label, "Divergência mediana", "Mínimo", "Máximo", "Conjuntos",
                      "Pares"),
    align = c("l", "r", "r", "r", "r", "r"), size = "\\footnotesize")
}

## Os cenários nomeados de src/synthetic.R, com o valor de cada medida. `columns` reduz
## a tabela impressa; o data frame completo sai no CSV.
table_scenarios <- function(sim, columns = measure_columns(sim)) {
  if (!"scenario" %in% names(sim)) {
    stop("A tabela precisa da coluna scenario, vinda de scenario_grid()")
  }
  d <- data.frame(scenario = sim$scenario,
                  a = round(sim$a), b = round(sim$b),
                  c = round(sim$c), d = round(sim$d),
                  stringsAsFactors = FALSE)
  for (id in columns) d[[id]] <- sim[[id]]
  rownames(d) <- NULL

  described(d,
    caption = paste0("Valor de cada medida em ", nrow(d), " cenários construídos com ",
                     "n = ", sim$n[1], ". As frequências marginais e a força da ",
                     "associação são fixadas de antemão, então a contingência é exata e ",
                     "o valor obtido é propriedade da fórmula."),
    column_labels = c("Cenário", "a", "b", "c", "d", measure_name(columns)),
    align = c("l", rep("r", 4 + length(columns))), size = "\\scriptsize")
}
