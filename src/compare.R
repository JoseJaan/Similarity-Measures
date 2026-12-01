## Verbos de comparação sobre uma tabela de similaridades.
##
## Cada função recebe o resultado de `similarities()` e devolve um data frame ou uma
## matriz. Nenhuma desenha nem grava nada. As figuras de src/plots.R e as tabelas de
## src/reports.R são construídas em cima destas.
##
## O conjunto de dados é sempre a unidade de replicação: a estatística é calculada
## dentro de cada conjunto e só depois resumida. Empilhar os pares de todos os conjuntos
## numa matriz só mistura a variação entre conjuntos com a variação entre medidas e
## infla a correlação. Nos dados deste trabalho, Jaccard e Simpson passam de 0,917 na
## mediana por conjunto para 0,998 no empilhado, o que colocaria quase todas as medidas
## num único grupo redundante.

REDUNDANCY_CUT <- 0.01

## Quartis de cada medida, dentro de cada conjunto de dados.
measure_quantiles <- function(sim) {
  by_dataset(sim, function(block) {
    do.call(rbind, lapply(measure_columns(block), function(id) {
      v <- finite_values(block[[id]])
      if (length(v) == 0) return(NULL)
      q <- stats::quantile(v, c(0, 0.25, 0.5, 0.75, 1), names = FALSE)
      data.frame(measure = id, measure_name = measure_name(id),
                 family = measure_family(id),
                 min = q[1], q1 = q[2], median = q[3], q3 = q[4], max = q[5],
                 mean = mean(v), sd = stats::sd(v), iqr = q[4] - q[2],
                 prop_above_0_5 = mean(v > 0.5),
                 n_pairs = nrow(block), n_non_finite = nrow(block) - length(v),
                 stringsAsFactors = FALSE)
    }))
  })
}

## Uma linha por par de medidas e conjunto de dados, com as formas de concordância de
## src/statistics.R: correlação de valor, correlação de ranking e sobreposição do topo.
agreement <- function(sim) {
  by_dataset(sim, function(block) agreement_between_measures(value_matrix(block)))
}

## A mesma concordância, só nos pares que coocorrem. Os pares com a = 0 empatam no
## mínimo de várias medidas, e esse bloco de empates sustenta parte da correlação de ordem.
agreement_cooccurring <- function(sim) {
  agreement(sim[sim$a > 0, , drop = FALSE])
}

## Uma linha por medida e conjunto, com o quanto a medida separa os pares entre si.
discrimination <- function(sim) {
  by_dataset(sim, function(block) discriminative_power(value_matrix(block)))
}

## Matriz quadrada medida x medida, resumindo os conjuntos pela mediana.
agreement_matrix <- function(sim, column = "spearman", ag = agreement(sim)) {
  measures <- measure_columns(sim)
  labels <- measure_name(measures)
  M <- matrix(NA_real_, length(measures), length(measures),
              dimnames = list(labels, labels))
  aggregated <- stats::aggregate(ag[[column]],
                                 by = list(a = ag$measure_a, b = ag$measure_b),
                                 FUN = stats::median, na.rm = TRUE)
  ia <- match(aggregated$a, measures)
  ib <- match(aggregated$b, measures)
  M[cbind(ia, ib)] <- aggregated$x
  M[cbind(ib, ia)] <- aggregated$x
  diag(M) <- 1
  M
}

## Descarta as medidas cuja correlação com todas as demais é indefinida. A comparação
## ignora a diagonal da própria coluna, não a primeira posição do vetor.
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

## Agrupamento de medidas redundantes, seguindo CHA (2007): correlação de Spearman,
## distância 1 menos o módulo da correlação e ligação média.
cluster_measures <- function(sim, rho = NULL) {
  if (is.null(rho)) rho <- agreement_matrix(sim, "spearman")
  rho <- without_missing_correlations(rho)
  list(rho = rho, tree = stats::hclust(stats::as.dist(1 - abs(rho)), method = "average"))
}

redundant_groups <- function(clustering, cut = REDUNDANCY_CUT) {
  group <- stats::cutree(clustering$tree, h = cut)
  data.frame(measure = names(group), group = as.integer(group),
             stringsAsFactors = FALSE)
}

## Correlação de Spearman entre o valor de cada medida e cada característica do par,
## dentro de cada conjunto de dados.
feature_correlation <- function(sim, features = names(FEATURE_LABELS)) {
  features <- intersect(features, names(sim))
  by_dataset(sim, function(block) {
    do.call(rbind, lapply(measure_columns(block), function(id) {
      value <- block[[id]]
      do.call(rbind, lapply(features, function(feature) {
        data.frame(measure = id, feature = feature,
                   rho = paired_spearman(value, block[[feature]]),
                   n = sum(is.finite(value) & is.finite(block[[feature]])),
                   stringsAsFactors = FALSE)
      }))
    }))
  })
}

## Faixas iguais no intervalo observado da característica.
equal_bands <- function(bins = 12, limits = c(0, 1)) {
  function(v) cut(v, breaks = seq(limits[1], limits[2], length.out = bins + 1),
                  include.lowest = TRUE)
}

## Ponto médio de uma faixa produzida por cut(), lido do próprio rótulo "(x,y]". Devolve
## NA quando a faixa não é numérica, como nos tercis, e é assim que as figuras decidem
## entre eixo contínuo e eixo categórico.
band_center <- function(band) {
  limits <- function(k) {
    suppressWarnings(as.numeric(sub("^[\\[(]([^,]+),([^]]+)\\]$", paste0("\\", k),
                                    as.character(band))))
  }
  (limits(1) + limits(2)) / 2
}

## Tercis calculados dentro de cada conjunto: raro é relativo ao próprio conjunto,
## porque a frequência típica de um rótulo muda muito de um conjunto para outro.
TERCILE_LABELS <- c("Raros", "Intermediários", "Frequentes")

tercile_bands <- function(labels = TERCILE_LABELS) {
  function(v) {
    cuts <- unique(stats::quantile(v, c(0, 1/3, 2/3, 1), na.rm = TRUE))
    if (length(cuts) < 4) {
      return(factor(rep(labels[2], length(v)), levels = labels))
    }
    cut(v, breaks = cuts, labels = labels, include.lowest = TRUE)
  }
}

## Divergência entre duas medidas sobre os mesmos pares, por faixa de uma característica.
##
## É a pergunta "onde exatamente as duas discordam" respondida como função de um termo da
## contingência, e não como um número único. Com `local_sparsity` mede o quanto a
## discordância entre as duas medidas é atribuível à ausência conjunta.
##
## A diferença é tomada em módulo e sobre os valores como são, sem normalizar: as duas
## medidas comparadas precisam estar na mesma escala para o número significar algo, o que
## vale para as medidas em [0, 1] deste registro.
divergence_by_band <- function(sim, x, y, feature = "local_sparsity",
                               bands = equal_bands()) {
  by_dataset(sim, function(block) {
    group <- bands(block[[feature]])
    difference <- abs(block[[x]] - block[[y]])
    do.call(rbind, lapply(levels(group), function(level) {
      v <- finite_values(difference[which(group == level)])
      if (length(v) == 0) return(NULL)
      q <- stats::quantile(v, c(0.25, 0.5, 0.75), names = FALSE)
      data.frame(band = level, center = band_center(level),
                 q1 = q[1], median = q[2], q3 = q[3], mean = mean(v), n = length(v),
                 stringsAsFactors = FALSE)
    }))
  })
}

## Quartis de cada medida por faixa de uma característica do par, conjunto a conjunto.
band_summary <- function(sim, feature, bands = equal_bands()) {
  by_dataset(sim, function(block) {
    group <- bands(block[[feature]])
    do.call(rbind, lapply(measure_columns(block), function(id) {
      value <- block[[id]]
      do.call(rbind, lapply(levels(group), function(level) {
        v <- finite_values(value[which(group == level)])
        if (length(v) == 0) return(NULL)
        q <- stats::quantile(v, c(0.25, 0.5, 0.75), names = FALSE)
        data.frame(measure = id, band = level, q1 = q[1], median = q[2], q3 = q[3],
                   n = length(v), stringsAsFactors = FALSE)
      }))
    }))
  })
}

## Posição, no ranking de cada medida, dos pares que outra medida coloca no topo.
ranking_position <- function(sim, k = TOP_SIZE) {
  by_dataset(sim, function(block) relative_top_position(value_matrix(block), k))
}

## Os k pares mais, ou menos, similares segundo uma medida, com a posição desses mesmos
## pares no ranking das demais.
top_pairs <- function(sim, reference, k = TOP_SIZE, largest = TRUE, dataset = NULL) {
  if (is.null(dataset)) dataset <- datasets_in(sim)[1]
  block <- sim[sim$dataset == dataset, , drop = FALSE]
  pair_ranking(block, measure_columns(block), reference, k, largest)
}

## Conjunto de número mediano de rótulos, para as tabelas de exemplo não caírem nem no
## menor nem no maior.
median_dataset <- function(sim) {
  datasets <- datasets_in(sim)
  if (length(datasets) < 2) return(datasets[1])
  labels <- vapply(datasets, function(name) {
    block <- sim[sim$dataset == name, , drop = FALSE]
    max(c(block$i, block$j))
  }, numeric(1))
  datasets[which.min(abs(labels - stats::median(labels)))]
}

## Deslocamento de posição de cada par entre duas medidas.
##
## Responde à pergunta de instrucao.txt sobre um par que aparece no topo de uma medida e
## não no de outra: aqui o deslocamento é o próprio dado, e a pergunta vira o que explica
## o deslocamento. Devolve uma linha por par, com a posição relativa em cada uma das duas
## medidas, a diferença com sinal e as características do par que podem explicá-la.
##
## A posição é relativa, em [0, 1], porque conjuntos com números de rótulos diferentes têm
## números de pares muito diferentes e as posições absolutas não seriam comparáveis.
rank_displacement <- function(sim, reference, target,
                              features = c("p_min", "p_max", "imbalance", "support",
                                           "local_sparsity")) {
  features <- intersect(features, names(sim))
  by_dataset(sim, function(block) {
    ok <- is.finite(block[[reference]]) & is.finite(block[[target]])
    if (sum(ok) < 3) return(NULL)
    rows <- block[ok, , drop = FALSE]
    scale <- function(v) (rank(-v) - 1) / (length(v) - 1)
    from <- scale(rows[[reference]])
    to <- scale(rows[[target]])
    data.frame(reference = reference, target = target,
               i = rows$i, j = rows$j,
               position_reference = from, position_target = to,
               displacement = to - from,
               rows[, features, drop = FALSE],
               stringsAsFactors = FALSE)
  })
}

## O que explica o deslocamento: correlação de Spearman entre o deslocamento e cada
## característica do par, conjunto a conjunto. Uma linha por conjunto, característica e
## par de medidas.
displacement_drivers <- function(displacement,
                                 features = c("p_min", "p_max", "imbalance", "support",
                                              "local_sparsity")) {
  features <- intersect(features, names(displacement))
  by_dataset(displacement, function(block) {
    do.call(rbind, lapply(features, function(feature) {
      data.frame(reference = block$reference[1], target = block$target[1],
                 feature = feature,
                 rho = paired_spearman(block$displacement, block[[feature]]),
                 median_abs = stats::median(abs(block$displacement)),
                 n = nrow(block), stringsAsFactors = FALSE)
    }))
  })
}

## Composição do topo de cada medida por tercil de frequência do rótulo mais raro do par.
##
## Se uma medida põe no topo quase só pares de rótulos frequentes, ela está respondendo à
## frequência. A comparação é com a composição do conjunto inteiro, que é a referência de
## um topo sem viés.
top_composition <- function(sim, k = TOP_SIZE, feature = "p_min",
                            bands = tercile_bands()) {
  by_dataset(sim, function(block) {
    group <- bands(block[[feature]])
    reference <- prop.table(table(group))
    do.call(rbind, lapply(measure_columns(block), function(id) {
      value <- block[[id]]
      ok <- which(is.finite(value))
      if (length(ok) < k) return(NULL)
      top <- ok[utils::head(order(value[ok], decreasing = TRUE), k)]
      counts <- table(factor(group[top], levels = levels(group)))
      data.frame(measure = id, band = levels(group),
                 share = as.numeric(counts) / k,
                 share_all = as.numeric(reference),
                 k = k, stringsAsFactors = FALSE)
    }))
  })
}

## Células cruzadas de frequência: tercil do rótulo mais raro por tercil do mais
## frequente, que separa raro com raro, raro com frequente e frequente com frequente.
##
## Os tercis são calculados dentro de cada conjunto, porque a frequência típica de um
## rótulo muda muito de um conjunto para outro e "raro" só faz sentido em relação ao
## próprio conjunto.
frequency_cells <- function(sim, measures = measure_columns(sim),
                            bands = tercile_bands()) {
  by_dataset(sim, function(block) {
    low <- bands(block$p_min)
    high <- bands(block$p_max)
    cell <- factor(paste(low, high, sep = " / "),
                   levels = as.vector(t(outer(levels(low), levels(high),
                                              paste, sep = " / "))))
    do.call(rbind, lapply(measures, function(id) {
      value <- block[[id]]
      do.call(rbind, lapply(levels(cell), function(level) {
        v <- finite_values(value[which(cell == level)])
        if (length(v) == 0) return(NULL)
        data.frame(measure = id, cell = level,
                   low = sub(" / .*$", "", level), high = sub("^.* / ", "", level),
                   median = stats::median(v), mean = mean(v), n = length(v),
                   stringsAsFactors = FALSE)
      }))
    }))
  })
}

## Resposta de cada medida à inflação de ausência conjunta, sobre a tabela produzida por
## `pad_contingency()` e passada por `similarities()`.
##
## Duas formas de robustez, medidas separadamente porque não são a mesma coisa:
##   `drift`      quanto o valor mediano se afasta do valor sem inflação
##   `spearman`   quanto a ordenação dos pares sobrevive à inflação
## Uma medida pode ter deriva grande e ordenação intacta, e nesse caso continua servindo
## para ranquear pares embora o número em si não seja comparável entre conjuntos.
sparsity_robustness <- function(sim, measures = measure_columns(sim)) {
  by_dataset(sim, function(block) {
    levels_ <- sort(unique(block$added))
    baseline <- block[block$added == levels_[1], , drop = FALSE]
    do.call(rbind, lapply(measures, function(id) {
      reference <- baseline[[id]]
      start <- stats::median(finite_values(reference))
      do.call(rbind, lapply(levels_, function(m) {
        rows <- block[block$added == m, , drop = FALSE]
        value <- rows[[id]]
        data.frame(measure = id, added = m,
                   padding = rows$padding[1],
                   median = stats::median(finite_values(value)),
                   drift = stats::median(finite_values(value)) - start,
                   spearman = paired_spearman(value, reference),
                   n_pairs = sum(is.finite(value)),
                   stringsAsFactors = FALSE)
      }))
    }))
  })
}

## Fração de pares que a medida coloca a menos de `tolerance` do seu próprio máximo no
## conjunto. É o colapso: quanto maior, menos a medida distingue os pares entre si.
value_collapse <- function(sim, measures = measure_columns(sim), tolerance = 0.01) {
  by_dataset(sim, function(block) {
    do.call(rbind, lapply(measures, function(id) {
      v <- finite_values(block[[id]])
      if (length(v) == 0) return(NULL)
      data.frame(measure = id,
                 near_max = mean(v > max(v) - tolerance),
                 near_min = mean(v < min(v) + tolerance),
                 span = max(v) - min(v),
                 n_pairs = length(v), stringsAsFactors = FALSE)
    }))
  })
}

## ---------------------------------------------------------------------------------
## Propriedades globais do conjunto de dados
##
## Aqui há uma observação por conjunto. Com amostra desse tamanho não há teste de
## hipótese honesto: o que se reporta é a magnitude da associação, o intervalo por
## reamostragem e se o sinal se repete. A inferência sobre o efeito das características
## dos dados fica no nível do par, com feature_correlation(), e no experimento
## controlado de src/synthetic.R.
## ---------------------------------------------------------------------------------

N_RESAMPLES <- 2000
RESAMPLE_SEED <- 20260830
MIN_DATASETS_PROPERTIES <- 4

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

## Junta a mediana de cada medida por conjunto às propriedades daquele conjunto.
measures_with_properties <- function(sim) {
  quantiles <- measure_quantiles(sim)
  merge(quantiles, properties_table(datasets_in(sim)), by = "dataset")
}

property_association <- function(sim, properties = names(PROPERTY_LABELS)) {
  d <- measures_with_properties(sim)
  properties <- intersect(properties, names(d))
  properties <- properties[vapply(properties, function(column) {
    length(unique(finite_values(d[[column]]))) > 2
  }, logical(1))]

  do.call(rbind, lapply(unique(d$measure), function(id) {
    block <- d[d$measure == id, , drop = FALSE]
    do.call(rbind, lapply(properties, function(prop) {
      span <- spearman_interval(block[[prop]], block$median)
      data.frame(measure = id, measure_name = measure_name(id),
                 family = measure_family(id),
                 property = prop, property_name = unname(PROPERTY_LABELS[[prop]]),
                 n = nrow(block), rho = span[1], lower = span[2], upper = span[3],
                 stringsAsFactors = FALSE)
    }))
  }))
}

## ---------------------------------------------------------------------------------
## Questões exploratórias do TCC
##
## Cada verbo abaixo serve a uma das questões QP1 a QP7 de experiments/07-tcc.R. Como os
## demais, calcula dentro de cada conjunto e devolve um data frame.
## ---------------------------------------------------------------------------------

## Medidas que não dependem de d: só a, b e c entram na fórmula.
IGNORES_D <- c("jaccard", "dice", "sokal_sneath_1", "ochiai", "simpson", "kulczynski2")

## Medidas com valores em [-1, 1], que precisam ser levadas a [0, 1] antes de virar
## dissimilaridade.
SIGNED_MEASURES <- c("phi", "yule_q", "hamann")

## Correlação desprezível segundo SCHOBER, BOER e SCHWARTE (2018), usada como limiar de Phi.
WEAK_ASSOCIATION <- 0.1

## Corte da árvore de medidas para os grupos aproximados: correlação de Spearman em
## módulo de pelo menos 0,7.
STRONG_CORRELATION_CUT <- 0.3

## Linhas de `agreement()` de um par de medidas, em qualquer ordem.
agreement_of <- function(ag, x, y) {
  ag[(ag$measure_a == x & ag$measure_b == y) | (ag$measure_a == y & ag$measure_b == x), ,
     drop = FALSE]
}

## QP2. Concordância das medidas entre si dentro de cada conjunto, pelo W de Kendall com
## as medidas como avaliadores e os pares de rótulos como objetos.
measure_concordance <- function(sim, measures = measure_columns(sim)) {
  by_dataset(sim, function(block) {
    w <- kendall_w(value_matrix(block, measures))
    data.frame(w = w[["w"]], chi2 = w[["chi2"]], p = w[["p"]], n_pairs = w[["n"]],
               n_measures = length(measures), stringsAsFactors = FALSE)
  })
}

## QP2. Consistência entre conjuntos: os conjuntos ordenam os pares de medidas da mesma
## forma quanto à concordância? W de Kendall com os conjuntos como avaliadores.
agreement_consistency <- function(ag, column = "spearman") {
  key <- paste(ag$measure_a, ag$measure_b, sep = " x ")
  M <- tapply(ag[[column]], list(key, ag$dataset), function(v) v[1])
  w <- kendall_w(M)
  data.frame(statistic = column, w = w[["w"]], chi2 = w[["chi2"]], p = w[["p"]],
             n_measure_pairs = w[["n"]], n_datasets = ncol(M), stringsAsFactors = FALSE)
}

## QP3. Efeito de d: a concordância de Jaccard com uma medida que usa d contra a
## concordância com outra que também ignora d, conjunto a conjunto.
d_effect <- function(ag, reference = "jaccard", with_d = "sokal_michener",
                     without_d = "ochiai") {
  a <- agreement_of(ag, reference, with_d)
  b <- agreement_of(ag, reference, without_d)
  d <- merge(a[, c("dataset", "spearman", "top")], b[, c("dataset", "spearman", "top")],
             by = "dataset", suffixes = c("_with_d", "_without_d"))
  d$reference <- reference
  d$with_d <- with_d
  d$without_d <- without_d
  d
}

## QP3. Correlação em módulo, mediana dentro do grupo que ignora d, dentro do grupo que
## usa d e entre os dois.
d_groups <- function(ag) {
  ignores_a <- ag$measure_a %in% IGNORES_D
  ignores_b <- ag$measure_b %in% IGNORES_D
  relation <- ifelse(ignores_a & ignores_b, "Ambas ignoram d",
                     ifelse(!ignores_a & !ignores_b, "Ambas usam d", "Entre grupos"))
  stats::aggregate(data.frame(spearman = abs(ag$spearman), top = ag$top),
                   by = list(dataset = ag$dataset, relation = relation),
                   FUN = stats::median, na.rm = TRUE)
}

## QP5. Coocorrência alta sem dependência e dependência alta sem coocorrência. Entre os k
## pares de maior `cooccurrence`, a fração com dependência fraca e a fração com dependência
## negativa; entre os k de maior `dependence`, a fração que fica fora dos k de maior
## `cooccurrence`. O mesmo k da sobreposição do topo em `agreement()`.
cooccurrence_dependence <- function(sim, cooccurrence = "jaccard", dependence = "phi",
                                    k = TOP_SIZE, weak = WEAK_ASSOCIATION) {
  by_dataset(sim, function(block) {
    x <- block[[cooccurrence]]
    y <- block[[dependence]]
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]
    y <- y[ok]
    top_x <- utils::head(order(x, decreasing = TRUE), k)
    top_y <- utils::head(order(y, decreasing = TRUE), k)
    data.frame(cooccurrence = cooccurrence, dependence = dependence,
               n_top_cooccurrence = length(top_x),
               weak_dependence = mean(abs(y[top_x]) < weak),
               negative_dependence = mean(y[top_x] < 0),
               n_top_dependence = length(top_y),
               outside_cooccurrence = mean(!top_y %in% top_x),
               spearman = paired_spearman(x, y), stringsAsFactors = FALSE)
  })
}

## QP1. Valores indefinidos por medida: onde a fórmula divide zero por zero.
undefined_values <- function(sim, measures = measure_columns(sim)) {
  by_dataset(sim, function(block) {
    do.call(rbind, lapply(measures, function(id) {
      v <- block[[id]]
      data.frame(measure = id, n_undefined = sum(!is.finite(v)),
                 share_undefined = mean(!is.finite(v)), n_pairs = length(v),
                 stringsAsFactors = FALSE)
    }))
  })
}

## QP4. Sokal-Michener ordena por raridade. Como SM = 1 - (b + c)/n e
## b + c = (a + b) + (a + c) - 2a, com a = 0 o valor depende só da soma das marginais.
rarity_order <- function(sim, measure = "sokal_michener") {
  by_dataset(sim, function(block) {
    rarity <- -(block$p_i + block$p_j)
    never <- block$a == 0
    v <- block[[measure]]
    data.frame(measure = measure,
               rho_all = paired_spearman(v, rarity),
               rho_cooccurring = paired_spearman(v[!never], rarity[!never]),
               rho_never = paired_spearman(v[never], rarity[never]),
               share_never = mean(never), stringsAsFactors = FALSE)
  })
}

## QP6. Teto de Russell-Rao: a/n nunca passa de min(p_i, p_j).
frequency_ceiling <- function(sim, measure = "russel_rao") {
  by_dataset(sim, function(block) {
    v <- block[[measure]]
    at_ceiling <- block$a > 0 & block$a == pmin(block$a + block$b, block$a + block$c)
    data.frame(measure = measure,
               rho_p_min = paired_spearman(v, block$p_min),
               ceiling_used = stats::median(v[block$a > 0] / block$p_min[block$a > 0]),
               above_ceiling = sum(v > block$p_min + 1e-12, na.rm = TRUE),
               share_at_ceiling = mean(at_ceiling),
               share_never = mean(block$a == 0), stringsAsFactors = FALSE)
  })
}

## QP5. NMI não distingue o sinal da associação: fração dos k pares de maior NMI em que
## Phi é negativo, isto é, em que os rótulos se evitam.
sign_blindness <- function(sim, information = "nmi", signed = "phi", k = TOP_SIZE) {
  by_dataset(sim, function(block) {
    x <- block[[information]]
    y <- block[[signed]]
    ok <- which(is.finite(x) & is.finite(y))
    top <- ok[utils::head(order(x[ok], decreasing = TRUE), k)]
    data.frame(information = information, signed = signed, k = length(top),
               negative_in_top = mean(y[top] < 0),
               never_in_top = mean(block$a[top] == 0),
               share_negative = mean(y[ok] < 0),
               rho_signed = paired_spearman(x, y),
               rho_absolute = paired_spearman(x, abs(y)), stringsAsFactors = FALSE)
  })
}

## QP4. Saturação de Yule Q: com a = 0 e b, c, d > 0 o valor é -1, qualquer que seja o
## resto da tabela; com bc = 0 e ad > 0, é 1.
saturation <- function(sim, measure = "yule_q") {
  by_dataset(sim, function(block) {
    v <- block[[measure]]
    finite <- is.finite(v)
    data.frame(measure = measure,
               share_never = mean(block$a == 0),
               share_minus_one = mean(finite & abs(v + 1) < 1e-12),
               share_plus_one = mean(finite & abs(v - 1) < 1e-12),
               share_undefined = mean(!finite),
               prop_distinct = length(unique(v[finite])) / max(1, sum(finite)),
               stringsAsFactors = FALSE)
  })
}

## QP1. Faixas de interpretação relativas à independência. Para cada medida, o valor
## esperado se os rótulos fossem independentes, com as marginais que têm, e os quantis do
## valor observado. Um mesmo número cai em faixas diferentes conforme a medida.
interpretation_bands <- function(sim, measures = measure_columns(sim)) {
  paired <- with_independence(sim, measures)
  by_dataset(paired, function(block) {
    do.call(rbind, lapply(measures, function(id) {
      rows <- block[block$measure == id, , drop = FALSE]
      v <- finite_values(rows$observed)
      if (length(v) == 0) return(NULL)
      q <- stats::quantile(v, c(0.5, 0.75, 0.9, 0.99), names = FALSE)
      ok <- is.finite(rows$observed) & is.finite(rows$expected)
      data.frame(measure = id,
                 expected = stats::median(finite_values(rows$expected)),
                 p50 = q[1], p75 = q[2], p90 = q[3], p99 = q[4],
                 above_expected = mean(rows$observed[ok] > rows$expected[ok]),
                 stringsAsFactors = FALSE)
    }))
  })
}

## QP7. Em cada conjunto, o par com o maior deslocamento de posição entre duas medidas,
## com sua tabela de contingência e sua posição relativa em todas as medidas (0 é o topo).
example_pairs <- function(sim, reference = "jaccard", target = "sokal_michener") {
  measures <- measure_columns(sim)
  by_dataset(sim, function(block) {
    displacement <- rank_displacement(block, reference, target)
    if (is.null(displacement)) return(NULL)
    chosen <- displacement[which.max(abs(displacement$displacement)), , drop = FALSE]
    row <- which(block$i == chosen$i & block$j == chosen$j)
    positions <- vapply(measures, function(id) {
      v <- block[[id]]
      if (!is.finite(v[row])) return(NA_real_)
      (rank(-v, na.last = "keep", ties.method = "average")[row] - 1) /
        (sum(is.finite(v)) - 1)
    }, numeric(1))
    cbind(data.frame(label_i = block$label_i[row], label_j = block$label_j[row],
                     a = block$a[row], b = block$b[row], c = block$c[row],
                     d = block$d[row], stringsAsFactors = FALSE),
          as.data.frame(as.list(positions)))
  })
}

## QP2. Grupos de medidas em cada conjunto separadamente, pelo mesmo critério de
## cluster_measures(), e a estabilidade desses grupos entre conjuntos pelo ARI.
measure_partitions <- function(sim, cut = STRONG_CORRELATION_CUT) {
  by_dataset(sim, function(block) {
    rho <- without_missing_correlations(correlation(value_matrix(block), "spearman"))
    tree <- stats::hclust(stats::as.dist(1 - abs(rho)), method = "average")
    group <- stats::cutree(tree, h = cut)
    data.frame(measure = names(group), group = as.integer(group),
               stringsAsFactors = FALSE)
  })
}

## ARI entre as partições de cada par de unidades (conjuntos, ou medidas), sobre os
## itens que as duas têm em comum.
partition_agreement <- function(partitions, unit, item) {
  units <- unique(partitions[[unit]])
  if (length(units) < 2) return(NULL)
  combos <- utils::combn(units, 2)
  do.call(rbind, lapply(seq_len(ncol(combos)), function(k) {
    x <- partitions[partitions[[unit]] == combos[1, k], , drop = FALSE]
    y <- partitions[partitions[[unit]] == combos[2, k], , drop = FALSE]
    shared <- intersect(x[[item]], y[[item]])
    data.frame(unit_a = combos[1, k], unit_b = combos[2, k],
               ari = adjusted_rand_index(x$group[match(shared, x[[item]])],
                                         y$group[match(shared, y[[item]])]),
               stringsAsFactors = FALSE)
  }))
}

## QP7. Vizinho mais próximo de cada rótulo segundo cada medida, sem parâmetro a escolher.
## O vizinho é o conjunto dos rótulos de maior similaridade, para não decidir empates
## arbitrariamente; pares de valor indefinido ficam de fora.
nearest_neighbors <- function(block, id, q) {
  v <- block[[id]]
  ok <- is.finite(v)
  S <- matrix(NA_real_, q, q)
  S[cbind(block$i[ok], block$j[ok])] <- v[ok]
  S[cbind(block$j[ok], block$i[ok])] <- v[ok]
  lapply(seq_len(q), function(label) {
    row <- S[label, ]
    if (all(is.na(row))) return(integer(0))
    which(row == max(row, na.rm = TRUE))
  })
}

## Para cada par de medidas, a sobreposição de Jaccard entre os vizinhos de cada rótulo,
## média sobre os rótulos, e a fração de rótulos com exatamente os mesmos vizinhos.
neighbor_agreement <- function(sim, measures = measure_columns(sim)) {
  by_dataset(sim, function(block) {
    q <- max(c(block$i, block$j))
    neighbors <- lapply(stats::setNames(measures, measures), nearest_neighbors,
                        block = block, q = q)
    combos <- utils::combn(measures, 2)
    do.call(rbind, lapply(seq_len(ncol(combos)), function(k) {
      overlap <- mapply(function(x, y) {
        if (length(x) == 0 || length(y) == 0) return(NA_real_)
        length(intersect(x, y)) / length(union(x, y))
      }, neighbors[[combos[1, k]]], neighbors[[combos[2, k]]])
      data.frame(measure_a = combos[1, k], measure_b = combos[2, k],
                 overlap = mean(overlap, na.rm = TRUE),
                 same = mean(overlap == 1, na.rm = TRUE),
                 stringsAsFactors = FALSE)
    }))
  })
}

## Quantos rótulos têm mais de um vizinho empatado, ou nenhum, segundo cada medida.
neighbor_ties <- function(sim, measures = measure_columns(sim)) {
  by_dataset(sim, function(block) {
    q <- max(c(block$i, block$j))
    do.call(rbind, lapply(measures, function(id) {
      size <- lengths(nearest_neighbors(block, id, q))
      data.frame(measure = id, labels = q, tied = sum(size > 1), empty = sum(size == 0),
                 stringsAsFactors = FALSE)
    }))
  })
}

## QP6. Estabilidade amostral: reamostra as instâncias com reposição, recalcula a
## contingência e compara cada medida com o valor original, em todos os pares e por
## tercil de frequência do rótulo mais raro. A leitura é do CSV completo do conjunto.
bootstrap_pairs <- function(X, dataset) {
  a <- crossprod(X)
  positives <- diag(a)
  idx <- which(upper.tri(a), arr.ind = TRUE, useNames = FALSE)
  ab <- positives[idx[, 1]]
  ac <- positives[idx[, 2]]
  aa <- a[idx]
  data.frame(dataset = dataset, i = idx[, 1], j = idx[, 2], a = aa, b = ab - aa,
             c = ac - aa, d = nrow(X) - ab - ac + aa, n = nrow(X))
}

bootstrap_stability <- function(dataset, measures, replicates = 100,
                                seed = RESAMPLE_SEED, k = TOP_SIZE) {
  M <- label_matrix(dataset)
  original <- similarities(bootstrap_pairs(M, dataset), as.list(measures))
  stratum <- as.character(tercile_bands()(original$p_min))
  strata <- c("Todos", TERCILE_LABELS)

  set.seed(seed)
  do.call(rbind, lapply(seq_len(replicates), function(r) {
    X <- M[sample.int(nrow(M), replace = TRUE), , drop = FALSE]
    resampled <- similarities(bootstrap_pairs(X, dataset), as.list(measures))
    do.call(rbind, lapply(measures, function(id) {
      x <- original[[id]]
      y <- resampled[[id]]
      spearman <- vapply(strata, function(s) {
        keep <- if (s == "Todos") rep(TRUE, length(x)) else stratum %in% s
        paired_spearman(x[keep], y[keep])
      }, numeric(1))
      data.frame(dataset = dataset, replicate = r, measure = id, stratum = strata,
                 spearman = unname(spearman),
                 top = c(top_overlap(x, y, k), rep(NA_real_, length(TERCILE_LABELS))),
                 stringsAsFactors = FALSE)
    }))
  }))
}
