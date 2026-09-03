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
