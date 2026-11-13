## Estatísticas de comparação entre medidas, compartilhadas pelos eixos de análise.
##
## A distinção central do trabalho é entre concordância de valor e concordância de
## ranking: duas medidas podem produzir números muito diferentes e a mesma ordenação dos
## pares, ou números parecidos e ordenações distintas.

## Kendall exige comparar todos os pares de observações, o que é inviável nos conjuntos
## maiores. Acima deste limite o coeficiente é estimado sobre uma amostra aleatória de
## pares de rótulos, com semente fixa para a execução ser reproduzível.
KENDALL_LIMIT <- 5000
SAMPLE_SEED <- 20260830

## Quantos pares entram no conjunto do topo e da base ao comparar rankings.
TOP_SIZE <- 20

sample_rows <- function(M, limit = KENDALL_LIMIT) {
  if (nrow(M) <= limit) return(M)
  set.seed(SAMPLE_SEED)
  M[sort(sample.int(nrow(M), limit)), , drop = FALSE]
}

correlation <- function(M, method) {
  suppressWarnings(stats::cor(M, method = method, use = "pairwise.complete.obs"))
}

## Spearman entre dois vetores, indefinido quando faltam observações ou quando um dos
## dois é constante. Devolver NA nesses casos evita o aviso de desvio padrão zero e
## deixa a lacuna visível na tabela, em vez de virar um zero indistinguível de
## ausência de associação.
paired_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3 || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) return(NA_real_)
  suppressWarnings(stats::cor(x[ok], y[ok], method = "spearman"))
}

## Distância de Wasserstein de ordem 1 entre duas amostras do mesmo tamanho, depois de
## levar cada medida para [0, 1]. Compara as distribuições, não os pares um a um.
normalize_01 <- function(v) {
  span <- range(v, na.rm = TRUE)
  if (!all(is.finite(span)) || diff(span) == 0) return(rep(NA_real_, length(v)))
  (v - span[1]) / diff(span)
}

## Erro absoluto médio entre as duas medidas nos mesmos pares, depois de normalizadas.
## Diferente de Wasserstein: aqui a comparação é par a par, então duas medidas com a
## mesma distribuição mas que discordam sobre quais pares são altos têm MAE alto.
normalized_mae <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 2) return(NA_real_)
  mean(abs(x[ok] - y[ok]))
}

wasserstein_1 <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 2) return(NA_real_)
  mean(abs(sort(x[ok]) - sort(y[ok])))
}

kolmogorov_smirnov <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 2) return(NA_real_)
  suppressWarnings(stats::ks.test(x[ok], y[ok])$statistic[[1]])
}

## Sobreposição de Jaccard entre os conjuntos dos k pares melhor colocados segundo cada
## medida. Responde se as medidas concordam sobre quais rótulos são os mais próximos.
top_overlap <- function(x, y, k = TOP_SIZE, largest = TRUE) {
  ok <- which(is.finite(x) & is.finite(y))
  if (length(ok) < k) return(NA_real_)
  top <- function(v) ok[utils::head(order(v[ok], decreasing = largest), k)]
  tx <- top(x)
  ty <- top(y)
  length(intersect(tx, ty)) / length(union(tx, ty))
}

## Entropia da distribuição dos valores em faixas iguais, normalizada pelo máximo
## possível. Mede o quanto a medida espalha os pares em vez de concentrá-los.
normalized_entropy <- function(v, bins = 20) {
  v <- v[is.finite(v)]
  if (length(v) < 2 || diff(range(v)) == 0) return(0)
  counts <- table(cut(v, breaks = bins))
  p <- counts[counts > 0] / length(v)
  as.numeric(-sum(p * log(p)) / log(bins))
}

## Uma linha por par de medidas, com as quatro formas de concordância.
agreement_between_measures <- function(M) {
  measures <- colnames(M)
  sample_M <- sample_rows(M)
  pearson <- correlation(M, "pearson")
  spearman <- correlation(M, "spearman")
  kendall <- correlation(sample_M, "kendall")

  combos <- utils::combn(seq_along(measures), 2)
  do.call(rbind, lapply(seq_len(ncol(combos)), function(k) {
    p <- combos[1, k]
    q <- combos[2, k]
    x <- M[, p]
    y <- M[, q]
    data.frame(measure_a = measures[p],
               measure_b = measures[q],
               pearson = pearson[p, q],
               spearman = spearman[p, q],
               kendall = kendall[p, q],
               mae = normalized_mae(normalize_01(x), normalize_01(y)),
               wasserstein = wasserstein_1(normalize_01(x), normalize_01(y)),
               ks = kolmogorov_smirnov(normalize_01(x), normalize_01(y)),
               top = top_overlap(x, y, largest = TRUE),
               bottom = top_overlap(x, y, largest = FALSE),
               n_pairs = nrow(M),
               n_kendall = nrow(sample_M),
               stringsAsFactors = FALSE)
  }))
}

## Uma linha por medida, com o quanto ela separa os pares entre si.
discriminative_power <- function(M) {
  do.call(rbind, lapply(colnames(M), function(measure) {
    v <- M[, measure]
    finite_v <- v[is.finite(v)]
    data.frame(measure = measure,
               sd = if (length(finite_v) > 1) stats::sd(finite_v) else NA_real_,
               iqr = if (length(finite_v) > 1) stats::IQR(finite_v) else NA_real_,
               distinct_values = length(unique(finite_v)),
               prop_distinct = length(unique(finite_v)) / max(1, length(finite_v)),
               entropy = normalized_entropy(finite_v),
               n_pairs = length(finite_v),
               stringsAsFactors = FALSE)
  }))
}

## Posição, no ranking de cada medida, dos pares que outra medida coloca no topo.
## Zero significa que a medida de destino também os põe no topo; 0,5 significa que os
## joga para o meio da distribuição. Responde diretamente à pergunta de por que um par
## aparece no topo de uma medida e não no de outra.
relative_top_position <- function(M, k = TOP_SIZE) {
  measures <- colnames(M)
  percentiles <- lapply(measures, function(measure) {
    v <- M[, measure]
    n_finite <- sum(is.finite(v))
    if (n_finite < 2) return(rep(NA_real_, length(v)))
    (rank(-v, na.last = "keep", ties.method = "average") - 1) / (n_finite - 1)
  })
  names(percentiles) <- measures

  do.call(rbind, lapply(measures, function(source_measure) {
    v <- M[, source_measure]
    available <- which(is.finite(v))
    if (length(available) < k) return(NULL)
    top <- available[utils::head(order(v[available], decreasing = TRUE), k)]
    do.call(rbind, lapply(measures, function(target_measure) {
      data.frame(source = source_measure, target = target_measure,
                 percentile = stats::median(percentiles[[target_measure]][top],
                                            na.rm = TRUE),
                 stringsAsFactors = FALSE)
    }))
  }))
}

## Ranking dos pares segundo uma medida, com a posição dos mesmos pares nas demais.
pair_ranking <- function(pairs, measures, reference, k = TOP_SIZE, largest = TRUE) {
  M <- as.matrix(pairs[, measures, drop = FALSE])
  M[!is.finite(M)] <- NA_real_
  v <- M[, reference]
  available <- which(is.finite(v))
  chosen <- available[utils::head(order(v[available], decreasing = largest), k)]

  out <- data.frame(label_i = pairs$label_i[chosen],
                    label_j = pairs$label_j[chosen],
                    a = pairs$a[chosen], b = pairs$b[chosen],
                    c = pairs$c[chosen], d = pairs$d[chosen],
                    stringsAsFactors = FALSE)
  for (measure in measures) {
    position <- rank(-M[, measure], na.last = "keep", ties.method = "min")
    out[[measure]] <- position[chosen]
  }
  out
}

## W de Kendall para m avaliadores que ordenam os mesmos n objetos, com correção de
## empates (KENDALL; BABINGTON SMITH, 1939). As colunas de M são os avaliadores e as
## linhas, os objetos. Só entram as linhas completas, e o número usado sai junto.
kendall_w <- function(M) {
  M <- M[stats::complete.cases(M), , drop = FALSE]
  n <- nrow(M)
  m <- ncol(M)
  if (n < 3 || m < 2) return(c(w = NA_real_, chi2 = NA_real_, p = NA_real_, n = n))
  R <- apply(M, 2, rank)
  ties <- sum(apply(R, 2, function(r) {
    t <- as.numeric(table(r))
    sum(t^3 - t)
  }))
  S <- sum((rowSums(R) - m * (n + 1) / 2)^2)
  w <- 12 * S / (m^2 * (n^3 - n) - m * ties)
  chi2 <- m * (n - 1) * w
  c(w = w, chi2 = chi2, p = stats::pchisq(chi2, n - 1, lower.tail = FALSE), n = n)
}

## Índice de Rand ajustado entre duas partições dos mesmos objetos (HUBERT; ARABIE,
## 1985). Vale 1 para partições idênticas e fica em torno de 0 quando a concordância é a
## esperada ao acaso.
adjusted_rand_index <- function(x, y) {
  pairs_in <- function(v) sum(v * (v - 1) / 2)
  tab <- table(x, y)
  index <- pairs_in(tab)
  rows <- pairs_in(rowSums(tab))
  columns <- pairs_in(colSums(tab))
  expected <- rows * columns / pairs_in(length(x))
  maximum <- (rows + columns) / 2
  if (maximum == expected) {
    return(if (identical(as.vector(x), as.vector(y))) 1 else NA_real_)
  }
  (index - expected) / (maximum - expected)
}

## Teste de Friedman com a diferença crítica de Nemenyi, como proposto por DEMŠAR (2006)
## para comparar vários métodos sobre vários conjuntos de dados. Linhas de M são
## conjuntos, colunas são medidas. O rank 1 vai para a melhor medida em cada conjunto.
friedman_nemenyi <- function(M, larger_is_better = TRUE, alpha = 0.05) {
  M <- M[stats::complete.cases(M), , drop = FALSE]
  N <- nrow(M)
  k <- ncol(M)
  if (N < 2 || k < 2) return(NULL)
  ## Diferenças abaixo da tolerância de all.equal() são erro de ponto flutuante e
  ## contam como empate.
  M <- round(M, 8)
  ranks <- t(apply(if (larger_is_better) -M else M, 1, rank))
  test <- suppressWarnings(stats::friedman.test(M))
  cd <- stats::qtukey(1 - alpha, k, Inf) / sqrt(2) * sqrt(k * (k + 1) / (6 * N))
  list(mean_rank = colMeans(ranks), statistic = unname(test$statistic),
       p_value = test$p.value, cd = cd, n_datasets = N)
}

## Wilcoxon pareado com os conjuntos de dados como observações. Com seis conjuntos o
## menor p bilateral possível é 1/32, e por isso a contagem de sinais sai junto.
paired_wilcoxon <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(x) < 2) return(c(v = NA_real_, p = NA_real_, positive = NA_real_, n = 0))
  test <- suppressWarnings(stats::wilcox.test(x, y, paired = TRUE, exact = TRUE))
  c(v = unname(test$statistic), p = test$p.value, positive = sum(x > y), n = length(x))
}
