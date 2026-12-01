## Intervenções sobre as características do conjunto, para a QP4.
##
## Nos dados reais, número de instâncias, densidade, desbalanceamento e rótulos isolados
## variam juntos de um conjunto para outro, e com seis conjuntos não há como separá-los
## por comparação entre conjuntos. Aqui cada característica é alterada dentro do próprio
## conjunto, na matriz de rótulos real, e as medidas são comparadas nos mesmos pares
## antes e depois. Quando a característica não pode ser alterada sem mexer na relação
## entre os rótulos, como o desbalanceamento, o que se calcula é o quanto ela restringe
## os valores que a medida pode assumir.
##
## Mesma convenção dos demais verbos: recebem dados e devolvem data frame, sem gravar.

## Compara as medidas de duas versões dos mesmos pares, na mesma ordem.
compare_versions <- function(before, after, measures) {
  do.call(rbind, lapply(measures, function(id) {
    x <- before[[id]]
    y <- after[[id]]
    data.frame(measure = id,
               spearman = paired_spearman(x, y),
               median_before = stats::median(finite_values(x)),
               median_after = stats::median(finite_values(y)),
               never_before = mean(before$a == 0),
               never_after = mean(after$a == 0),
               undefined_after = mean(!is.finite(y)),
               stringsAsFactors = FALSE)
  }))
}

## As propriedades que a remoção de instâncias pode alterar, calculadas como em
## src/properties.R.
label_space_summary <- function(M) {
  counts <- colSums(M)
  cardinality <- mean(rowSums(M))
  data.frame(instances = nrow(M), cardinality = cardinality,
             density = cardinality / ncol(M),
             mean_ir = mean_ir_computed(irlbl_per_label(counts)))
}

## ---------------------------------------------------------------------------------
## Número de instâncias
## ---------------------------------------------------------------------------------

## Frações 1, 1/2, 1/4, ... enquanto a amostra não fica menor que `smallest`, mais a
## fração que leva o conjunto exatamente a `smallest`. A duplicação dispensa escolher uma
## escala, e o último ponto iguala o número de instâncias entre os conjuntos.
subsample_fractions <- function(n, smallest) {
  k <- floor(log2(n / smallest))
  unique(c(2^-(0:max(0, k)), smallest / n))
}

## Subamostragem sem reposição. Ao contrário da reamostragem da QP6, que mantém n, aqui
## só n muda: a frequência esperada de cada rótulo e de cada coocorrência é a mesma do
## conjunto completo.
subsample_instances <- function(dataset, measures, smallest, replicates = 100,
                                seed = RESAMPLE_SEED) {
  M <- label_matrix(dataset)
  original <- similarities(bootstrap_pairs(M, dataset), as.list(measures))
  fractions <- subsample_fractions(nrow(M), smallest)
  fractions <- fractions[fractions < 1]
  if (length(fractions) == 0) return(NULL)

  set.seed(seed)
  do.call(rbind, lapply(fractions, function(f) {
    size <- round(f * nrow(M))
    do.call(rbind, lapply(seq_len(replicates), function(r) {
      X <- M[sample.int(nrow(M), size), , drop = FALSE]
      after <- similarities(bootstrap_pairs(X, dataset), as.list(measures))
      cbind(dataset = dataset, fraction = f, instances = size, replicate = r,
            compare_versions(original, after, measures), stringsAsFactors = FALSE)
    }))
  }))
}

## Mediana das réplicas, por conjunto, fração e medida.
subsample_summary <- function(sub) {
  columns <- c("instances", "spearman", "median_before", "median_after", "never_before",
               "never_after", "undefined_after")
  stats::aggregate(sub[, columns], by = sub[, c("dataset", "fraction", "measure")],
                   FUN = stats::median, na.rm = TRUE)
}

## ---------------------------------------------------------------------------------
## Remoção de instâncias
## ---------------------------------------------------------------------------------

## Regras de remoção, sem parâmetro. Sem as vazias, só d e n diminuem, o inverso exato
## da inflação de ausência conjunta. Sem as de um único rótulo, a não muda, e b, c e d
## diminuem.
INSTANCE_FILTERS <- list(
  vazias = function(M) rowSums(M) > 0,
  isoladas = function(M) rowSums(M) != 1
)

filter_instances <- function(dataset, measures, keep) {
  M <- label_matrix(dataset)
  rows <- keep(M)
  X <- M[rows, , drop = FALSE]
  before <- similarities(bootstrap_pairs(M, dataset), as.list(measures))
  after <- similarities(bootstrap_pairs(X, dataset), as.list(measures))
  properties <- cbind(stats::setNames(label_space_summary(M),
                                      paste0(names(label_space_summary(M)), "_before")),
                      stats::setNames(label_space_summary(X),
                                      paste0(names(label_space_summary(X)), "_after")))
  cbind(dataset = dataset, removed = mean(!rows), properties,
        compare_versions(before, after, measures), stringsAsFactors = FALSE)
}

## ---------------------------------------------------------------------------------
## Desbalanceamento
## ---------------------------------------------------------------------------------

## Com as marginais do par fixas, a só pode ir de max(0, (a+b)+(a+c)-n) a min(a+b, a+c),
## os limites de src/synthetic.R. A medida é avaliada nos dois limites e na independência
## e a faixa vai do menor ao maior desses valores: as medidas monótonas em a têm os
## extremos nos limites, e a NMI, que é nula na independência e cresce para os dois
## lados, tem ali o mínimo.
attainable_bounds <- function(sim, measures = measure_columns(sim)) {
  r <- sim$a + sim$b
  s <- sim$a + sim$c
  table_at <- function(a) {
    data.frame(dataset = sim$dataset, a = a, b = r - a, c = s - a,
               d = sim$n - r - s + a, n = sim$n)
  }
  ends <- lapply(list(pmax(0, r + s - sim$n), pmin(r, s), r * s / sim$n),
                 function(a) similarities(table_at(a), as.list(measures)))
  lapply(stats::setNames(measures, measures), function(id) {
    v <- lapply(ends, `[[`, id)
    low <- do.call(pmin, c(v, na.rm = TRUE))
    high <- do.call(pmax, c(v, na.rm = TRUE))
    data.frame(low = low, high = high, observed = sim[[id]])
  })
}

## Escala teórica de cada medida, para expressar a faixa atingível como fração dela.
scale_width <- function(id) ifelse(id %in% SIGNED_MEASURES, 2, 1)

## Por conjunto e medida: largura mediana da faixa atingível como fração da escala;
## Spearman entre essa largura e a razão p_max / p_min do par, a mesma forma do IRLbl; e
## posição mediana do valor observado dentro da faixa, de 0 no mínimo a 1 no máximo.
attainable_range <- function(sim, measures = measure_columns(sim)) {
  bounds <- attainable_bounds(sim, measures)
  ratio <- sim$p_max / sim$p_min
  do.call(rbind, lapply(measures, function(id) {
    b <- bounds[[id]]
    width <- (b$high - b$low) / scale_width(id)
    position <- (b$observed - b$low) / (b$high - b$low)
    d <- data.frame(dataset = sim$dataset, width = width, position = position,
                    ratio = ratio)
    by_dataset(d, function(block) {
      data.frame(measure = id,
                 width = stats::median(finite_values(block$width)),
                 rho_ratio = paired_spearman(block$width, block$ratio),
                 position = stats::median(finite_values(block$position)),
                 stringsAsFactors = FALSE)
    })
  }))
}

## Coocorrência de rótulo raro com rótulo frequente, que é o que o SCUMBLE resume no
## conjunto: entre os pares que coocorrem, Spearman de cada medida com p_max / p_min.
imbalanced_cooccurrence <- function(sim, measures = measure_columns(sim)) {
  by_dataset(sim, function(block) {
    block <- block[block$a > 0, , drop = FALSE]
    ratio <- block$p_max / block$p_min
    do.call(rbind, lapply(measures, function(id) {
      data.frame(measure = id, rho = paired_spearman(block[[id]], ratio),
                 pairs = nrow(block), stringsAsFactors = FALSE)
    }))
  })
}

## ---------------------------------------------------------------------------------
## Parte marginal
## ---------------------------------------------------------------------------------

## Spearman entre o valor observado e o valor sob independência, que depende só das
## frequências dos dois rótulos. NA quando o valor sob independência é constante, como em
## Phi, Yule Q e NMI, que valem zero ali por definição; a tolerância descarta o resíduo
## de ponto flutuante, que daria uma ordenação sem sentido.
marginal_share <- function(sim, measures = measure_columns(sim)) {
  paired <- with_independence(sim, measures)
  by_dataset(paired, function(block) {
    do.call(rbind, lapply(measures, function(id) {
      rows <- block[block$measure == id, , drop = FALSE]
      expected <- finite_values(rows$expected)
      constant <- length(expected) == 0 || diff(range(expected)) < 1e-9
      data.frame(measure = id,
                 rho = if (constant) NA_real_ else paired_spearman(rows$observed,
                                                                   rows$expected),
                 stringsAsFactors = FALSE)
    }))
  })
}
