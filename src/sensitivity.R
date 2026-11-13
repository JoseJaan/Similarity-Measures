## Sensibilidade das medidas aos termos da contingência e referência de independência.
##
## Dois instrumentos que as demais análises deste repositório não fornecem.
##
## O primeiro responde "quais medidas são mais sensíveis a variações em cada componente"
## medindo, em cada par real, quanto o valor da medida se move quando uma única célula da
## tabela é perturbada. O método é numérico porque precisa valer também para NMI, que não
## tem derivada em forma fechada conveniente; a conferência contra a derivada analítica
## das medidas algébricas está em experiments/05-check-measures.R.
##
## O segundo responde "quanto do valor de uma medida é associação entre os rótulos e
## quanto é consequência das frequências marginais". Para cada par constrói-se a tabela
## que seria observada se os dois rótulos fossem independentes, mantendo as marginais, e
## avalia-se a medida nela. O excesso sobre essa referência é a correção por acaso de
## HUBERT e ARABIE (1985), aplicada aqui por par de rótulos em vez de por partição, e é o
## mesmo raciocínio que VINH, EPPS e BAILEY (2010) usam nas medidas de informação.

## Passo da perturbação. O absoluto move uma instância, que é a menor mudança possível no
## dado; o relativo move um por cento das instâncias, que torna conjuntos de tamanhos
## diferentes comparáveis entre si.
SENSITIVITY_DELTA <- 1
SENSITIVITY_RELATIVE <- 0.01

COMPONENTS <- c("a", "b", "c", "d")

COMPONENT_LABELS <- c(a = "a (coocorrência)", b = "b (só i)", c = "c (só j)",
                      d = "d (ausência conjunta)")

## ---------------------------------------------------------------------------------
## Sensibilidade por componente
## ---------------------------------------------------------------------------------

## Derivada parcial discreta de uma medida em relação a cada célula, par a par e sem
## resumo nenhum.
##
## A perturbação acrescenta delta a uma célula e deixa as outras três como estão, então n
## cresce em delta. É a definição literal de derivada parcial da fórmula, que é o que a
## pergunta pede: quanto a medida responde a uma variação naquele componente. Compensar
## em outra célula responderia a uma pergunta diferente, a de realocar massa entre duas
## células, e é o que o experimento de discordância de src/synthetic.R já faz.
##
## Fica separada de `component_sensitivity()` porque é o que
## experiments/05-check-measures.R confronta com a derivada analítica: com um passo
## pequeno as duas têm de coincidir, e é isso que autoriza confiar no método numérico
## para NMI, que não entra na conferência analítica.
component_slopes <- function(ct, m, step) {
  base <- compute_measure(m, ct)
  do.call(rbind, lapply(COMPONENTS, function(component) {
    moved <- ct
    moved[[component]] <- ct[[component]] + step
    moved$n <- ct$n + step
    data.frame(measure = m$id, component = component,
               slope = (compute_measure(m, moved) - base) / step,
               base = base, cell = ct[[component]],
               stringsAsFactors = FALSE)
  }))
}

## Resumo da perturbação por medida, componente e conjunto, em três leituras:
##   `slope`        variação por instância acrescentada, na escala da própria medida
##   `standardized` a mesma variação dividida pelo desvio padrão da medida no conjunto,
##                  que é o que permite comparar medidas de escalas diferentes
##   `elasticity`   variação relativa da medida por variação relativa da célula
component_sensitivity <- function(sim, measures = measure_columns(sim),
                                  delta = SENSITIVITY_DELTA, relative = FALSE) {
  registry <- resolve_measures(as.list(measures))

  by_dataset(sim, function(block) {
    step <- if (isTRUE(relative)) SENSITIVITY_RELATIVE * block$n else rep(delta, nrow(block))

    do.call(rbind, lapply(registry, function(m) {
      slopes <- component_slopes(block, m, step)
      scale <- stats::sd(finite_values(slopes$base[slopes$component == COMPONENTS[1]]))

      do.call(rbind, lapply(COMPONENTS, function(component) {
        rows <- slopes[slopes$component == component, , drop = FALSE]
        ok <- is.finite(rows$slope)
        middle <- if (any(ok)) stats::median(abs(rows$slope[ok])) else NA_real_
        elasticity <- rows$slope * rows$cell / rows$base
        elasticity <- elasticity[is.finite(elasticity)]

        data.frame(
          measure = m$id, component = component,
          slope = middle,
          standardized = if (is.finite(middle) && is.finite(scale) && scale > 0) {
            middle / scale
          } else {
            NA_real_
          },
          elasticity = if (length(elasticity) > 0) {
            stats::median(abs(elasticity))
          } else {
            NA_real_
          },
          n_pairs = sum(ok),
          stringsAsFactors = FALSE)
      }))
    }))
  })
}

## Perfil de sensibilidade de cada medida, como fração do total entre os quatro
## componentes. Uma linha por medida e componente, resumindo os conjuntos pela mediana.
##
## A fração é o que torna o perfil legível: Russel-Rao concentra tudo em a, Sokal-Michener
## reparte entre a e d, e Jaccard não põe nada em d. O valor absoluto varia com o tamanho
## do conjunto e não serve para comparar medidas.
sensitivity_profile <- function(sensitivity, column = "standardized") {
  do.call(rbind, lapply(split(sensitivity, sensitivity$measure), function(block) {
    middle <- vapply(COMPONENTS, function(component) {
      v <- block[[column]][block$component == component]
      v <- v[is.finite(v)]
      if (length(v) == 0) NA_real_ else stats::median(v)
    }, numeric(1))
    total <- sum(middle[is.finite(middle)])
    id <- block$measure[1]
    data.frame(measure = id,
               measure_name = measure_name(id),
               family = measure_family(id),
               component = COMPONENTS,
               value = unname(middle),
               share = if (is.finite(total) && total > 0) {
                 unname(middle / total)
               } else {
                 NA_real_
               },
               n_datasets = length(unique(block$dataset)),
               stringsAsFactors = FALSE)
  }))
}

## Derivada analítica das medidas cuja forma fechada é curta o bastante para servir de
## conferência do método numérico. NMI e Yule Q ficam de fora de propósito: são
## justamente as que dependem só da via numérica, e conferir as demais é o que dá
## confiança nelas.
ANALYTIC_DERIVATIVES <- list(
  jaccard = function(a, b, c, d, n) {
    s <- a + b + c
    list(a = (b + c) / s^2, b = -a / s^2, c = -a / s^2, d = rep(0, length(a)))
  },
  russel_rao = function(a, b, c, d, n) {
    list(a = (b + c + d) / n^2, b = -a / n^2, c = -a / n^2, d = -a / n^2)
  },
  sokal_michener = function(a, b, c, d, n) {
    list(a = (b + c) / n^2, b = -(a + d) / n^2, c = -(a + d) / n^2, d = (b + c) / n^2)
  },
  ochiai = function(a, b, c, d, n) {
    r <- a + b
    s <- a + c
    root <- sqrt(r * s)
    list(a = (r * s - a * (r + s) / 2) / root^3,
         b = -a * s / (2 * root^3),
         c = -a * r / (2 * root^3),
         d = rep(0, length(a)))
  }
)

## Uma linha por par e componente, com a derivada exata. Serve de gabarito do método
## numérico, não de resultado do trabalho.
analytic_sensitivity <- function(ct, measures = names(ANALYTIC_DERIVATIVES)) {
  measures <- intersect(measures, names(ANALYTIC_DERIVATIVES))
  do.call(rbind, lapply(measures, function(id) {
    partials <- ANALYTIC_DERIVATIVES[[id]](ct$a, ct$b, ct$c, ct$d, ct$n)
    do.call(rbind, lapply(COMPONENTS, function(component) {
      data.frame(measure = id, component = component,
                 slope = partials[[component]], stringsAsFactors = FALSE)
    }))
  }))
}

## ---------------------------------------------------------------------------------
## Referência de independência
## ---------------------------------------------------------------------------------

## A tabela de contingência que os mesmos dois rótulos teriam se fossem independentes,
## com as frequências marginais que de fato têm.
##
## As células saem do produto das marginais, exatamente como no valor esperado do teste
## qui-quadrado, e podem ser fracionárias: não representam uma contagem observável, e sim
## o ponto de referência em que não há associação nenhuma. Sai no mesmo formato de
## `contingency()`, então entra em `similarities()` sem nenhuma adaptação.
independence_reference <- function(ct) {
  p_i <- (ct$a + ct$b) / ct$n
  p_j <- (ct$a + ct$c) / ct$n
  keep <- intersect(c("dataset", "i", "j", "label_i", "label_j"), names(ct))
  reference <- ct[, keep, drop = FALSE]
  reference$a <- ct$n * p_i * p_j
  reference$b <- ct$n * p_i * (1 - p_j)
  reference$c <- ct$n * (1 - p_i) * p_j
  reference$d <- ct$n * (1 - p_i) * (1 - p_j)
  reference$n <- ct$n
  reference
}

## Junta o valor observado ao valor sob independência, par a par e medida a medida.
## `excess` é o valor corrigido por acaso: o quanto a medida diz acima do que diria se
## os dois rótulos nada tivessem a ver um com o outro.
with_independence <- function(sim, measures = measure_columns(sim)) {
  reference <- similarities(independence_reference(sim), as.list(measures))
  keep <- intersect(c("dataset", "i", "j", "label_i", "label_j",
                      "p_i", "p_j", "p_min", "p_max", "imbalance", "support",
                      "local_sparsity", "disagreement"), names(sim))
  do.call(rbind, lapply(measures, function(id) {
    data.frame(sim[, keep, drop = FALSE],
               measure = id,
               observed = sim[[id]],
               expected = reference[[id]],
               excess = sim[[id]] - reference[[id]],
               stringsAsFactors = FALSE)
  }))
}

## Quanto da associação entre o valor da medida e a frequência dos rótulos sobrevive à
## correção por acaso.
##
## `rho_observed` é a correlação de Spearman entre o valor e a frequência do rótulo mais
## raro do par; `rho_excess` é a mesma correlação depois de descontar o valor esperado sob
## independência. A queda entre as duas é a parte da associação que vem da fórmula, não
## dos dados: uma medida cujo `rho_expected` já é alto sob independência pura está
## respondendo à frequência, não à relação entre os rótulos.
##
## Em Phi, Yule Q e NMI o valor sob independência é zero em todo par; o que sobra é erro
## de ponto flutuante, e correlacioná-lo com a frequência daria um número sem sentido.
## Nesses casos `constant_expected` é verdadeiro e `rho_expected` fica indefinido.
frequency_bias <- function(sim, measures = measure_columns(sim), feature = "p_min") {
  paired <- with_independence(sim, measures)
  by_dataset(paired, function(block) {
    do.call(rbind, lapply(measures, function(id) {
      rows <- block[block$measure == id, , drop = FALSE]
      expected <- finite_values(rows$expected)
      constant <- length(expected) == 0 || diff(range(expected)) < 1e-9
      ## Descontar uma constante não muda a ordem; o erro de ponto flutuante, sim, ao
      ## desempatar pares de mesmo valor.
      excess <- if (constant) rows$observed else rows$excess
      data.frame(measure = id,
                 constant_expected = constant,
                 rho_observed = paired_spearman(rows$observed, rows[[feature]]),
                 rho_expected = if (constant) NA_real_ else
                   paired_spearman(rows$expected, rows[[feature]]),
                 rho_excess = paired_spearman(excess, rows[[feature]]),
                 median_observed = stats::median(finite_values(rows$observed)),
                 median_expected = stats::median(finite_values(rows$expected)),
                 top = top_overlap(rows$observed, excess),
                 n_pairs = sum(is.finite(rows$observed)),
                 stringsAsFactors = FALSE)
    }))
  })
}
