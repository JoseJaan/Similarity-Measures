#!/usr/bin/env Rscript
##
## Verificação das medidas, em duas partes independentes.
##
## Parte A, casos extremos: aplica as medidas a tabelas de contingência cujo valor
## correto se deduz da definição, sem depender de nenhum dado. É o que separa erro de
## implementação de comportamento genuíno da fórmula. Roda sempre.
##
## Parte B, identidades algébricas: confere sobre os pares reais já calculados as
## igualdades que decorrem das fórmulas. Uma medida pode passar nos casos extremos e
## ainda estar errada no meio da escala; as identidades cobrem justamente o meio.
## Roda apenas se results/ existir.
##
## Uso:
##   Rscript experiments/05-check-measures.R

ROOT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  here <- if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
  normalizePath(file.path(here, ".."), mustWork = TRUE)
})
source(file.path(ROOT_DIR, "start.R"))

TOLERANCE <- 1e-12

STATE <- new.env(parent = emptyenv())
STATE$failures <- 0
STATE$checks <- 0

## NA esperado e NA obtido contam como acerto: um rótulo constante torna várias medidas
## genuinamente indefinidas, e trocar isso por zero é o erro que se quer evitar.
same_value <- function(obtained, expected, tolerance = TOLERANCE) {
  if (is.na(expected)) return(!is.finite(obtained))
  if (!is.finite(obtained)) return(FALSE)
  abs(obtained - expected) <= tolerance
}

report <- function(ok, label, detail = "") {
  STATE$checks <- STATE$checks + 1
  if (!ok) STATE$failures <- STATE$failures + 1
  cat(if (ok) "  ok   " else "  FALHA", label, if (nzchar(detail)) detail else "", "\n")
  invisible(ok)
}

## ---------------------------------------------------------------------------------
## Parte A: casos extremos
##
## Cada cenário fixa (a, b, c, d) e o valor que cada medida tem de produzir. Os valores
## esperados vêm da fórmula, não de uma execução anterior, senão o teste apenas
## confirmaria o que já está lá.
## ---------------------------------------------------------------------------------

## x = 1 0 1 1 0 0 contra ele mesmo: toda instância concorda.
IDENTICAL <- list(
  label = "Rótulos idênticos",
  cont = list(a = 3, b = 0, c = 0, d = 3, n = 6),
  expected = c(jaccard = 1, dice = 1, ochiai = 1, sokal_michener = 1,
               rogers_tanimoto = 1, sokal_sneath_v = 1, phi = 1, nmi = 1,
               simpson = 1, kulczynski2 = 1, russel_rao = 0.5, hamann = 1, yule_q = 1)
)

## x = 1 0 1 1 0 0 contra o complemento: nenhuma instância concorda, a = d = 0.
## NMI vale 1, porque saber um rótulo determina o outro. É o caso que mostra que NMI
## mede força de associação e não direção.
COMPLEMENTARY <- list(
  label = "Rótulos complementares",
  cont = list(a = 0, b = 3, c = 3, d = 0, n = 6),
  expected = c(jaccard = 0, dice = 0, ochiai = 0, sokal_michener = 0,
               rogers_tanimoto = 0, sokal_sneath_v = 0, phi = -1, nmi = 1,
               simpson = 0, kulczynski2 = 0, russel_rao = 0, hamann = -1, yule_q = -1)
)

## Dois rótulos que nunca coocorrem, mas num conjunto esparso: a = 0 com d grande.
## Separa "não coocorrem" de "são complementares", que as medidas de casamento confundem.
##
## As duas marginais valem 1/6, então as entropias são positivas e NMI está definida.
## O valor esperado vem da definição de informação mútua e de entropia escritas aqui,
## sem passar pela implementação sob teste.
NEVER_TOGETHER <- local({
  information <- 2 * (1 / 6) * log2((1 / 6) / ((1 / 6) * (5 / 6))) +
    (4 / 6) * log2((4 / 6) / ((5 / 6) * (5 / 6)))
  entropy <- -((1 / 6) * log2(1 / 6) + (5 / 6) * log2(5 / 6))
  list(
    label = "Nunca coocorrem, conjunto esparso",
    cont = list(a = 0, b = 1, c = 1, d = 4, n = 6),
    expected = c(jaccard = 0, dice = 0, ochiai = 0, sokal_michener = 4 / 6,
                 rogers_tanimoto = 4 / 8, sokal_sneath_v = 0, phi = -0.2,
                 nmi = information / entropy, simpson = 0, kulczynski2 = 0,
                 russel_rao = 0, hamann = 2 / 6, yule_q = -1)
  )
})

## Independência exata: a razão de chances vale 1 e a coocorrência é o produto das
## marginais. Phi e NMI têm de dar exatamente zero.
INDEPENDENT <- list(
  label = "Rótulos independentes",
  cont = list(a = 25, b = 25, c = 25, d = 25, n = 100),
  expected = c(jaccard = 1 / 3, dice = 0.5, ochiai = 0.5, sokal_michener = 0.5,
               rogers_tanimoto = 1 / 3, sokal_sneath_v = 0.25, phi = 0, nmi = 0,
               simpson = 0.5, kulczynski2 = 0.5, russel_rao = 0.25, hamann = 0,
               yule_q = 0)
)

## Um rótulo que nunca ocorre. Toda medida que normaliza por (a + b) fica indefinida,
## e é isso que se espera: não há evidência nenhuma sobre um rótulo vazio.
EMPTY_LABEL <- list(
  label = "Um rótulo sempre ausente",
  cont = list(a = 0, b = 0, c = 2, d = 4, n = 6),
  expected = c(jaccard = 0, dice = 0, ochiai = NA_real_, sokal_michener = 4 / 6,
               rogers_tanimoto = 4 / 8, sokal_sneath_v = NA_real_, phi = NA_real_,
               nmi = NA_real_, simpson = NA_real_, kulczynski2 = NA_real_,
               russel_rao = 0, hamann = 2 / 6, yule_q = NA_real_)
)

## Rótulo muito raro que sempre acompanha o outro. Jaccard cai com a raridade, enquanto
## Simpson vale 1 porque o raro está inteiramente contido no frequente.
RARE_CONTAINED <- local({
  information <- 0.01 * log2(0.01 / (0.01 * 0.06)) +
    0.05 * log2(0.05 / (0.99 * 0.06)) +
    0.94 * log2(0.94 / (0.99 * 0.94))
  entropy_i <- -(0.01 * log2(0.01) + 0.99 * log2(0.99))
  entropy_j <- -(0.06 * log2(0.06) + 0.94 * log2(0.94))
  list(
    label = "Rótulo raro contido no frequente",
    cont = list(a = 1, b = 0, c = 5, d = 94, n = 100),
    expected = c(jaccard = 1 / 6, dice = 2 / 7, ochiai = 1 / sqrt(6),
                 sokal_michener = 0.95, rogers_tanimoto = 0.95 / (2 - 0.95),
                 sokal_sneath_v = 94 / sqrt(1 * 6 * 94 * 99),
                 phi = 94 / sqrt(1 * 6 * 94 * 99),
                 nmi = information / sqrt(entropy_i * entropy_j),
                 simpson = 1, kulczynski2 = (1 + 1 / 6) / 2, russel_rao = 0.01,
                 hamann = 0.9, yule_q = 1)
  )
})

EXTREME_CASES <- list(IDENTICAL, COMPLEMENTARY, NEVER_TOGETHER, INDEPENDENT, EMPTY_LABEL,
                  RARE_CONTAINED)

check_extreme_cases <- function() {
  cat("\nParte A: casos extremos\n")
  for (scenario in EXTREME_CASES) {
    ct <- scenario$cont
    cat(" ", scenario$label, sprintf(" (a=%g b=%g c=%g d=%g n=%g)\n",
                                     ct$a, ct$b, ct$c, ct$d, ct$n))
    for (m in MEASURE_REGISTRY) {
      if (!m$id %in% names(scenario$expected)) {
        report(FALSE, m$id, "sem valor esperado declarado")
        next
      }
      obtained <- suppressWarnings(m$fn(ct$a, ct$b, ct$c, ct$d, ct$n))
      expected <- scenario$expected[[m$id]]
      report(same_value(obtained, expected), m$id,
             sprintf("obtido %s, esperado %s",
                     format(obtained, digits = 8), format(expected, digits = 8)))
    }
  }
}

## NMI tem de ficar em [0, 1] em qualquer tabela, o que não é evidente da fórmula:
## depende de I(i;j) nunca exceder a média geométrica das entropias marginais.
check_nmi_bounds <- function() {
  cat("\n Limites de NMI sobre uma grade de tabelas\n")
  grid <- expand.grid(a = 0:20, b = 0:20, c = 0:20, d = 0:20)
  grid <- grid[rowSums(grid) > 0, , drop = FALSE]
  v <- normalized_mutual_information(grid$a, grid$b, grid$c, grid$d, rowSums(grid))
  finite_v <- v[is.finite(v)]
  report(all(finite_v >= -TOLERANCE & finite_v <= 1 + TOLERANCE),
         "NMI dentro de [0, 1]",
         sprintf("%d tabelas finitas, minimo %.12f, maximo %.12f",
                 length(finite_v), min(finite_v), max(finite_v)))
}

## ---------------------------------------------------------------------------------
## Parte B: identidades algébricas sobre os pares reais
## ---------------------------------------------------------------------------------

## Cada identidade recebe o data.frame de pares e devolve os dois lados da igualdade.
IDENTITIES <- list(
  list(label = "Dice = 2J / (1 + J)",
       left = function(p) p$dice,
       right = function(p) (2 * p$jaccard) / (1 + p$jaccard)),

  list(label = "Rogers-Tanimoto = SM / (2 - SM)",
       left = function(p) p$rogers_tanimoto,
       right = function(p) p$sokal_michener / (2 - p$sokal_michener)),

  list(label = "Hamann = 2 SM - 1",
       left = function(p) p$hamann,
       right = function(p) (2 * p$sokal_michener) - 1),

  ## O que d acrescenta ao Ochiai é um segundo fator: o Ochiai dos rótulos
  ## complementados, d / sqrt((b + d)(c + d)).
  list(label = "Sokal-Sneath V = Ochiai(presencas) x Ochiai(ausencias)",
       left = function(p) p$sokal_sneath_v,
       right = function(p) p$ochiai * (p$d / sqrt((p$b + p$d) * (p$c + p$d)))),

  ## A distância entre a medida de casamento normalizada e o coeficiente de dependência
  ## é exatamente o produto normalizado das discordâncias.
  list(label = "Sokal-Sneath V - Phi = bc / sqrt((a+b)(a+c)(b+d)(c+d))",
       left = function(p) p$sokal_sneath_v - p$phi,
       right = function(p) {
         (p$b * p$c) / sqrt((p$a + p$b) * (p$a + p$c) * (p$b + p$d) * (p$c + p$d))
       })
)

check_identities <- function() {
  cat("\nParte B: identidades algebricas sobre os pares reais\n")
  datasets <- datasets_available()
  if (length(datasets) == 0) {
    cat("  nenhuma contingencia em ", CONTINGENCY_DIR, ", parte B ignorada\n", sep = "")
    return(invisible(NULL))
  }

  pairs <- similarities(datasets)
  cat("  ", length(datasets), " conjunto(s), ", nrow(pairs), " pares\n", sep = "")

  for (identity in IDENTITIES) {
    left <- suppressWarnings(identity$left(pairs))
    right <- suppressWarnings(identity$right(pairs))
    ok <- is.finite(left) & is.finite(right)
    deviation <- if (any(ok)) max(abs(left[ok] - right[ok])) else NA_real_
    ## Os dois lados têm de ficar indefinidos nos mesmos pares: se um zera onde o outro
    ## é NaN, a igualdade vale por acidente e esconde um erro.
    same_support <- identical(is.finite(left), is.finite(right))
    report(isTRUE(deviation <= TOLERANCE) && same_support, identity$label,
           sprintf("desvio maximo %.3e em %d pares finitos%s",
                   deviation, sum(ok),
                   if (same_support) "" else ", SUPORTE DIVERGENTE"))
  }

  finite_nmi <- pairs$nmi[is.finite(pairs$nmi)]
  report(all(finite_nmi >= -TOLERANCE & finite_nmi <= 1 + TOLERANCE),
         "NMI dentro de [0, 1] nos pares reais",
         sprintf("minimo %.12f, maximo %.12f", min(finite_nmi), max(finite_nmi)))
}

main <- function() {
  cat("Verificacao das ", length(MEASURE_REGISTRY), " medidas do registro\n", sep = "")
  check_extreme_cases()
  check_nmi_bounds()
  check_identities()

  cat("\n", STATE$checks - STATE$failures, " de ", STATE$checks, " verificacoes passaram\n",
      sep = "")
  if (STATE$failures > 0) {
    stop(STATE$failures, " verificacao(oes) falharam")
  }
}

if (!interactive()) {
  main()
}
