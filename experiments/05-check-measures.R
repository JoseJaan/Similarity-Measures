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
## Parte C, instrumentos das perguntas de pesquisa: confere que a derivada numérica
## reproduz a analítica, que a inflação de ausência conjunta feita sobre a contingência
## dá o mesmo que recalculá-la da matriz de rótulos, que a referência de independência
## anula as medidas de associação, e as intervenções da pergunta 4 (invariância à escala
## e ao subconjunto de rótulos, remoção de instâncias e faixa atingível). Sem isso, um
## resultado das perguntas 3, 4 e 5 poderia ser artefato do instrumento. Roda apenas se
## results/ existir.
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
               simpson = 1, kulczynski2 = 1, russel_rao = 0.5, hamann = 1, yule_q = 1,
               sokal_sneath_1 = 1)
)

## x = 1 0 1 1 0 0 contra o complemento: nenhuma instância concorda, a = d = 0.
## NMI vale 1, porque saber um rótulo determina o outro. É o caso que mostra que NMI
## mede força de associação e não direção.
COMPLEMENTARY <- list(
  label = "Rótulos complementares",
  cont = list(a = 0, b = 3, c = 3, d = 0, n = 6),
  expected = c(jaccard = 0, dice = 0, ochiai = 0, sokal_michener = 0,
               rogers_tanimoto = 0, sokal_sneath_v = 0, phi = -1, nmi = 1,
               simpson = 0, kulczynski2 = 0, russel_rao = 0, hamann = -1, yule_q = -1,
               sokal_sneath_1 = 0)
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
                 russel_rao = 0, hamann = 2 / 6, yule_q = -1, sokal_sneath_1 = 0)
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
               yule_q = 0, sokal_sneath_1 = 0.2)
)

## Um rótulo que nunca ocorre. Toda medida que normaliza por (a + b) fica indefinida,
## e é isso que se espera: não há evidência nenhuma sobre um rótulo vazio.
EMPTY_LABEL <- list(
  label = "Um rótulo sempre ausente",
  cont = list(a = 0, b = 0, c = 2, d = 4, n = 6),
  expected = c(jaccard = 0, dice = 0, ochiai = NA_real_, sokal_michener = 4 / 6,
               rogers_tanimoto = 4 / 8, sokal_sneath_v = NA_real_, phi = NA_real_,
               nmi = NA_real_, simpson = NA_real_, kulczynski2 = NA_real_,
               russel_rao = 0, hamann = 2 / 6, yule_q = NA_real_,
               sokal_sneath_1 = 0)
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
                 hamann = 0.9, yule_q = 1, sokal_sneath_1 = 1 / 11)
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

  list(label = "Sokal-Sneath I = J / (2 - J)",
       left = function(p) p$sokal_sneath_1,
       right = function(p) p$jaccard / (2 - p$jaccard)),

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
       }),

  ## Kulczynski II e Ochiai sao a media aritmetica e a media geometrica das mesmas duas
  ## probabilidades condicionais, P(j|i) e P(i|j). E a razao de as duas responderem de
  ## formas diferentes ao desequilibrio entre as marginais, que e o que a pergunta 2
  ## investiga, e e preciso que a leitura esteja certa antes de interpreta-la.
  list(label = "Kulczynski II = media aritmetica de P(j|i) e P(i|j)",
       left = function(p) p$kulczynski2,
       right = function(p) ((p$a / (p$a + p$b)) + (p$a / (p$a + p$c))) / 2),

  list(label = "Ochiai = media geometrica de P(j|i) e P(i|j)",
       left = function(p) p$ochiai,
       right = function(p) sqrt((p$a / (p$a + p$b)) * (p$a / (p$a + p$c)))),

  ## Sokal-Michener e Russel-Rao diferem por d/n, entao a diferenca entre as duas nao
  ## carrega informacao sobre a relacao entre os rotulos, so sobre a esparsidade.
  list(label = "Sokal-Michener = Russel-Rao + d/n",
       left = function(p) p$sokal_michener,
       right = function(p) p$russel_rao + (p$d / p$n))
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

  ## Desigualdade das medias: como Kulczynski II e a aritmetica e Ochiai a geometrica
  ## das mesmas duas condicionais, o primeiro nunca e menor que o segundo.
  gap <- pairs$kulczynski2 - pairs$ochiai
  finite_gap <- gap[is.finite(gap)]
  report(all(finite_gap >= -TOLERANCE), "Kulczynski II >= Ochiai em todo par",
         sprintf("menor vao %.3e, maior vao %.4f em %d pares",
                 min(finite_gap), max(finite_gap), length(finite_gap)))

  finite_nmi <- pairs$nmi[is.finite(pairs$nmi)]
  report(all(finite_nmi >= -TOLERANCE & finite_nmi <= 1 + TOLERANCE),
         "NMI dentro de [0, 1] nos pares reais",
         sprintf("minimo %.12f, maximo %.12f", min(finite_nmi), max(finite_nmi)))
}

## ---------------------------------------------------------------------------------
## Parte C: instrumentos das perguntas de pesquisa
## ---------------------------------------------------------------------------------

## Passo pequeno o bastante para a derivada discreta coincidir com a analítica, e grande
## o bastante para não cair no erro de arredondamento de ponto flutuante.
CHECK_STEP <- 1e-6
CHECK_PRECISION <- 1e-5

## O erro é medido contra a maior derivada da medida, não contra cada uma. Numa medida
## como Sokal-Michener, cujo valor fica perto de 1 e cuja derivada em relação a a é da
## ordem de 1e-7, a subtração de dois números quase iguais perde dígitos e o erro
## relativo de uma derivada minúscula chega a 1e-5 sem que haja nada de errado com a
## fórmula. O que a conferência precisa garantir é que o método recupera o perfil de
## sensibilidade, e é a maior derivada que domina esse perfil.

## O conjunto mais barato de reler serve às conferências que exigem a matriz de rótulos.
CHECK_DATASET <- "birds"

## A derivada numérica de src/sensitivity.R contra a forma fechada. É o que autoriza
## usar o método numérico em NMI, cuja derivada não está escrita em lugar nenhum.
check_sensitivity <- function(pairs) {
  cat("\n Derivada numerica contra a analitica\n")
  exact <- analytic_sensitivity(pairs)

  for (id in names(ANALYTIC_DERIVATIVES)) {
    numeric_ <- component_slopes(pairs, measure_info(id), CHECK_STEP)
    reference <- exact[exact$measure == id, , drop = FALSE]
    ok <- is.finite(numeric_$slope) & is.finite(reference$slope)
    deviation <- if (any(ok)) {
      max(abs(numeric_$slope[ok] - reference$slope[ok])) / max(abs(reference$slope[ok]))
    } else {
      NA_real_
    }
    report(isTRUE(deviation <= CHECK_PRECISION), paste0("derivadas de ", id),
           sprintf("desvio maximo %.3e da maior derivada, em %d derivadas",
                   deviation, sum(ok)))
  }
}

## A inflação de ausência conjunta feita sobre a contingência tem de dar exatamente o
## mesmo que empilhar instâncias vazias na matriz de rótulos e recalcular tudo. Sem esta
## conferência, a pergunta 4 estaria apoiada numa conta de atalho.
check_padding <- function() {
  cat("\n Inflacao de ausencia conjunta contra o recalculo da matriz\n")
  folder <- tryCatch(dataset_folder(DATA_DIR, CHECK_DATASET), error = function(e) NULL)
  if (is.null(folder)) {
    cat("  ", CHECK_DATASET, " nao esta em ", DATA_DIR, ", conferencia ignorada\n",
        sep = "")
    return(invisible(NULL))
  }
  info <- catalog_row(read_catalog(CATALOG_FILE), CHECK_DATASET)
  space <- load_label_space(folder, info)
  ct <- contingency_pairs(compute_contingency(space$M), colnames(space$M))

  for (m in c(100, 1000)) {
    grown <- rbind(space$M, matrix(0L, nrow = m, ncol = ncol(space$M),
                                   dimnames = list(NULL, colnames(space$M))))
    recomputed <- contingency_pairs(compute_contingency(grown), colnames(grown))
    shortcut <- pad_contingency(ct, m)
    same <- all(vapply(c("a", "b", "c", "d", "n"), function(cell) {
      identical(as.numeric(shortcut[[cell]]), as.numeric(recomputed[[cell]]))
    }, logical(1)))
    report(same, paste0("pad_contingency(", m, ") reproduz o recalculo"),
           sprintf("%d pares conferidos em %s", nrow(ct), CHECK_DATASET))
  }
}

## Medidas que não contêm d na fórmula têm de ficar imóveis sob a inflação. Se alguma se
## mexesse, o achado da pergunta 4 seria erro de implementação, não propriedade da medida.
INVARIANT_TO_D <- c("jaccard", "dice", "sokal_sneath_1", "ochiai", "simpson",
                    "kulczynski2")

check_absence_invariance <- function(name) {
  cat("\n Invariancia a ausencia conjunta\n")
  ct <- contingency(name)
  base <- similarities(ct)
  grown <- similarities(pad_contingency(ct, 9 * ct$n[1]))
  for (id in INVARIANT_TO_D) {
    ok <- is.finite(base[[id]]) & is.finite(grown[[id]])
    deviation <- if (any(ok)) max(abs(base[[id]][ok] - grown[[id]][ok])) else NA_real_
    report(isTRUE(deviation <= TOLERANCE) &&
             identical(is.finite(base[[id]]), is.finite(grown[[id]])),
           paste0(id, " imovel em ", name),
           sprintf("desvio maximo %.3e em %d pares", deviation, sum(ok)))
  }
}

## Na tabela de independência, as medidas de associação e de informação valem zero por
## definição. É a conferência do instrumento da pergunta 5: se a referência não anulasse
## Phi, Yule Q e NMI, o excesso calculado sobre ela não significaria nada.
##
## As medidas de casamento não entram: Hamann, por exemplo, vale (1 - 2p_i)(1 - 2p_j) sob
## independência, que só é zero quando algum dos rótulos ocorre em metade das instâncias.
## Não é defeito delas, é a diferença entre medir associação e medir concordância, e é
## exatamente o que a pergunta 5 quantifica.
NULL_AT_INDEPENDENCE <- c("phi", "yule_q", "nmi")

check_independence_reference <- function(pairs) {
  cat("\n Referencia de independencia\n")
  reference <- independence_reference(pairs)

  ## As marginais têm de sobreviver à construção: é o que faz da tabela a referência
  ## daquele par, e não de um par qualquer.
  kept <- max(abs((reference$a + reference$b) / reference$n -
                    (pairs$a + pairs$b) / pairs$n),
              abs((reference$a + reference$c) / reference$n -
                    (pairs$a + pairs$c) / pairs$n))
  report(kept <= TOLERANCE, "marginais preservadas",
         sprintf("desvio maximo %.3e em %d pares", kept, nrow(pairs)))

  values <- similarities(reference)
  for (id in NULL_AT_INDEPENDENCE) {
    v <- values[[id]][is.finite(values[[id]])]
    report(all(abs(v) <= 1e-9), paste0(id, " nulo sob independencia"),
           sprintf("maior modulo %.3e em %d pares finitos", max(abs(v)), length(v)))
  }

  ## Hamann sob independência tem valor previsto pela fórmula, e conferi-lo é o que
  ## mostra que a diferença em relação a Phi e NMI é da medida, não da referência.
  hamann <- values$hamann
  predicted <- (1 - 2 * values$p_i) * (1 - 2 * values$p_j)
  ok <- is.finite(hamann) & is.finite(predicted)
  deviation <- if (any(ok)) max(abs(hamann[ok] - predicted[ok])) else NA_real_
  report(sum(ok) == nrow(values) && isTRUE(deviation <= 1e-9),
         "Hamann sob independencia = (1-2p_i)(1-2p_j)",
         sprintf("desvio maximo %.3e em %d de %d pares", deviation, sum(ok),
                 nrow(values)))
}

## As medidas do recorte do TCC, sobre as quais a QP4 afirma as invariâncias abaixo.
CHECK_MEASURES <- c("jaccard", "ochiai", "russel_rao", "sokal_michener", "phi", "yule_q",
                    "nmi")

## Multiplicar a, b, c, d e n pela mesma constante não pode mudar nenhuma medida: é o que
## permite dizer que o número de instâncias só age pela variação amostral.
check_scale_invariance <- function(pairs) {
  cat("\n Invariancia a escala\n")
  scaled <- pairs[, c("dataset", "a", "b", "c", "d", "n")]
  for (cell in c("a", "b", "c", "d", "n")) scaled[[cell]] <- 7 * scaled[[cell]]
  grown <- similarities(scaled, as.list(CHECK_MEASURES))
  for (id in CHECK_MEASURES) {
    ok <- is.finite(pairs[[id]]) & is.finite(grown[[id]])
    deviation <- if (any(ok)) max(abs(pairs[[id]][ok] - grown[[id]][ok])) else NA_real_
    report(isTRUE(deviation <= 1e-9) &&
             identical(is.finite(pairs[[id]]), is.finite(grown[[id]])),
           paste0(id, " invariante a escala"),
           sprintf("desvio maximo %.3e em %d pares", deviation, sum(ok)))
  }
}

## Matriz de rótulos do conjunto de conferência, ou NULL quando ele não está em data/.
check_matrix <- function() {
  tryCatch(label_matrix(CHECK_DATASET), error = function(e) {
    cat("  ", CHECK_DATASET, " nao esta em ", DATA_DIR, ", conferencia ignorada\n",
        sep = "")
    NULL
  })
}

## A tabela de um par só usa as duas colunas: num subconjunto dos rótulos, cada par
## mantido tem exatamente a mesma tabela. É o fundamento da afirmação, na QP4, de que o
## número de rótulos não altera o valor de nenhum par.
check_label_subset <- function() {
  cat("\n Invariancia ao subconjunto de rotulos\n")
  M <- check_matrix()
  if (is.null(M)) return(invisible(NULL))
  kept <- seq(1, ncol(M), by = 2)
  full <- bootstrap_pairs(M, CHECK_DATASET)
  part <- bootstrap_pairs(M[, kept, drop = FALSE], CHECK_DATASET)
  part$i <- kept[part$i]
  part$j <- kept[part$j]
  matched <- merge(full, part, by = c("i", "j"), suffixes = c("", ".part"))
  same <- nrow(matched) == nrow(part) && all(vapply(c("a", "b", "c", "d", "n"),
    function(cell) identical(matched[[cell]], matched[[paste0(cell, ".part")]]),
    logical(1)))
  report(same, "tabelas iguais nos pares mantidos",
         sprintf("%d de %d rotulos, %d pares em %s", length(kept), ncol(M), nrow(part),
                 CHECK_DATASET))
}

## Remover as instâncias sem rótulo só pode diminuir d e n, pelo número de instâncias
## removidas; remover as de um único rótulo não pode mudar a.
check_instance_filters <- function() {
  cat("\n Remocao de instancias\n")
  M <- check_matrix()
  if (is.null(M)) return(invisible(NULL))
  full <- bootstrap_pairs(M, CHECK_DATASET)

  empty <- sum(!INSTANCE_FILTERS$vazias(M))
  without_empty <- bootstrap_pairs(M[INSTANCE_FILTERS$vazias(M), , drop = FALSE],
                                   CHECK_DATASET)
  report(identical(full[, c("a", "b", "c")], without_empty[, c("a", "b", "c")]) &&
           all(full$d - without_empty$d == empty) &&
           all(full$n - without_empty$n == empty),
         "sem vazias: a, b e c iguais, d e n menores pelo removido",
         sprintf("%d instancias removidas em %s", empty, CHECK_DATASET))

  without_single <- bootstrap_pairs(M[INSTANCE_FILTERS$isoladas(M), , drop = FALSE],
                                    CHECK_DATASET)
  report(identical(full$a, without_single$a), "sem isoladas: a igual",
         sprintf("%d instancias removidas em %s", sum(!INSTANCE_FILTERS$isoladas(M)),
                 CHECK_DATASET))
}

## O valor observado tem de cair dentro da faixa atingível calculada para o par. Fora
## dela, a faixa estaria errada, não a medida.
check_attainable <- function(pairs) {
  cat("\n Faixa atingivel\n")
  bounds <- attainable_bounds(pairs, CHECK_MEASURES)
  for (id in CHECK_MEASURES) {
    b <- bounds[[id]]
    ok <- is.finite(b$observed)
    inside <- b$observed[ok] >= b$low[ok] - 1e-9 & b$observed[ok] <= b$high[ok] + 1e-9
    report(all(inside), paste0(id, " dentro da faixa"),
           sprintf("%d de %d pares finitos", sum(inside), sum(ok)))
  }
}

check_instruments <- function() {
  cat("\nParte C: instrumentos das perguntas de pesquisa\n")
  datasets <- datasets_available()
  if (length(datasets) == 0) {
    cat("  nenhuma contingencia em ", CONTINGENCY_DIR, ", parte C ignorada\n", sep = "")
    return(invisible(NULL))
  }
  smallest <- datasets[which.min(vapply(datasets, function(name) nrow(contingency(name)),
                                        numeric(1)))]
  pairs <- similarities(smallest)
  cat("  conferencias sobre ", smallest, ", ", nrow(pairs), " pares\n", sep = "")

  check_sensitivity(pairs)
  check_padding()
  check_absence_invariance(smallest)
  check_independence_reference(pairs)
  check_scale_invariance(pairs)
  check_label_subset()
  check_instance_filters()
  check_attainable(pairs)
}

main <- function() {
  cat("Verificacao das ", length(MEASURE_REGISTRY), " medidas do registro\n", sep = "")
  check_extreme_cases()
  check_nmi_bounds()
  check_identities()
  check_instruments()

  cat("\n", STATE$checks - STATE$failures, " de ", STATE$checks, " verificacoes passaram\n",
      sep = "")
  if (STATE$failures > 0) {
    stop(STATE$failures, " verificacao(oes) falharam")
  }
}

if (!interactive()) {
  main()
}
