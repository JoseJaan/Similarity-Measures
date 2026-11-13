## Registro das medidas de similaridade binária.
##
## Cada medida guarda a fórmula e o que é preciso para citá-la: identificador, nome,
## família e referência. Nada aqui descreve desenho de experimento. Que medidas entram
## numa análise é decidido na chamada de `similarities()`, não no registro.
##
## As fórmulas seguem CHOI, CHA e TAPPERT (2010) e CHA (2007), sobre a tabela de
## contingência (a, b, c, d) do par de rótulos, com n = a + b + c + d.

REF_CHOI <- "CHOI; CHA; TAPPERT (2010)"
REF_CHA <- "CHA (2007)"
REF_STREHL <- "STREHL; GHOSH (2002)"

FAMILY_UNKNOWN <- "Sem classificação"

measure <- function(id, name, family, formula, fn, reference = REF_CHOI) {
  structure(list(id = id, name = name, family = family, formula = formula,
                 reference = reference, fn = fn),
            class = "measure")
}

## Informação mútua normalizada pela média geométrica das entropias marginais
## (STREHL; GHOSH, 2002). A soma percorre as quatro células da tabela, com a convenção
## 0*log 0 = 0 aplicada por máscara: log(0) nunca é avaliado.
##
## Fica indefinida quando um dos rótulos é constante, porque aí a entropia marginal é
## zero e a normalização divide 0 por 0. É o comportamento desejado: um rótulo vazio não
## tem informação a compartilhar.
mutual_information_term <- function(p, q) {
  out <- numeric(length(p))
  ok <- p > 0
  out[ok] <- p[ok] * log2(p[ok] / q[ok])
  out
}

binary_entropy <- function(p) {
  out <- numeric(length(p))
  ok <- p > 0 & p < 1
  out[ok] <- -(p[ok] * log2(p[ok]) + (1 - p[ok]) * log2(1 - p[ok]))
  out
}

normalized_mutual_information <- function(a, b, c, d, n) {
  a <- as.numeric(a); b <- as.numeric(b); c <- as.numeric(c); d <- as.numeric(d)
  n <- as.numeric(n)
  p_i <- (a + b) / n
  p_j <- (a + c) / n
  information <-
    mutual_information_term(a / n, p_i * p_j) +
    mutual_information_term(b / n, p_i * (1 - p_j)) +
    mutual_information_term(c / n, (1 - p_i) * p_j) +
    mutual_information_term(d / n, (1 - p_i) * (1 - p_j))
  information / sqrt(binary_entropy(p_i) * binary_entropy(p_j))
}

MEASURE_REGISTRY <- list(
  measure("jaccard", "Jaccard", "Coocorrência", "a / (a + b + c)",
          function(a, b, c, d, n) a / (a + b + c)),

  measure("dice", "Dice (Sorensen)", "Coocorrência", "2a / (2a + b + c)",
          function(a, b, c, d, n) (2 * a) / ((2 * a) + b + c)),

  measure("sokal_sneath_1", "Sokal-Sneath I", "Coocorrência", "a / (a + 2(b + c))",
          function(a, b, c, d, n) a / (a + (2 * (b + c)))),

  measure("ochiai", "Ochiai (cosseno)", "Coocorrência", "a / sqrt((a + b)(a + c))",
          function(a, b, c, d, n) a / sqrt((a + b) * (a + c))),

  measure("simpson", "Simpson (overlap)", "Coocorrência", "a / min(a + b, a + c)",
          function(a, b, c, d, n) a / pmin(a + b, a + c)),

  measure("kulczynski2", "Kulczynski II", "Coocorrência",
          "(a/2)(2a + b + c) / ((a + b)(a + c))",
          function(a, b, c, d, n) ((a / 2) * ((2 * a) + b + c)) / ((a + b) * (a + c))),

  measure("russel_rao", "Russel-Rao", "Inclusiva", "a / n",
          function(a, b, c, d, n) a / (a + b + c + d)),

  measure("sokal_michener", "Sokal-Michener", "Casamento", "(a + d) / n",
          function(a, b, c, d, n) (a + d) / (a + b + c + d)),

  measure("rogers_tanimoto", "Rogers-Tanimoto", "Casamento",
          "(a + d) / (a + 2(b + c) + d)",
          function(a, b, c, d, n) (a + d) / (a + (2 * (b + c)) + d)),

  ## Implementada direto da fórmula de CHOI, CHA e TAPPERT (2010). As funções
  ## sokal.sneath.e.5a e 5b de GATTO (2021) escrevem (a + d) onde a fórmula pede (a + b),
  ## e por isso não são reusadas aqui.
  measure("sokal_sneath_v", "Sokal-Sneath V", "Casamento",
          "ad / sqrt((a + b)(a + c)(b + d)(c + d))",
          function(a, b, c, d, n) {
            (a * d) / sqrt((a + b) * (a + c) * (b + d) * (c + d))
          }),

  measure("hamann", "Hamann", "Casamento", "((a + d) - (b + c)) / n",
          function(a, b, c, d, n) ((a + d) - (b + c)) / (a + b + c + d)),

  measure("yule_q", "Yule Q", "Correlação", "(ad - bc) / (ad + bc)",
          function(a, b, c, d, n) ((a * d) - (b * c)) / ((a * d) + (b * c)), REF_CHA),

  measure("phi", "Phi (Pearson-Heron I)", "Correlação",
          "(ad - bc) / sqrt((a + b)(a + c)(b + d)(c + d))",
          function(a, b, c, d, n) {
            ((a * d) - (b * c)) / sqrt((a + b) * (a + c) * (b + d) * (c + d))
          }),

  measure("nmi", "NMI (informação mútua)", "Informação", "I(i;j) / sqrt(H(i)H(j))",
          normalized_mutual_information, REF_STREHL)
)
names(MEASURE_REGISTRY) <- vapply(MEASURE_REGISTRY, function(m) m$id, character(1))

measure_ids <- function() names(MEASURE_REGISTRY)

## Metadado de uma medida. Aceita id fora do registro, porque `similarities()` permite
## passar uma função anônima; nesse caso o próprio id serve de nome.
measure_info <- function(id) {
  known <- MEASURE_REGISTRY[[id]]
  if (!is.null(known)) return(known)
  measure(id, id, FAMILY_UNKNOWN, NA_character_, NULL, NA_character_)
}

measure_name <- function(id) {
  vapply(id, function(x) measure_info(x)$name, character(1), USE.NAMES = FALSE)
}

measure_family <- function(id) {
  vapply(id, function(x) measure_info(x)$family, character(1), USE.NAMES = FALSE)
}

## Converte o argumento `measures` de `similarities()` numa lista de medidas.
##
## Aceita, em qualquer combinação: NULL para todas as registradas, ids do registro, e
## funções function(a, b, c, d, n) nomeadas pelo próprio argumento. É o que permite
## testar uma fórmula nova sem tocar no registro:
##
##   similarities("birds", measures = list("jaccard", so_d = function(a,b,c,d,n) d/n))
resolve_measures <- function(spec = NULL) {
  if (is.null(spec)) return(MEASURE_REGISTRY)
  if (!is.list(spec)) spec <- as.list(spec)
  labels <- names(spec)
  if (is.null(labels)) labels <- rep("", length(spec))

  resolved <- lapply(seq_along(spec), function(k) {
    item <- spec[[k]]
    if (inherits(item, "measure")) return(item)
    if (is.function(item)) {
      id <- labels[k]
      if (!nzchar(id)) {
        stop("Medida definida por funcao precisa de nome, por exemplo: ",
             "measures = list(minha = function(a, b, c, d, n) a / n)")
      }
      return(measure(id, id, FAMILY_UNKNOWN, NA_character_, item, NA_character_))
    }
    id <- as.character(item)
    known <- MEASURE_REGISTRY[[id]]
    if (is.null(known)) {
      stop("Medida nao registrada: ", id, "\nDisponiveis: ",
           paste(measure_ids(), collapse = ", "))
    }
    known
  })

  names(resolved) <- vapply(resolved, function(m) m$id, character(1))
  repeated <- unique(names(resolved)[duplicated(names(resolved))])
  if (length(repeated) > 0) {
    stop("Medida repetida na chamada: ", paste(repeated, collapse = ", "))
  }
  resolved
}

## Valor da medida em cada linha de uma tabela de contingência.
compute_measure <- function(m, contingency) {
  values <- suppressWarnings(m$fn(contingency$a, contingency$b, contingency$c,
                                  contingency$d, contingency$n))
  as.numeric(values)
}

## ---------------------------------------------------------------------------------
## As 107 medidas de GATTO (2021), disponíveis sem fazer parte do registro. Entram numa
## análise como qualquer outra medida, e gatto_ids() lista os nomes:
##
##   sim <- similarities("birds", measures = gatto_measures(c("ample.e", "cole.e.1")))
## ---------------------------------------------------------------------------------

GATTO_ENV <- new.env(parent = emptyenv())

gatto_env <- function(path = SOURCE_MEASURES_FILE) {
  if (is.null(GATTO_ENV$loaded)) {
    if (!file.exists(path)) stop("Arquivo de medidas nao encontrado: ", path)
    env <- new.env(parent = globalenv())
    sys.source(path, envir = env)
    GATTO_ENV$loaded <- env
  }
  GATTO_ENV$loaded
}

gatto_ids <- function() {
  as.character(get("getNamesListFunctions", envir = gatto_env())()[[1]])
}

## As funções de origem recebem escalares, então a aplicação é linha a linha.
gatto_measures <- function(ids = gatto_ids()) {
  env <- gatto_env()
  unknown <- ids[!vapply(ids, exists, logical(1), envir = env, inherits = FALSE)]
  if (length(unknown) > 0) {
    stop("Medida de GATTO (2021) nao encontrada: ", paste(unknown, collapse = ", "),
         "\nVeja os nomes com gatto_ids()")
  }
  out <- lapply(ids, function(id) {
    f <- get(id, envir = env)
    measure(id, id, FAMILY_UNKNOWN, NA_character_,
            function(a, b, c, d, n) {
              mapply(function(...) {
                value <- tryCatch(f(...), error = function(e) NA_real_)
                if (length(value) != 1) NA_real_ else as.numeric(value)
              }, a, b, c, d, n)
            },
            "GATTO (2021)")
  })
  names(out) <- ids
  out
}
