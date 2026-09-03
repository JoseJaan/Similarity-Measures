## Registro das medidas de similaridade binária.
## As onze medidas curadas seguem as fórmulas de CHOI, CHA e TAPPERT (2010) e CHA (2007).
## O modo "all" usa as funções de GATTO (2021), sem modificação.

REF_CHOI <- "CHOI; CHA; TAPPERT (2010)"
REF_CHA <- "CHA (2007)"

measure <- function(id, name, family, formula, fn, reference = REF_CHOI) {
  list(id = id, name = name, family = family, formula = formula,
       reference = reference, fn = fn)
}

CURATED_REGISTRY <- list(
  measure("jaccard", "Jaccard", "Coocorrência", "a / (a + b + c)",
          function(a, b, c, d, n) a / (a + b + c)),

  measure("dice", "Dice (Sorensen)", "Coocorrência", "2a / (2a + b + c)",
          function(a, b, c, d, n) (2 * a) / ((2 * a) + b + c)),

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

  measure("rogers_tanimoto", "Rogers-Tanimoto", "Casamento", "(a + d) / (a + 2(b + c) + d)",
          function(a, b, c, d, n) (a + d) / (a + (2 * (b + c)) + d)),

  measure("hamann", "Hamann", "Casamento", "((a + d) - (b + c)) / n",
          function(a, b, c, d, n) ((a + d) - (b + c)) / (a + b + c + d)),

  measure("yule_q", "Yule Q", "Correlação", "(ad - bc) / (ad + bc)",
          function(a, b, c, d, n) ((a * d) - (b * c)) / ((a * d) + (b * c)), REF_CHA),

  measure("phi", "Phi (Pearson-Heron I)", "Correlação",
          "(ad - bc) / sqrt((a + b)(a + c)(b + d)(c + d))",
          function(a, b, c, d, n) {
            ((a * d) - (b * c)) / sqrt((a + b) * (a + c) * (b + d) * (c + d))
          })
)

load_source_functions <- function(path) {
  if (!file.exists(path)) {
    stop("Arquivo de medidas nao encontrado: ", path)
  }
  env <- new.env(parent = globalenv())
  sys.source(path, envir = env)
  env
}

full_registry <- function(env) {
  names_ <- as.character(get("getNamesListFunctions", envir = env)()[[1]])
  lapply(names_, function(nm) {
    list(id = nm, name = nm, family = NA_character_, formula = NA_character_,
         reference = "GATTO (2021)", source_fn = nm, fn = NULL)
  })
}

## As funções de origem recebem escalares, então a aplicação é par a par.
values_per_pair <- function(env, fn_name, pairs) {
  if (!exists(fn_name, envir = env, inherits = FALSE)) {
    return(rep(NA_real_, nrow(pairs)))
  }
  f <- get(fn_name, envir = env)
  suppressWarnings(mapply(function(a, b, c, d, n) {
    result <- tryCatch(f(a, b, c, d, n), error = function(e) NA_real_)
    if (length(result) != 1) NA_real_ else as.numeric(result)
  }, pairs$a, pairs$b, pairs$c, pairs$d, pairs$n))
}

## Devolve um vetor com um valor por par de rótulos, na ordem de `pairs`.
compute_measure <- function(m, pairs, env = NULL) {
  values <- if (is.null(m$fn)) {
    values_per_pair(env, m$source_fn, pairs)
  } else {
    suppressWarnings(m$fn(pairs$a, pairs$b, pairs$c, pairs$d, pairs$n))
  }
  as.numeric(values)
}
