#!/usr/bin/env Rscript
##
## Valores de referência para os testes da biblioteca Python labelsim.
##
## Avalia as 107 funções de GATTO (2021) e as medidas de MEASURE_REGISTRY sobre uma grade
## de tabelas de contingência e sobre os pares de birds, e grava em results/python-fixtures/.
## Os CSVs são copiados para labelsim/tests/fixtures/, de modo que os testes da biblioteca
## rodam sem R e sem este repositório.
##
## A grade combina valores pequenos de a, b, c e d, que cobrem os zeros onde as fórmulas
## ficam indefinidas, com tabelas sorteadas de até 20000 instâncias, ordem de grandeza de
## Eurlex-dc, onde o produto das marginais estoura inteiros de 32 bits.
##
## Os valores são gravados com 17 algarismos significativos, o necessário para reproduzir
## um double sem perda.
##
## Uso:
##   Rscript experiments/08-python-fixtures.R

ROOT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  here <- if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
  normalizePath(file.path(here, ".."), mustWork = TRUE)
})
source(file.path(ROOT_DIR, "start.R"))

OUT_DIR <- file.path(RESULTS_DIR, "python-fixtures")
SMALL_VALUES <- c(0, 1, 2, 5, 13)
RANDOM_TABLES <- 300
RANDOM_MAX <- 20000

contingency_grid <- function() {
  small <- expand.grid(a = SMALL_VALUES, b = SMALL_VALUES, c = SMALL_VALUES,
                       d = SMALL_VALUES)
  set.seed(20261108)
  random <- data.frame(a = sample(0:RANDOM_MAX, RANDOM_TABLES, replace = TRUE),
                       b = sample(0:RANDOM_MAX, RANDOM_TABLES, replace = TRUE),
                       c = sample(0:RANDOM_MAX, RANDOM_TABLES, replace = TRUE),
                       d = sample(0:RANDOM_MAX, RANDOM_TABLES, replace = TRUE))
  grid <- rbind(small, random)
  grid[] <- lapply(grid, as.numeric)
  grid$n <- grid$a + grid$b + grid$c + grid$d
  ## n = 0 não corresponde a nenhum conjunto de dados, e a NMI de src/measures.R não o
  ## admite.
  grid[grid$n > 0, , drop = FALSE]
}

with_measures <- function(contingency, measures) {
  for (id in names(measures)) {
    contingency[[id]] <- compute_measure(measures[[id]], contingency)
  }
  contingency
}

format_column <- function(x) {
  if (!is.numeric(x)) return(x)
  out <- sprintf("%.17g", x)
  out[is.na(x) & !is.nan(x)] <- "NA"
  out
}

source_commit <- function() {
  commit <- tryCatch(
    system2("git", c("-C", shQuote(ROOT_DIR), "rev-parse", "--short", "HEAD"),
            stdout = TRUE, stderr = FALSE),
    error = function(e) "desconhecido")
  dirty <- tryCatch(
    length(system2("git", c("-C", shQuote(ROOT_DIR), "status", "--porcelain", "src",
                            "external"), stdout = TRUE, stderr = FALSE)) > 0,
    error = function(e) FALSE)
  if (dirty) paste(commit, "com alteracoes locais em src/ ou external/") else commit
}

write_fixture <- function(data, name) {
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(OUT_DIR, name)
  header <- sprintf("# gerado por experiments/08-python-fixtures.R, commit %s, %s",
                    source_commit(), format(Sys.Date()))
  writeLines(header, path)
  data[] <- lapply(data, format_column)
  suppressWarnings(write.table(data, path, sep = ",", row.names = FALSE, quote = TRUE,
                               append = TRUE, na = "NA"))
  cat("gravado:", path, "\n")
}

grid <- contingency_grid()
write_fixture(with_measures(grid, gatto_measures()), "gatto2021-grade.csv")
write_fixture(with_measures(grid, MEASURE_REGISTRY), "registro-grade.csv")

## Os pares de birds seguem a convenção de src/contingency.R, com b contando as instâncias
## em que só o rótulo i está presente.
birds <- contingency("birds")
write_fixture(with_measures(birds, MEASURE_REGISTRY), "registro-birds.csv")
