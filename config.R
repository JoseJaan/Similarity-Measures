## Caminhos e opções de ambiente do projeto.
##
## Espera que `ROOT_DIR` já esteja definido pelo script que faz o source, apontando para
## a raiz do repositório. Todo caminho abaixo é derivado dela, então o repositório é
## autocontido e roda a partir de qualquer diretório de trabalho.
##
## Duas variáveis de ambiente permitem sobrepor o padrão:
##   SIMILARITY_DATA_DIR       outra pasta de datasets, fora do repositório
##   SIMILARITY_OVERLEAF_IMGS  espelha as figuras no projeto LaTeX do TCC

if (!exists("ROOT_DIR")) {
  stop("config.R exige ROOT_DIR definido antes do source")
}

DATA_DIR <- Sys.getenv("SIMILARITY_DATA_DIR", file.path(ROOT_DIR, "data", "datasets"))
CATALOG_FILE <- file.path(ROOT_DIR, "data", "datasets-catalog.csv")

RESULTS_DIR <- file.path(ROOT_DIR, "results")
FIGURES_DIR <- file.path(ROOT_DIR, "figures")
TABLES_DIR <- file.path(ROOT_DIR, "tables")

## A contingência de cada conjunto, um CSV por conjunto. É o único resultado caro de
## produzir, e não depende de nenhuma medida: acrescentar uma medida nova nunca exige
## recalculá-la.
CONTINGENCY_DIR <- file.path(RESULTS_DIR, "contingency")
PROPERTIES_FILE <- file.path(RESULTS_DIR, "properties.csv")
SELECTION_FILE <- file.path(RESULTS_DIR, "selection.csv")

## As 107 medidas de GATTO (2021), disponíveis por gatto_measures().
SOURCE_MEASURES_FILE <- file.path(ROOT_DIR, "external", "gatto2021",
                                  "functions_measures_binary_data.R")

OVERLEAF_IMGS_DIR <- Sys.getenv("SIMILARITY_OVERLEAF_IMGS", "")

## Os módulos de src/, na ordem de dependência.
MODULES <- c("datasets", "properties", "contingency", "measures", "statistics",
             "data", "compare", "sensitivity", "interventions", "synthetic", "selection",
             "theme",
             "plots", "tables", "reports", "questions", "exploration")

## Carrega módulos de src/. Sem argumento, carrega todos, na ordem de dependência.
load_modules <- function(...) {
  modules <- c(...)
  if (length(modules) == 0) modules <- MODULES
  for (module in modules) {
    source(file.path(ROOT_DIR, "src", paste0(module, ".R")))
  }
}

## Interrompe com a instrução de instalação, no mesmo formato em todos os scripts.
require_packages <- function(...) {
  for (pkg in c(...)) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Pacote ", pkg, " nao encontrado.\nInstale com: install.packages(\"", pkg, "\")")
    }
  }
}

write_csv <- function(data, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(data, path, row.names = FALSE, fileEncoding = "UTF-8")
  invisible(path)
}
