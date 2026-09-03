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

SELECTION_FILE <- file.path(RESULTS_DIR, "selection.csv")
RUN_LOG_FILE <- file.path(RESULTS_DIR, "runs.csv")

## As 107 medidas de GATTO (2021), usadas apenas no modo `--measures all`.
SOURCE_MEASURES_FILE <- file.path(ROOT_DIR, "external", "gatto2021",
                                  "functions_measures_binary_data.R")

OVERLEAF_IMGS_DIR <- Sys.getenv("SIMILARITY_OVERLEAF_IMGS", "")

## Resolve o diretório do script em execução, para que os caminhos não dependam do
## diretório de trabalho de quem chamou o `Rscript`.
script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
}

## Carrega módulos de src/ na ordem pedida.
load_modules <- function(...) {
  for (module in c(...)) {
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
