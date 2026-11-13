## Ponto de entrada para uso interativo.
##
##   source("start.R")
##
##   sim <- similarities(c("birds", "enron"), c("jaccard", "sokal_michener", "phi"))
##   plot_distribution(sim)
##   plot_scatter(sim, "jaccard", "sokal_michener")
##   table_agreement(sim)
##
## Sem argumentos, `similarities()` usa todos os conjuntos já calculados e todas as
## medidas registradas. `save_figure(p, "nome")` e `save_table(d, "nome")` gravam em
## figures/ e tables/ quando o resultado for para o texto.

ROOT_DIR <- local({
  for (k in rev(seq_len(sys.nframe()))) {
    sourced <- get0("ofile", envir = sys.frame(k), inherits = FALSE)
    if (is.character(sourced) && length(sourced) == 1) {
      return(dirname(normalizePath(sourced)))
    }
  }
  args <- commandArgs(trailingOnly = FALSE)
  path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  if (length(path) > 0) dirname(normalizePath(path[1])) else normalizePath(getwd())
})

if (!file.exists(file.path(ROOT_DIR, "config.R"))) {
  stop("config.R nao encontrado em ", ROOT_DIR,
       "\nRode a partir da raiz do repositorio, ou defina ROOT_DIR antes do source")
}

source(file.path(ROOT_DIR, "config.R"))
require_packages("ggplot2", "scales")
load_modules()

if (interactive()) {
  cat("Similarity-Measures carregado.\n",
      "  medidas registradas: ", paste(measure_ids(), collapse = ", "), "\n",
      "  conjuntos calculados: ",
      if (length(datasets_available()) > 0) paste(datasets_available(), collapse = ", ")
      else "nenhum, rode experiments/02-contingency.R", "\n",
      sep = "")
}
