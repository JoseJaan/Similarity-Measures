## Leitura dos CSV gravados por 02-compute-similarities.R. Nada aqui escreve em results/.

ANALYSIS_CACHE <- new.env(parent = emptyenv())

CONTINGENCY_COLUMNS <- c("i", "j", "label_i", "label_j", "a", "b", "c", "d", "n")

PROPERTY_COLUMNS <- c("n_labels", "n_instances", "cardinality", "density",
                      "mean_ir", "scumble", "tcs", "rdep")

PROPERTY_LABELS <- c(n_labels = "Número de rótulos",
                     n_instances = "Número de instâncias",
                     cardinality = "Cardinalidade",
                     density = "Densidade",
                     mean_ir = "MeanIR",
                     scumble = "SCUMBLE",
                     tcs = "TCS",
                     rdep = "rDep")

## Características do próprio par de rótulos, derivadas de (a, b, c, d, n). São o eixo
## de análise com poder estatístico: há milhares de pares por conjunto de dados, contra
## uma única observação por conjunto no eixo das propriedades globais.
FEATURE_LABELS <- c(p_min = "Frequência do rótulo mais raro",
                    p_max = "Frequência do rótulo mais frequente",
                    imbalance = "Diferença entre as frequências",
                    support = "Coocorrência (a/n)",
                    local_sparsity = "Ausência conjunta (d/n)",
                    disagreement = "Discordância (b+c)/n",
                    covariance = "Covariância (ad-bc)/n2",
                    lift = "Lift")

with_cache <- function(key, expression) {
  if (!exists(key, envir = ANALYSIS_CACHE, inherits = FALSE)) {
    assign(key, expression, envir = ANALYSIS_CACHE)
  }
  get(key, envir = ANALYSIS_CACHE, inherits = FALSE)
}

available_modes <- function() {
  if (!dir.exists(RESULTS_DIR)) {
    stop("Resultados nao encontrados em ", RESULTS_DIR,
         "\nExecute antes: Rscript experiments/02-compute-similarities.R --dataset all")
  }
  modes <- c("curated", "all")
  modes[dir.exists(file.path(RESULTS_DIR, modes))]
}

## results/ pode guardar conjuntos que não fazem parte do experimento, como os que
## serviram de banco de teste do código. A análise usa apenas os selecionados por
## 01-select-datasets.R; sem o arquivo de seleção, usa tudo que houver.
datasets_for_mode <- function(mode) {
  root <- file.path(RESULTS_DIR, mode)
  if (!dir.exists(root)) return(character(0))
  folders <- list.dirs(root, recursive = FALSE, full.names = TRUE)
  computed <- sort(basename(folders[file.exists(file.path(folders, "similarities.csv"))]))

  if (!file.exists(SELECTION_FILE)) return(computed)
  selected <- utils::read.csv(SELECTION_FILE, stringsAsFactors = FALSE)$dataset
  intersect(selected, computed)
}

## Os selecionados que ainda não foram calculados, para a análise dizer sobre o que ela
## não está falando.
pending_datasets <- function(mode) {
  if (!file.exists(SELECTION_FILE)) return(character(0))
  selected <- utils::read.csv(SELECTION_FILE, stringsAsFactors = FALSE)$dataset
  setdiff(selected, datasets_for_mode(mode))
}

load_consolidated <- function(mode) {
  with_cache(paste0("consolidated_", mode), {
    path <- file.path(RESULTS_DIR, paste0("summary-", mode, ".csv"))
    if (!file.exists(path)) stop("Consolidado nao encontrado: ", path)
    d <- utils::read.csv(path, stringsAsFactors = FALSE)
    d[d$dataset %in% datasets_for_mode(mode), , drop = FALSE]
  })
}

read_with_columns <- function(path, expected = NULL) {
  if (!file.exists(path)) stop("Arquivo nao encontrado: ", path)
  d <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!is.null(expected) && !identical(names(d)[seq_along(expected)], expected)) {
    stop("Colunas inesperadas em ", path, ":\n  lido    ",
         paste(names(d), collapse = ", "), "\n  esperado ",
         paste(expected, collapse = ", "))
  }
  d
}

measures_for_mode <- function(mode) {
  d <- load_consolidated(mode)
  unique_rows <- d[!duplicated(d$measure), c("measure", "measure_name", "family"),
                   drop = FALSE]
  unique_rows[order(match(unique_rows$measure, unique(d$measure))), , drop = FALSE]
}

## Uma linha por par de rótulos, com a contingência, as características locais e uma
## coluna por medida.
load_pairs <- function(mode, dataset) {
  with_cache(paste0("pairs_", mode, "_", dataset), {
    folder <- file.path(RESULTS_DIR, mode, dataset)
    cont <- read_with_columns(file.path(folder, "contingency.csv"), CONTINGENCY_COLUMNS)
    sim <- read_with_columns(file.path(folder, "similarities.csv"), c("i", "j"))
    if (nrow(cont) != nrow(sim) || any(cont$i != sim$i) || any(cont$j != sim$j)) {
      stop("contingency.csv e similarities.csv nao alinham em ", dataset)
    }
    cbind(dataset = dataset, cont, pair_features(cont),
          sim[, setdiff(names(sim), c("i", "j")), drop = FALSE])
  })
}

## As frequências marginais são as probabilidades da seção 3 do tutorial divididas por n:
## p_i vem de a + b e p_j de a + c. As demais somas de dois termos não viram colunas
## porque são redundantes com (a, b, c, d, n), já gravados em contingency.csv.
##
## A discordância (b + c) / n é a fração de instâncias em que exatamente um dos dois
## rótulos aparece. É o termo que Rogers-Tanimoto penaliza com peso dobrado e que Hamann
## subtrai, então é por ela que se mede o efeito de penalizar b + c.
##
## A covariância é a da seção 3.8 do tutorial, (ad - bc) / n2, que vale zero exatamente
## quando os dois rótulos são independentes. É o numerador de Phi antes da normalização
## pelas marginais, o que permite separar o que a dependência contribui do que a
## normalização contribui.
pair_features <- function(cont) {
  p_i <- (cont$a + cont$b) / cont$n
  p_j <- (cont$a + cont$c) / cont$n
  data.frame(p_i = p_i,
             p_j = p_j,
             p_min = pmin(p_i, p_j),
             p_max = pmax(p_i, p_j),
             imbalance = abs(p_i - p_j),
             support = cont$a / cont$n,
             local_sparsity = cont$d / cont$n,
             disagreement = (cont$b + cont$c) / cont$n,
             covariance = (cont$a * cont$d - cont$b * cont$c) / cont$n^2,
             lift = (cont$a * cont$n) / ((cont$a + cont$b) * (cont$a + cont$c)))
}

## Matriz pares x medidas, insumo das correlações entre medidas.
value_matrix <- function(mode, dataset) {
  pairs <- load_pairs(mode, dataset)
  M <- as.matrix(pairs[, measures_for_mode(mode)$measure, drop = FALSE])
  M[!is.finite(M)] <- NA_real_
  M
}

## Formato longo, só para as figuras que precisam de uma linha por par e medida.
stack_measures <- function(pairs, mode, extras = character(0)) {
  labels <- measures_for_mode(mode)
  do.call(rbind, lapply(seq_len(nrow(labels)), function(k) {
    id <- labels$measure[k]
    data.frame(dataset = pairs$dataset, i = pairs$i, j = pairs$j,
               measure = id, measure_name = labels$measure_name[k],
               family = labels$family[k],
               pairs[, extras, drop = FALSE],
               value = pairs[[id]],
               stringsAsFactors = FALSE)
  }))
}

finite_values <- function(x) x[is.finite(x)]

## Reduz o consolidado a uma linha por medida.
aggregate_by_measure <- function(d, columns, f = stats::median) {
  indices <- split(seq_len(nrow(d)), d$measure)
  aggregated <- data.frame(measure = names(indices), stringsAsFactors = FALSE)
  for (column in columns) {
    aggregated[[column]] <- vapply(indices,
                                   function(k) as.numeric(f(d[[column]][k], na.rm = TRUE)),
                                   numeric(1))
  }
  rownames(aggregated) <- NULL
  aggregated
}
