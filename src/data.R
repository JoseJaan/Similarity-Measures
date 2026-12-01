## Camada de dados: da matriz de rótulos até a tabela que as análises consomem.
##
## O passo caro é reduzir o espaço de rótulos de um dataset à tabela de contingência de
## todos os seus pares. Esse resultado é gravado em results/contingency/<dataset>.csv e
## não depende de nenhuma medida, então aplicar medidas novas nunca exige reler os dados
## originais.
##
## `similarities()` é o único ponto de entrada da análise. Devolve uma tabela com uma
## linha por par de rótulos, as colunas da contingência, as características do par e uma
## coluna por medida. Toda figura e toda tabela deste repositório recebem essa tabela.

CACHE <- new.env(parent = emptyenv())

## Colunas que descrevem o par. O que sobra numa tabela de similaridades é medida.
STRUCTURAL_COLUMNS <- c(
  "dataset", "i", "j", "label_i", "label_j", "a", "b", "c", "d", "n",
  "p_i", "p_j", "p_min", "p_max", "imbalance", "support", "local_sparsity",
  "disagreement", "covariance", "lift",
  ## colunas de controle das grades sintéticas de src/synthetic.R
  "scenario", "q", "s", "split", "added", "a_relative", "marginals",
  ## coluna de controle da inflação de ausência conjunta, em pad_contingency()
  "padding"
)

CONTINGENCY_COLUMNS <- c("i", "j", "label_i", "label_j", "a", "b", "c", "d", "n")

FEATURE_LABELS <- c(p_min = "Frequência do rótulo mais raro",
                    p_max = "Frequência do rótulo mais frequente",
                    imbalance = "Diferença entre as frequências",
                    support = "Coocorrência (a/n)",
                    local_sparsity = "Ausência conjunta (d/n)",
                    disagreement = "Discordância (b+c)/n",
                    covariance = "Covariância (ad-bc)/n2",
                    lift = "Lift")

PROPERTY_LABELS <- c(n_labels = "Número de rótulos",
                     n_instances = "Número de instâncias",
                     cardinality = "Cardinalidade",
                     density = "Densidade",
                     mean_ir = "MeanIR",
                     scumble = "SCUMBLE",
                     tcs = "TCS",
                     rdep = "rDep")

## ---------------------------------------------------------------------------------
## Contingência
## ---------------------------------------------------------------------------------

contingency_path <- function(dataset) {
  file.path(CONTINGENCY_DIR, paste0(dataset, ".csv"))
}

## Datasets prontos para análise, isto é, com a contingência já calculada.
datasets_available <- function() {
  if (!dir.exists(CONTINGENCY_DIR)) return(character(0))
  sort(sub("\\.csv$", "", basename(list.files(CONTINGENCY_DIR, pattern = "\\.csv$"))))
}

## Datasets que podem ser calculados, isto é, que têm os arquivos em data/.
datasets_computable <- function() {
  list_datasets(DATA_DIR, read_catalog(CATALOG_FILE))
}

## Os conjuntos escolhidos por experiments/01-select-datasets.R que já têm contingência.
## Sem o arquivo de seleção, todos os calculados.
selected_datasets <- function() {
  if (!file.exists(SELECTION_FILE)) return(datasets_available())
  chosen <- utils::read.csv(SELECTION_FILE, stringsAsFactors = FALSE)$dataset
  intersect(chosen, datasets_available())
}

## Os selecionados que ainda não foram calculados, para a análise dizer sobre o que não
## está falando.
pending_datasets <- function() {
  if (!file.exists(SELECTION_FILE)) return(character(0))
  chosen <- utils::read.csv(SELECTION_FILE, stringsAsFactors = FALSE)$dataset
  setdiff(chosen, datasets_available())
}

## Calcula a contingência de um dataset a partir do CSV completo e grava o cache. As
## propriedades do conjunto são calculadas na mesma passagem, porque dependem da mesma
## matriz de rótulos, e vão para results/properties.csv.
build_contingency <- function(dataset, verbose = TRUE) {
  catalog <- read_catalog(CATALOG_FILE)
  folder <- dataset_folder(DATA_DIR, dataset)
  space <- load_label_space(folder, catalog_row(catalog, dataset))
  properties <- dataset_properties(space$M, folder)

  if (verbose) {
    cat("  ", space$n_instances, " instancias, ", space$n_labels, " rotulos, ",
        properties$n_labelsets, " labelsets\n", sep = "")
    if (properties$n_empty_labels > 0) {
      cat("  ", properties$n_empty_labels, " rotulo(s) sem nenhuma ocorrencia\n", sep = "")
    }
  }

  ct <- compute_contingency(space$M)
  failures <- validate_contingency(ct, space$n_instances, colSums(space$M))
  if (length(failures) > 0) {
    stop("Contingencia invalida em ", dataset, ":\n  ", paste(failures, collapse = "\n  "))
  }
  pairs <- contingency_pairs(ct, colnames(space$M))
  rm(ct, space)
  gc()

  write_csv(pairs, contingency_path(dataset))
  store_properties(dataset, properties)
  pairs
}

## A contingência de um dataset, do cache em memória, do cache em disco, ou calculada.
contingency <- function(dataset, rebuild = FALSE) {
  key <- paste0("ct_", dataset)
  if (!rebuild && !is.null(CACHE[[key]])) return(CACHE[[key]])

  path <- contingency_path(dataset)
  pairs <- if (!rebuild && file.exists(path)) {
    read_with_columns(path, CONTINGENCY_COLUMNS)
  } else {
    cat("[", dataset, "] calculando a contingencia\n", sep = "")
    build_contingency(dataset)
  }

  ## O CSV é lido como inteiro, e o produto de quatro marginais estoura o limite de 32
  ## bits nos conjuntos grandes: (a+b)(a+c)(b+d)(c+d) chega a 1,4e17 em Eurlex-dc. Em
  ## dupla precisão o mesmo cálculo é exato até 2^53.
  for (column in c("a", "b", "c", "d", "n")) pairs[[column]] <- as.numeric(pairs[[column]])

  CACHE[[key]] <- pairs
  pairs
}

## Matriz de rótulos do conjunto, lida do CSV completo, para as análises que precisam
## recalcular a contingência depois de mexer nas instâncias.
label_matrix <- function(dataset) {
  catalog <- read_catalog(CATALOG_FILE)
  M <- load_label_space(dataset_folder(DATA_DIR, dataset), catalog_row(catalog, dataset))$M
  storage.mode(M) <- "double"
  M
}

read_with_columns <- function(path, expected = NULL) {
  if (!file.exists(path)) stop("Arquivo nao encontrado: ", path)
  d <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!is.null(expected) && !identical(names(d)[seq_along(expected)], expected)) {
    stop("Colunas inesperadas em ", path, ":\n  lido     ",
         paste(names(d), collapse = ", "), "\n  esperado ",
         paste(expected, collapse = ", "))
  }
  d
}

## ---------------------------------------------------------------------------------
## Propriedades dos conjuntos de dados
## ---------------------------------------------------------------------------------

## Uma linha por dataset. A nova execução substitui a linha do mesmo dataset.
store_properties <- function(dataset, properties) {
  row <- cbind(data.frame(dataset = dataset, stringsAsFactors = FALSE),
               as.data.frame(properties))
  if (file.exists(PROPERTIES_FILE)) {
    previous <- utils::read.csv(PROPERTIES_FILE, stringsAsFactors = FALSE)
    previous <- previous[previous$dataset != dataset, , drop = FALSE]
    if (nrow(previous) > 0 && setequal(names(previous), names(row))) {
      row <- rbind(previous[, names(row), drop = FALSE], row)
    }
  }
  write_csv(row[order(row$dataset), , drop = FALSE], PROPERTIES_FILE)
  CACHE$properties <- NULL
  invisible(row)
}

## Tabela de propriedades, restrita aos datasets pedidos.
properties_table <- function(datasets = NULL) {
  if (is.null(CACHE$properties)) {
    if (!file.exists(PROPERTIES_FILE)) {
      stop("Propriedades nao encontradas em ", PROPERTIES_FILE,
           "\nExecute antes: Rscript experiments/02-contingency.R")
    }
    CACHE$properties <- utils::read.csv(PROPERTIES_FILE, stringsAsFactors = FALSE)
  }
  d <- CACHE$properties
  if (is.null(datasets)) return(d)
  d[d$dataset %in% datasets, , drop = FALSE]
}

## ---------------------------------------------------------------------------------
## Características do par de rótulos
## ---------------------------------------------------------------------------------

## Derivadas de (a, b, c, d, n) e usadas como eixo de análise. É o nível com poder
## estatístico: há de centenas a centenas de milhares de pares por conjunto, contra uma
## observação por conjunto no nível das propriedades globais.
##
## As frequências marginais são p_i = (a + b) / n e p_j = (a + c) / n. A discordância
## (b + c) / n é a fração de instâncias em que exatamente um dos dois rótulos aparece. A
## covariância (ad - bc) / n2 vale zero exatamente sob independência, e é o numerador de
## Phi antes da normalização pelas marginais.
pair_features <- function(ct) {
  p_i <- (ct$a + ct$b) / ct$n
  p_j <- (ct$a + ct$c) / ct$n
  data.frame(p_i = p_i,
             p_j = p_j,
             p_min = pmin(p_i, p_j),
             p_max = pmax(p_i, p_j),
             imbalance = abs(p_i - p_j),
             support = ct$a / ct$n,
             local_sparsity = ct$d / ct$n,
             disagreement = (ct$b + ct$c) / ct$n,
             covariance = (ct$a * ct$d - ct$b * ct$c) / ct$n^2,
             lift = (ct$a * ct$n) / ((ct$a + ct$b) * (ct$a + ct$c)))
}

## Acrescenta instâncias em que nenhum dos dois rótulos aparece. É a inflação de
## ausência conjunta sobre dados reais: a, b e c ficam intocados, e só d e n crescem.
##
## Equivale exatamente a empilhar `added` linhas nulas na matriz de rótulos e recalcular
## a contingência, o que é conferido em experiments/05-check-measures.R. Serve para
## separar duas coisas que nos dados reais andam sempre juntas: o quanto uma medida
## responde à relação entre os rótulos e o quanto responde ao tamanho do conjunto.
##
## Com um vetor em `added`, devolve as versões empilhadas, com as colunas `added` e
## `padding` (added / n original) identificando cada uma.
pad_contingency <- function(ct, added = 0) {
  ## As características do par são função de (a, b, c, d, n) e mudam com a inflação, então
  ## as que já estiverem na tabela são descartadas para `similarities()` recalculá-las.
  ct <- ct[, setdiff(names(ct), names(pair_features(ct))), drop = FALSE]
  do.call(rbind, lapply(added, function(m) {
    if (m < 0) stop("added precisa ser maior ou igual a zero")
    padded <- ct
    padded$d <- ct$d + m
    padded$n <- ct$n + m
    padded$added <- m
    padded$padding <- m / ct$n
    padded
  }))
}

## ---------------------------------------------------------------------------------
## Ponto de entrada
## ---------------------------------------------------------------------------------

## Aplica medidas a pares de rótulos e devolve uma tabela pronta para análise.
##
##   similarities()                                    tudo que estiver calculado
##   similarities("birds")                             um conjunto, todas as medidas
##   similarities(c("birds", "enron"), c("jaccard", "phi"))
##   similarities(controlled_grid())                   grade sintética, sem dataset
##   similarities("birds", list("jaccard", d_puro = function(a,b,c,d,n) d/n))
##
## `data` aceita nomes de datasets ou uma tabela de contingência já montada, com as
## colunas a, b, c, d e n. `measures` aceita ids do registro, funções nomeadas e o
## resultado de gatto_measures().
similarities <- function(data = NULL, measures = NULL) {
  registry <- resolve_measures(measures)

  ct <- if (is.data.frame(data)) {
    if (!all(c("a", "b", "c", "d", "n") %in% names(data))) {
      stop("A tabela precisa das colunas a, b, c, d e n")
    }
    if (!"dataset" %in% names(data)) data$dataset <- "grade"
    data
  } else {
    datasets <- if (is.null(data)) datasets_available() else as.character(data)
    if (length(datasets) == 0) {
      stop("Nenhum conjunto com contingencia calculada em ", CONTINGENCY_DIR,
           "\nExecute antes: Rscript experiments/02-contingency.R")
    }
    do.call(rbind, lapply(datasets, function(name) {
      cbind(dataset = name, contingency(name), stringsAsFactors = FALSE)
    }))
  }

  features <- pair_features(ct)
  absent <- setdiff(names(features), names(ct))
  if (length(absent) > 0) ct <- cbind(ct, features[, absent, drop = FALSE])

  for (m in registry) ct[[m$id]] <- compute_measure(m, ct)
  rownames(ct) <- NULL
  ct
}

## As colunas de medida de uma tabela de similaridades, na ordem em que foram pedidas.
measure_columns <- function(sim) setdiff(names(sim), STRUCTURAL_COLUMNS)

## Matriz pares x medidas, insumo das comparações entre medidas.
value_matrix <- function(sim, measures = measure_columns(sim)) {
  M <- as.matrix(sim[, measures, drop = FALSE])
  M[!is.finite(M)] <- NA_real_
  M
}

## Os conjuntos de dados presentes na tabela, na ordem em que aparecem.
datasets_in <- function(sim) unique(sim$dataset)

## Aplica `f` a cada conjunto de dados e empilha o resultado com a coluna `dataset`.
## O conjunto é a unidade de replicação de quase toda análise deste trabalho: o que
## interessa é o resultado se repetir, não a magnitude num conjunto isolado.
by_dataset <- function(sim, f, ...) {
  do.call(rbind, lapply(datasets_in(sim), function(name) {
    block <- sim[sim$dataset == name, , drop = FALSE]
    rows <- f(block, ...)
    if (is.null(rows) || nrow(rows) == 0) return(NULL)
    cbind(dataset = name, rows, stringsAsFactors = FALSE)
  }))
}

## Formato longo, uma linha por par e medida, para as figuras que precisam dele.
stack_measures <- function(sim, keep = character(0)) {
  measures <- measure_columns(sim)
  do.call(rbind, lapply(measures, function(id) {
    data.frame(dataset = sim$dataset,
               measure = id,
               measure_name = measure_name(id),
               family = measure_family(id),
               sim[, keep, drop = FALSE],
               value = sim[[id]],
               stringsAsFactors = FALSE)
  }))
}

## Ordem das medidas por mediana do valor, para as figuras não dependerem da ordem em
## que as medidas foram pedidas.
order_by_median <- function(sim) {
  medians <- vapply(measure_columns(sim),
                    function(id) stats::median(sim[[id]][is.finite(sim[[id]])]),
                    numeric(1))
  names(sort(medians))
}

finite_values <- function(x) x[is.finite(x)]
