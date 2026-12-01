## Propriedades do conjunto de dados.
##
## Sempre que a propriedade é derivável da matriz de rótulos, ela é recalculada aqui e
## conferida contra os arquivos que acompanham o dataset. Só `tcs`, `diversity` e `rdep`
## são lidos sem recálculo, porque dependem de definições que os arquivos não documentam.
## O catálogo `datasets-catalog.csv` fica restrito a LabelStart e LabelEnd.

PROPERTY_TOLERANCE <- 1e-6

DATASET_MEASURES_FILE <- "dataset-measures.csv"
LABEL_MEASURES_FILE <- "label-measures.csv"
DEPENDENCY_FILE <- "dependency_diversity.csv"

## Nomes e ordem das propriedades gravadas no resumo.
DATASET_PROPERTIES <- c("n_labels", "n_empty_labels", "n_instances",
                        "n_labelsets", "n_single_labelsets", "max_frequency",
                        "cardinality", "density", "mean_ir", "scumble", "tcs",
                        "rdep")

read_auxiliary_csv <- function(folder, file, required = TRUE) {
  path <- file.path(folder, file)
  if (!file.exists(path)) {
    if (required) stop("Arquivo do dataset nao encontrado: ", path)
    return(NULL)
  }
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

## Razão de desbalanceamento de cada rótulo: quantas vezes o rótulo mais frequente
## aparece mais que ele. Um rótulo que nunca ocorre tem razão infinita.
irlbl_per_label <- function(counts) max(counts) / counts

## Alguns conjuntos trazem rótulos que nunca ocorrem: Eurlex-dc tem dois, confirmados
## pelo próprio label-measures.csv do pacote. O MeanIR usado na análise é a média sobre
## os rótulos que de fato ocorrem, porque a razão de desbalanceamento de um rótulo vazio
## é infinita e não representa desbalanceamento nenhum. Os arquivos do pacote usam outra
## convenção, somando só os não vazios mas dividindo pelo total de rótulos, e é essa que
## a conferência reproduz, para que a comparação continue detectando recorte errado.
mean_ir_computed <- function(irlbl) mean(irlbl[is.finite(irlbl)])
mean_ir_from_package <- function(irlbl) sum(irlbl[is.finite(irlbl)]) / length(irlbl)

## SCUMBLE mede, em cada instância, o quanto rótulos de frequências muito diferentes
## aparecem juntos: é a distância entre a média geométrica e a média aritmética dos
## IRLbl dos rótulos presentes. Instâncias sem rótulo contribuem zero.
scumble_from_space <- function(M, irlbl) {
  per_instance <- apply(M, 1, function(row) {
    present <- irlbl[row == 1]
    if (length(present) == 0) return(0)
    1 - exp(mean(log(present))) / mean(present)
  })
  mean(per_instance)
}

per_label_properties <- function(M) {
  counts <- colSums(M)
  irlbl <- irlbl_per_label(counts)
  data.frame(label = colnames(M),
             index = seq_len(ncol(M)),
             count = as.numeric(counts),
             frequency = as.numeric(counts) / nrow(M),
             irlbl = as.numeric(irlbl),
             stringsAsFactors = FALSE)
}

compute_properties <- function(M) {
  counts <- colSums(M)
  irlbl <- irlbl_per_label(counts)
  labelsets <- table(apply(M, 1, paste, collapse = ""))
  cardinality <- mean(rowSums(M))

  list(n_labels = ncol(M),
       n_empty_labels = sum(counts == 0),
       n_instances = nrow(M),
       n_labelsets = length(labelsets),
       n_single_labelsets = sum(labelsets == 1),
       max_frequency = max(labelsets),
       cardinality = cardinality,
       density = cardinality / ncol(M),
       mean_ir = mean_ir_computed(irlbl),
       mean_ir_package = mean_ir_from_package(irlbl),
       scumble = scumble_from_space(M, irlbl))
}

## Confere o que foi calculado de M contra os arquivos do dataset. Divergência aqui
## significa que o recorte LabelStart..LabelEnd pegou colunas erradas do CSV, o que
## invalidaria todo o experimento, então interrompe em vez de avisar.
check_properties <- function(computed, folder) {
  measures <- read_auxiliary_csv(folder, DATASET_MEASURES_FILE)
  equivalences <- c(n_labels = "num.labels", n_instances = "num.instances",
                    n_labelsets = "num.labelsets",
                    n_single_labelsets = "num.single.labelsets",
                    max_frequency = "max.frequency", cardinality = "cardinality",
                    density = "density", mean_ir_package = "meanIR",
                    scumble = "scumble")

  divergences <- character(0)
  for (name in names(equivalences)) {
    column <- equivalences[[name]]
    if (!column %in% names(measures)) next
    expected <- as.numeric(measures[[column]][1])
    obtained <- as.numeric(computed[[name]])
    if (!is.finite(expected)) next
    if (abs(obtained - expected) > PROPERTY_TOLERANCE * max(1, abs(expected))) {
      divergences <- c(divergences, sprintf("%s: calculado %.12g, %s traz %.12g",
                                            name, obtained, DATASET_MEASURES_FILE, expected))
    }
  }

  labels <- read_auxiliary_csv(folder, LABEL_MEASURES_FILE, required = FALSE)
  if (!is.null(labels) && "count" %in% names(labels)) {
    if (nrow(labels) != computed$n_labels) {
      divergences <- c(divergences,
                       sprintf("%s tem %d linhas para %d rotulos lidos",
                               LABEL_MEASURES_FILE, nrow(labels), computed$n_labels))
    } else {
      differs <- which(as.numeric(labels$count) != as.numeric(computed$counts))
      if (length(differs) > 0) {
        divergences <- c(divergences,
                         sprintf("contagem de positivos difere de %s em %d rotulo(s): %s",
                                 LABEL_MEASURES_FILE, length(differs),
                                 paste(utils::head(differs, 5), collapse = ", ")))
      }
    }
  }
  divergences
}

## Propriedades que dependem de definição não documentada nos arquivos e por isso são
## lidas como vieram, sem recálculo.
##
## A coluna `diversity` de dependency_diversity.csv não entra: nos conjuntos deste
## trabalho ela vai de 2e-50 a 5e-3, ordens de grandeza sem variação interpretável, e não
## corresponde à coluna `Diversity` do catálogo, que para os mesmos conjuntos está na
## casa dos centésimos. São duas definições diferentes com o mesmo nome, e nenhuma delas
## documentada. Vale o mesmo critério aplicado à ULD.
read_properties <- function(folder) {
  measures <- read_auxiliary_csv(folder, DATASET_MEASURES_FILE)
  dependency <- read_auxiliary_csv(folder, DEPENDENCY_FILE, required = FALSE)
  value <- function(table, column) {
    if (is.null(table) || !column %in% names(table)) return(NA_real_)
    as.numeric(table[[column]][1])
  }
  list(tcs = value(measures, "tcs"),
       rdep = value(dependency, "rDep"))
}

## Ponto de entrada: calcula, confere e devolve o conjunto completo de propriedades.
dataset_properties <- function(M, folder) {
  computed <- compute_properties(M)
  computed$counts <- colSums(M)
  divergences <- check_properties(computed, folder)
  if (length(divergences) > 0) {
    stop("Propriedades calculadas divergem dos arquivos de ", basename(folder), ":\n  ",
         paste(divergences, collapse = "\n  "))
  }
  computed$counts <- NULL
  computed$mean_ir_package <- NULL
  c(computed, read_properties(folder))[DATASET_PROPERTIES]
}
