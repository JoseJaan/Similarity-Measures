## Leitura do espaço de rótulos direto do arquivo CSV completo do dataset.
##
## O recorte das colunas de rótulo vem de LabelStart e LabelEnd do catálogo. Depois da
## leitura, src/properties.R confere o recorte contra os arquivos que acompanham o dataset
## e interrompe a execução se divergir.

parse_number <- function(x) {
  suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(x)), fixed = TRUE)))
}

read_catalog <- function(csv_path) {
  if (!file.exists(csv_path)) {
    stop("Catalogo de datasets nao encontrado: ", csv_path)
  }
  m <- utils::read.csv(csv_path, check.names = FALSE, stringsAsFactors = FALSE,
                       colClasses = "character")
  names(m) <- tolower(gsub("[^A-Za-z0-9]+", "_", names(m)))
  for (col in setdiff(names(m), c("name", "domain"))) {
    m[[col]] <- parse_number(m[[col]])
  }
  m
}

catalog_row <- function(catalog, dataset_name) {
  row <- catalog[catalog$name == dataset_name, , drop = FALSE]
  if (nrow(row) != 1) {
    stop("Dataset sem linha unica no catalogo: ", dataset_name)
  }
  missing_cols <- setdiff(c("labelstart", "labelend"), names(row))
  if (length(missing_cols) > 0) {
    stop("Catalogo sem as colunas ", paste(missing_cols, collapse = " e "))
  }
  row
}

## O nome do dataset é sempre o do catálogo. As pastas baixadas nem sempre respeitam a
## mesma caixa ("cal500" contra "Cal500"), e o Windows disfarça a diferença enquanto o
## Linux não, então a correspondência entre pasta e catálogo é feita sem distinguir
## maiúsculas e o nome canônico passa a ser o do catálogo.
dataset_folder <- function(data_dir, name) {
  folders <- list.dirs(data_dir, recursive = FALSE, full.names = TRUE)
  found <- folders[tolower(basename(folders)) == tolower(name)]
  if (length(found) != 1) {
    stop("Pasta do dataset nao encontrada, ou ambigua, para: ", name)
  }
  found
}

## Um dataset só entra na lista se tiver o CSV completo, o arquivo de conferência e uma
## linha no catálogo com os limites das colunas de rótulo.
list_datasets <- function(data_dir, catalog) {
  if (!dir.exists(data_dir)) {
    stop("Diretorio de datasets nao encontrado: ", data_dir)
  }
  available <- tolower(basename(list.dirs(data_dir, recursive = FALSE)))
  names_ <- catalog$name[tolower(catalog$name) %in% available]
  complete <- vapply(names_, function(name) {
    folder <- dataset_folder(data_dir, name)
    file.exists(file.path(folder, paste0(name, ".csv"))) &&
      file.exists(file.path(folder, DATASET_MEASURES_FILE))
  }, logical(1))
  sort(names_[complete])
}

## Lê o CSV completo do dataset e recorta as colunas de rótulo, preservando a ordem
## original das instâncias. São lidas apenas as colunas do intervalo, o que evita
## materializar as dezenas de milhares de colunas de atributo de alguns datasets.
load_label_space <- function(dataset_dir, info_row, name = info_row$name) {
  path <- file.path(dataset_dir, paste0(name, ".csv"))
  if (!file.exists(path)) {
    stop("Arquivo do dataset nao encontrado: ", path)
  }

  first <- as.integer(info_row$labelstart)
  last <- as.integer(info_row$labelend)
  if (is.na(first) || is.na(last) || first > last) {
    stop("LabelStart e LabelEnd invalidos no catalogo para: ", name)
  }

  total_columns <- ncol(utils::read.csv(path, nrows = 1, check.names = FALSE))
  if (last > total_columns) {
    stop("LabelEnd (", last, ") maior que o numero de colunas (", total_columns,
         ") em: ", path)
  }

  classes <- rep("NULL", total_columns)
  classes[first:last] <- "integer"
  data <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                          colClasses = classes)
  M <- as.matrix(data)
  rm(data)
  gc()

  if (anyNA(M) || !all(M %in% c(0L, 1L))) {
    stop("Espaco de rotulos nao binario em: ", path)
  }
  if (ncol(M) != last - first + 1) {
    stop("Recorte de rotulos com ", ncol(M), " colunas, esperado ", last - first + 1,
         " em: ", path)
  }

  list(M = M, n_labels = ncol(M), n_instances = nrow(M))
}
