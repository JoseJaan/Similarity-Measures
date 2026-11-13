## Seleção sistemática dos conjuntos de dados.
##
## A seleção é um resultado do trabalho, não uma escolha manual: o catálogo é reduzido a
## um representante por família de conjuntos quase idênticos, filtrado por viabilidade
## computacional e particionado por k-medoides no espaço padronizado das propriedades.
## Dentro de cada grupo, escolhe-se o membro que mais diversifica o domínio de aplicação.

NUM_DATASETS <- 10

## Propriedades que definem o espaço de comparação. As de escala multiplicativa entram
## em log10, senão um conjunto com 30 mil rótulos domina toda a distância.
SPACE_PROPERTIES <- c("labels", "instances", "cardinality", "density", "mean_ir",
                      "scumble", "tcs")
LOG_PROPERTIES <- c("labels", "instances", "cardinality", "density", "mean_ir")

## Limites de viabilidade. O número de pares cresce com o quadrado dos rótulos: o teto
## evita conjuntos impossíveis de processar e o piso garante pares suficientes para que
## as correlações de ranking entre medidas façam sentido dentro de cada conjunto.
MAX_LABELS <- 1000
MIN_LABELS <- 12
MAX_INSTANCES <- 60000

## Três linhas do catálogo estão corrompidas. Em 3sources_bbc1000 e Corel5k a
## cardinalidade perdeu o ponto decimal; conferindo contra densidade x rótulos,
## 1125 é 1,125 e 3522 é 3,522. Em genbase a linha está deslocada uma coluna a partir
## de Labelsets, o que se comprova por cardinalidade/rótulos reproduzir a densidade.
CATALOG_FIXES <- list(
  "3sources_bbc1000" = list(cardinality = 1.125),
  "Corel5k" = list(cardinality = 3.522),
  "genbase" = list(labelsets = 32, single = 10, max_freq = 170, cardinality = 1.252266,
                   density = 0.046380, mean_ir = 37.314581, scumble = 0.028759,
                   tcs = 13.839914, diversity = 0.048, rdep = 0.157)
)

fix_catalog <- function(m) {
  for (name in names(CATALOG_FIXES)) {
    row <- which(m$name == name)
    if (length(row) != 1) next
    for (column in names(CATALOG_FIXES[[name]])) {
      if (column %in% names(m)) m[[column]][row] <- CATALOG_FIXES[[name]][[column]]
    }
  }
  m
}

## Conjuntos que compartilham o mesmo espaço de rótulos ou são variações de
## representação dos mesmos dados. Manter mais de um seria redundância estrutural.
FIXED_FAMILIES <- list(
  "yeast-funcat" = c("cellcycle", "church", "derisi", "eisen", "expr", "gasch1",
                     "gasch2", "pheno", "seq", "spo")
)
FAMILY_PREFIXES <- c("yahoo_", "corel16k", "rcv1sub", "3sources_", "stackex_",
                     "nuswide_", "tmc2007", "Eurlex-")

dataset_family <- function(names_) {
  family <- names_
  for (family_name in names(FIXED_FAMILIES)) {
    family[names_ %in% FIXED_FAMILIES[[family_name]]] <- family_name
  }
  for (prefix in FAMILY_PREFIXES) {
    mark <- startsWith(names_, prefix)
    family[mark] <- sub("[-_]$", "", prefix)
  }
  ## GO e PseAAC são duas representações de atributos do mesmo conjunto de rótulos.
  sub("(GO|PseAAC)$", "", family)
}

## Coordenadas padronizadas de cada conjunto no espaço das propriedades.
property_space <- function(m) {
  X <- m[, SPACE_PROPERTIES, drop = FALSE]
  for (column in LOG_PROPERTIES) X[[column]] <- log10(X[[column]])
  scale(as.matrix(X))
}

medoid <- function(D, indices) {
  if (length(indices) == 1) return(indices)
  indices[which.min(rowSums(D[indices, indices, drop = FALSE]))]
}

## Um representante por família: o membro mais central da família no espaço de
## propriedades, para não depender da ordem em que os conjuntos aparecem no catálogo.
family_representatives <- function(m, D) {
  indices <- split(seq_len(nrow(m)), m$family)
  sort(vapply(indices, function(k) medoid(D, k), integer(1)))
}

## Entre os membros de um grupo, a preferência é por domínio ainda ausente da seleção e,
## entre os ausentes, pelo domínio com menos representantes no conjunto de candidatos,
## que é o que tem menos chance de aparecer em outro grupo. Empate resolvido pela
## proximidade ao medoide, o que mantém a escolha determinística e ancorada no critério
## quantitativo do agrupamento.
pick_in_cluster <- function(m, D, members, center, uses, rarity) {
  domains <- m$domain[members]
  key <- order(uses[domains], rarity[domains], D[members, center])
  members[key[1]]
}

select_datasets <- function(catalog_path, k = NUM_DATASETS, seed = 20260830) {
  m <- fix_catalog(read_catalog(catalog_path))
  m$domain[is.na(m$domain) | !nzchar(trimws(m$domain))] <- "Sem dominio"
  m$domain <- tolower(m$domain)
  m$family <- dataset_family(m$name)

  feasible <- m$labels >= MIN_LABELS & m$labels <= MAX_LABELS &
    m$instances <= MAX_INSTANCES &
    stats::complete.cases(m[, SPACE_PROPERTIES, drop = FALSE])
  candidates <- m[feasible, , drop = FALSE]
  rownames(candidates) <- NULL

  Z <- property_space(candidates)
  D <- as.matrix(stats::dist(Z))
  representatives <- family_representatives(candidates, D)

  set.seed(seed)
  partition <- cluster::pam(stats::as.dist(D[representatives, representatives]), k = k,
                            diss = TRUE)
  cluster_of <- partition$clustering
  centers <- representatives[partition$id.med]

  ## Raridade de cada domínio entre os representantes: quanto menos representantes tem,
  ## menos oportunidades ele tem de entrar na seleção.
  rarity <- table(candidates$domain[representatives])
  uses <- stats::setNames(rep(0L, length(rarity)), names(rarity))

  ## Grupos menores escolhem primeiro, porque têm menos alternativas de domínio.
  order_ <- order(tabulate(cluster_of, nbins = k), seq_len(k))
  chosen <- integer(0)
  for (g in order_) {
    members <- representatives[cluster_of == g]
    pick <- pick_in_cluster(candidates, D, members, centers[g], uses, rarity)
    chosen <- c(chosen, pick)
    domain <- candidates$domain[pick]
    uses[domain] <- uses[domain] + 1L
  }

  list(catalog = m,
       candidates = candidates,
       representatives = representatives,
       cluster = stats::setNames(cluster_of, candidates$name[representatives]),
       centers = centers,
       chosen = chosen[order(candidates$labels[chosen])])
}

selection_table <- function(result) {
  cand <- result$candidates
  chosen <- result$chosen
  cluster_of <- result$cluster[match(cand$name[chosen], names(result$cluster))]
  members <- vapply(seq_along(chosen), function(k) {
    names_ <- names(result$cluster)[result$cluster == cluster_of[k]]
    paste(names_, collapse = ", ")
  }, character(1))

  data.frame(dataset = cand$name[chosen],
             domain = cand$domain[chosen],
             labels = cand$labels[chosen],
             instances = cand$instances[chosen],
             pairs = cand$labels[chosen] * (cand$labels[chosen] - 1) / 2,
             cardinality = cand$cardinality[chosen],
             density = cand$density[chosen],
             mean_ir = cand$mean_ir[chosen],
             scumble = cand$scumble[chosen],
             tcs = cand$tcs[chosen],
             cluster = as.integer(cluster_of),
             families_in_cluster = members,
             stringsAsFactors = FALSE)
}

## ---------------------------------------------------------------------------------
## Seleção pareada: mesma estrutura, domínios diferentes
## ---------------------------------------------------------------------------------
##
## `select_datasets()` resolve o problema de cobrir o espaço das propriedades. Aqui o
## problema é o oposto e serve a outra pergunta: fixar a estrutura e variar só o domínio.
##
## Com número de rótulos, número de instâncias, cardinalidade e densidade aproximadamente
## constantes entre os conjuntos, nenhuma diferença de comportamento entre eles pode ser
## atribuída à estrutura dos dados, e a repetição do mesmo comportamento em domínios
## diferentes passa a ser evidência de que o efeito é propriedade da fórmula. É o
## pareamento que dá força às conclusões sobre o papel de cada termo da contingência.
##
## MeanIR e SCUMBLE ficam fora do pareamento de propósito: nos conjuntos disponíveis não
## há como pareá-los junto com os demais, e o desbalanceamento entra nas análises como
## covariável, não como constante.
MATCH_PROPERTIES <- c("labels", "instances", "cardinality", "density")
MATCH_LOG_PROPERTIES <- MATCH_PROPERTIES

## A janela é estreita nas quatro propriedades ao mesmo tempo, e é isso que faz dela um
## pareamento. Alargá-la para caber mais um conjunto derrota o propósito: com rótulos até
## 60 entra enron, cuja cardinalidade é o dobro da dos demais, e o bloco deixa de ter
## estrutura comum. Os conjuntos de fora da janela servem como contraste, não como
## membros do bloco.
MATCH_LABELS <- c(12, 30)
MATCH_DENSITY <- c(0.03, 0.10)
NUM_MATCHED <- 4

matched_space <- function(m) {
  X <- m[, MATCH_PROPERTIES, drop = FALSE]
  for (column in MATCH_LOG_PROPERTIES) X[[column]] <- log10(X[[column]])
  scale(as.matrix(X))
}

## Escolhe em rodadas, um conjunto por domínio a cada volta, sempre o mais próximo do
## centro do bloco. Domínios com menos candidatos escolhem primeiro, porque são os que
## têm menos chance de aparecer numa rodada seguinte. O resultado é determinístico e não
## depende da ordem do catálogo.
pick_by_domain <- function(distance, domains, k) {
  order_ <- order(table(domains)[domains], distance)
  chosen <- integer(0)
  remaining <- order_
  while (length(chosen) < k && length(remaining) > 0) {
    round_ <- remaining[!duplicated(domains[remaining])]
    take <- utils::head(round_, k - length(chosen))
    chosen <- c(chosen, take)
    remaining <- setdiff(remaining, take)
  }
  chosen
}

## `available` restringe aos conjuntos que de fato podem ser processados. O padrão são os
## que têm dados em disco, para a seleção não prometer o que não se pode rodar.
select_matched_datasets <- function(catalog_path, k = NUM_MATCHED,
                                    labels = MATCH_LABELS, density = MATCH_DENSITY,
                                    available = NULL) {
  m <- fix_catalog(read_catalog(catalog_path))
  m$domain[is.na(m$domain) | !nzchar(trimws(m$domain))] <- "Sem dominio"
  m$domain <- tolower(m$domain)
  m$family <- dataset_family(m$name)

  inside <- m$labels >= labels[1] & m$labels <= labels[2] &
    m$density >= density[1] & m$density <= density[2] &
    stats::complete.cases(m[, MATCH_PROPERTIES, drop = FALSE])
  if (!is.null(available)) inside <- inside & m$name %in% available
  candidates <- m[inside, , drop = FALSE]
  rownames(candidates) <- NULL
  if (nrow(candidates) < k) {
    stop("Apenas ", nrow(candidates), " conjunto(s) na faixa estrutural pedida, ",
         "menos que os ", k, " do bloco.\nAlargue labels ou density.")
  }

  Z <- matched_space(candidates)
  centre <- colMeans(Z)
  distance <- sqrt(rowSums(sweep(Z, 2, centre)^2))

  ## Um representante por família, o mais próximo do centro, antes de repartir por
  ## domínio: dois conjuntos da mesma família seriam o mesmo espaço de rótulos duas vezes.
  representatives <- vapply(split(seq_len(nrow(candidates)), candidates$family),
                            function(index) index[which.min(distance[index])], integer(1))
  representatives <- sort(unname(representatives))

  if (length(representatives) < k) {
    stop("A faixa estrutural pedida tem ", nrow(candidates), " conjunto(s), que se ",
         "reduzem a ", length(representatives), " familia(s) distintas, menos que os ",
         k, " do bloco.
Familias: ",
         paste(sort(unique(candidates$family)), collapse = ", "),
         "
Alargue labels ou density, ou peca um k menor.")
  }

  chosen <- representatives[pick_by_domain(distance[representatives],
                                           candidates$domain[representatives], k)]

  list(candidates = candidates,
       representatives = representatives,
       distance = distance,
       chosen = chosen[order(candidates$labels[chosen])])
}

matched_table <- function(result) {
  cand <- result$candidates
  chosen <- result$chosen
  described(
    data.frame(dataset = cand$name[chosen],
               domain = cand$domain[chosen],
               labels = cand$labels[chosen],
               instances = cand$instances[chosen],
               pairs = cand$labels[chosen] * (cand$labels[chosen] - 1) / 2,
               cardinality = cand$cardinality[chosen],
               density = cand$density[chosen],
               mean_ir = cand$mean_ir[chosen],
               distance = result$distance[chosen],
               stringsAsFactors = FALSE),
    caption = paste0("Bloco pareado de conjuntos de dados. A seleção fixa a estrutura e ",
                     "varia o domínio: entram apenas conjuntos com ", MATCH_LABELS[1],
                     " a ", MATCH_LABELS[2], " rótulos e densidade entre ",
                     formatC(MATCH_DENSITY[1], format = "f", digits = 2,
                             decimal.mark = ","), " e ",
                     formatC(MATCH_DENSITY[2], format = "f", digits = 2,
                             decimal.mark = ","), ", um por família de conjuntos ",
                     "equivalentes, escolhidos em rodadas por domínio e, dentro de cada ",
                     "domínio, pela proximidade ao centro do bloco. A distância é ",
                     "euclidiana no espaço padronizado de rótulos, instâncias, ",
                     "cardinalidade e densidade, todos em log10. MeanIR não é pareado e ",
                     "entra nas análises como covariável."),
    column_labels = c("Conjunto", "Domínio", "Rótulos", "Instâncias", "Pares",
                      "Cardinalidade", "Densidade", "MeanIR", "Distância ao centro"),
    align = c("l", "l", rep("r", 7)), size = "\footnotesize")
}
