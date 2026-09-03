## Experimento controlado sobre tabelas de contingência sintéticas.
##
## Nos dados reais, esparsidade, frequência dos rótulos e força da associação variam
## juntas, e não dá para separar o efeito de cada uma. Aqui as três são fixadas por
## construção: escolhem-se as frequências marginais e a força da associação, e daí saem
## a, b, c e d exatos. O que a medida faz nesse cenário é propriedade da fórmula, sem
## nenhuma interferência amostral.
##
## A associação é parametrizada pela razão de chances, expressa como Q de Yule, que vale
## 0 sob independência e tende a mais ou menos 1 conforme a dependência. Assim o eixo do
## experimento é a própria grandeza que se quer isolar.

SYNTHETIC_N <- 1000
FREQUENCIES <- c(0.01, 0.02, 0.05, 0.10, 0.20, 0.35, 0.50)
ASSOCIATIONS <- c(-0.9, -0.6, -0.3, 0, 0.3, 0.6, 0.9)

SCENARIOS <- data.frame(
  scenario = c("A. Alta coocorrência", "B. Alta ausência conjunta",
               "C. Rótulos independentes", "D. Associação positiva",
               "E. Associação negativa"),
  p_i = c(0.40, 0.02, 0.20, 0.20, 0.20),
  p_j = c(0.40, 0.02, 0.20, 0.20, 0.20),
  q = c(0.95, 0.95, 0, 0.6, -0.6),
  stringsAsFactors = FALSE
)

## Resolve a coocorrência a partir das marginais e da razão de chances. Com razão 1 os
## rótulos são independentes e a coocorrência é o produto das marginais; fora disso, a
## restrição de manter as marginais deixa uma equação de segundo grau em a, da qual
## interessa a raiz dentro dos limites de Fréchet.
cooccurrence_for <- function(n, p_i, p_j, ratio) {
  r <- n * p_i
  s <- n * p_j
  lower <- max(0, r + s - n)
  upper <- min(r, s)
  if (abs(ratio - 1) < 1e-12) return(r * s / n)

  A <- ratio - 1
  B <- -((ratio - 1) * (r + s) + n)
  C <- ratio * r * s
  discriminant <- B * B - 4 * A * C
  if (discriminant < 0) return(NA_real_)
  roots <- (-B + c(-1, 1) * sqrt(discriminant)) / (2 * A)
  valid <- roots[roots >= lower - 1e-9 & roots <= upper + 1e-9]
  if (length(valid) == 0) return(NA_real_)
  min(valid)
}

yule_ratio <- function(q) (1 + q) / (1 - q)

## Uma linha por combinação de marginais e associação, com a contingência exata.
controlled_grid <- function(n = SYNTHETIC_N, frequencies = FREQUENCIES,
                            associations = ASSOCIATIONS) {
  grid <- expand.grid(p_i = frequencies, p_j = frequencies, q = associations,
                      KEEP.OUT.ATTRS = FALSE)
  grid <- grid[grid$p_i <= grid$p_j, , drop = FALSE]
  grid$a <- mapply(cooccurrence_for, n, grid$p_i, grid$p_j, yule_ratio(grid$q))
  grid_contingency(grid, n)
}

grid_contingency <- function(grid, n) {
  grid$b <- n * grid$p_i - grid$a
  grid$c <- n * grid$p_j - grid$a
  grid$d <- n - grid$a - grid$b - grid$c
  grid$n <- n
  grid$local_sparsity <- grid$d / n
  grid[stats::complete.cases(grid[, c("a", "b", "c", "d")]) &
         grid$a >= -1e-9 & grid$b >= -1e-9 & grid$c >= -1e-9 & grid$d >= -1e-9,
       , drop = FALSE]
}

## Aplica as medidas curadas a uma grade já montada.
apply_measures <- function(grid, registry = CURATED_REGISTRY) {
  do.call(rbind, lapply(registry, function(m) {
    cbind(grid, measure = m$id, measure_name = m$name,
          family = m$family, value = compute_measure(m, grid),
          stringsAsFactors = FALSE)
  }))
}

scenario_table <- function(n = SYNTHETIC_N, scenarios = SCENARIOS) {
  grid <- scenarios
  grid$a <- mapply(cooccurrence_for, n, grid$p_i, grid$p_j, yule_ratio(grid$q))
  grid <- grid_contingency(grid, n)
  values <- apply_measures(grid)

  wide <- data.frame(scenario = grid$scenario,
                     a = round(grid$a), b = round(grid$b),
                     c = round(grid$c), d = round(grid$d),
                     stringsAsFactors = FALSE)
  for (m in CURATED_REGISTRY) {
    wide[[m$name]] <- values$value[values$measure == m$id]
  }
  wide
}
