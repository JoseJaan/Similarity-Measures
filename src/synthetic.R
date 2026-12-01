## Grades de contingência sintéticas para os experimentos controlados.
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
##
## Toda grade sai no mesmo formato da contingência de um dataset real, com as colunas
## a, b, c, d e n, então entra em `similarities()` e nas mesmas figuras:
##
##   sim <- similarities(controlled_grid(), c("jaccard", "phi"))
##   plot_curve(sim, "p_i", colour = "q", log_x = TRUE)

SYNTHETIC_N <- 1000
FREQUENCIES <- c(0.01, 0.02, 0.05, 0.10, 0.20, 0.35, 0.50)
ASSOCIATIONS <- c(-0.9, -0.6, -0.3, 0, 0.3, 0.6, 0.9)

## O cenário F repete a força de associação do E com rótulos vinte vezes mais raros. É
## onde Phi e NMI mais divergem: a associação é igualmente forte e igualmente negativa,
## mas a raridade muda quanta informação um rótulo carrega sobre o outro.
SCENARIOS <- data.frame(
  scenario = c("A. Alta coocorrência", "B. Alta ausência conjunta",
               "C. Rótulos independentes", "D. Associação positiva",
               "E. Associação negativa", "F. Associação negativa, rótulos raros"),
  p_i = c(0.40, 0.02, 0.20, 0.20, 0.20, 0.01),
  p_j = c(0.40, 0.02, 0.20, 0.20, 0.20, 0.01),
  q = c(0.95, 0.95, 0, 0.6, -0.6, -0.6),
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

## Completa b, c e d a partir de a e das marginais, e descarta as combinações
## impossíveis.
grid_contingency <- function(grid, n) {
  grid$b <- n * grid$p_i - grid$a
  grid$c <- n * grid$p_j - grid$a
  grid$d <- n - grid$a - grid$b - grid$c
  grid$n <- n
  grid[stats::complete.cases(grid[, c("a", "b", "c", "d")]) &
         grid$a >= -1e-9 & grid$b >= -1e-9 & grid$c >= -1e-9 & grid$d >= -1e-9,
       , drop = FALSE]
}

## Frequências e associação varrendo a grade completa.
controlled_grid <- function(n = SYNTHETIC_N, frequencies = FREQUENCIES,
                            associations = ASSOCIATIONS) {
  grid <- expand.grid(p_i = frequencies, p_j = frequencies, q = associations,
                      KEEP.OUT.ATTRS = FALSE)
  grid <- grid[grid$p_i <= grid$p_j, , drop = FALSE]
  grid$a <- mapply(cooccurrence_for, n, grid$p_i, grid$p_j, yule_ratio(grid$q))
  grid_contingency(grid, n)
}

## Os seis cenários nomeados, um por linha.
scenario_grid <- function(n = SYNTHETIC_N, scenarios = SCENARIOS) {
  grid <- scenarios
  grid$a <- mapply(cooccurrence_for, n, grid$p_i, grid$p_j, yule_ratio(grid$q))
  grid_contingency(grid, n)
}

## d puro: (a, b, c) ficam fixos e só se acrescentam instâncias em que nenhum dos dois
## rótulos aparece. As coocorrências e as ocorrências isoladas são exatamente as mesmas
## em toda a curva, então qualquer variação no valor de uma medida é resposta ao tamanho
## do conjunto, não à relação entre os rótulos.
##
## A previsão é exata: as medidas que não contêm d na fórmula ficam constantes, e as
## demais se movem. A figura mostra para onde.
ABSENCE_BASE <- list(a = 20, b = 30, c = 30)
ABSENCE_MAX <- 10000

absence_grid <- function(base = ABSENCE_BASE, max_absence = ABSENCE_MAX) {
  added <- unique(round(c(0, exp(seq(log(1), log(max_absence), length.out = 80)))))
  data.frame(a = base$a, b = base$b, c = base$c, d = added, added = added,
             n = base$a + base$b + base$c + added)
}

## Discordância: n e a ficam fixos, e a discordância s = b + c varia em magnitude e em
## repartição entre b e c, com d absorvendo o resto. Duas perguntas de uma vez.
##
## Toda medida do registro é simétrica em b e c, o que não é o mesmo que ser indiferente
## à repartição: Jaccard e Sokal-Michener dependem apenas da soma, enquanto Ochiai e
## Sokal-Sneath V dependem do produto das marginais e por isso respondem ao
## desbalanceamento entre os dois rótulos.
DISAGREEMENT_N <- 1000
DISAGREEMENT_A <- 50
DISAGREEMENT_TOTALS <- c(50, 100, 200, 400)

disagreement_grid <- function(n = DISAGREEMENT_N, a = DISAGREEMENT_A,
                              totals = DISAGREEMENT_TOTALS) {
  grid <- expand.grid(split = seq(0, 0.5, length.out = 51), s = totals,
                      KEEP.OUT.ATTRS = FALSE)
  grid$a <- a
  grid$b <- grid$s * grid$split
  grid$c <- grid$s * (1 - grid$split)
  grid$d <- n - a - grid$s
  grid$n <- n
  grid[grid$d >= 0, , drop = FALSE]
}

## Coocorrência pura: n e as duas frequências marginais ficam fixos, e só a varia, dentro
## dos limites de Fréchet max(0, r + s - n) e min(r, s). Fora desse intervalo não existe
## tabela de contingência com essas marginais.
##
## É a forma mais limpa da pergunta "qual o impacto de considerar apenas a coocorrência":
## como as marginais não se mexem, b, c e d ficam determinados por a, e toda variação de
## qualquer medida na curva é resposta a a e a mais nada. Se duas medidas produzem curvas
## monótonas nesse eixo, elas ordenam esses pares de forma idêntica, e a diferença entre
## elas só pode aparecer quando as marginais mudam.
COOCCURRENCE_N <- 1000
COOCCURRENCE_FREQUENCIES <- c(0.05, 0.20, 0.50)

cooccurrence_grid <- function(n = COOCCURRENCE_N, frequencies = COOCCURRENCE_FREQUENCIES,
                              steps = 60) {
  pairs <- expand.grid(p_i = frequencies, p_j = frequencies, KEEP.OUT.ATTRS = FALSE)
  pairs <- pairs[pairs$p_i <= pairs$p_j, , drop = FALSE]

  grid <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(k) {
    r <- n * pairs$p_i[k]
    s <- n * pairs$p_j[k]
    a <- seq(max(0, r + s - n), min(r, s), length.out = steps)
    data.frame(p_i = pairs$p_i[k], p_j = pairs$p_j[k], a = a,
               ## a coocorrência como fração do máximo possível, para as curvas de
               ## marginais diferentes ficarem no mesmo eixo
               a_relative = if (min(r, s) > 0) a / min(r, s) else 0,
               marginals = paste0(formatC(pairs$p_i[k], format = "f", digits = 2,
                                          decimal.mark = ","), " e ",
                                  formatC(pairs$p_j[k], format = "f", digits = 2,
                                          decimal.mark = ",")),
               stringsAsFactors = FALSE)
  }))
  grid_contingency(grid, n)
}
