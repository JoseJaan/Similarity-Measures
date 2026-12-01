## Tabela de contingência 2x2 para todos os pares de rótulos.
##
## Convenção da literatura (CHOI; CHA; TAPPERT, 2010):
##   a[i,j] = i = 1 e j = 1      b[i,j] = i = 1 e j = 0
##   c[i,j] = i = 0 e j = 1      d[i,j] = i = 0 e j = 0
##
## Os produtos matriciais herdam de M os nomes dos rótulos nas duas dimensões.

compute_contingency <- function(M) {
  Mc <- 1 - M
  ma <- t(M) %*% M
  mb <- t(M) %*% Mc
  mc <- t(Mc) %*% M
  md <- t(Mc) %*% Mc
  list(a = ma, b = mb, c = mc, d = md, n = ma + mb + mc + md)
}

validate_contingency <- function(ct, n_instances, positives = NULL, tolerance = 1e-9) {
  checks <- c(
    "a + b + c + d difere do numero de instancias" =
      any(abs(ct$n - n_instances) > tolerance),
    "matriz a nao e simetrica" = any(abs(ct$a - t(ct$a)) > tolerance),
    "matriz d nao e simetrica" = any(abs(ct$d - t(ct$d)) > tolerance),
    "matriz b nao e a transposta de c" = any(abs(ct$b - t(ct$c)) > tolerance),
    "diagonal de a difere da contagem de positivos por rotulo" =
      !is.null(positives) && any(abs(diag(ct$a) - positives) > tolerance)
  )
  names(checks)[checks]
}

## Cada par de rótulos aparece uma única vez, com i < j. A diagonal fica de fora porque
## a maioria das medidas vale 1 ali, e o triângulo inferior porque as medidas usadas são
## simétricas em b e c, de modo que a[i,j] e a[j,i] dariam o mesmo valor.
contingency_pairs <- function(ct, names_) {
  idx <- which(upper.tri(ct$a), arr.ind = TRUE, useNames = FALSE)
  data.frame(i = idx[, 1],
             j = idx[, 2],
             label_i = names_[idx[, 1]],
             label_j = names_[idx[, 2]],
             a = ct$a[idx],
             b = ct$b[idx],
             c = ct$c[idx],
             d = ct$d[idx],
             n = ct$n[idx],
             stringsAsFactors = FALSE)
}
