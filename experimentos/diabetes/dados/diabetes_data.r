carregar_diabetes <- function(escala_y = 100) {
  base <- new.env()
  data("diabetes", package = "FWDselect", envir = base)
  dados <- base$diabetes
  stopifnot(is.data.frame(dados), all(vapply(dados, is.numeric, logical(1))),
            all(is.finite(as.matrix(dados))), "y" %in% names(dados))
  preditores <- dados[setdiff(names(dados), "y")]
  # Um ponto no eixo dos coeficientes é uma mudança de um desvio-padrão do preditor.
  X <- scale(preditores)
  list(dados = dados, X = X, Y = dados$y / escala_y, escala_y = escala_y)
}
