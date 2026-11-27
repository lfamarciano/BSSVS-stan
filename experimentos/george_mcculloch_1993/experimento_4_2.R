# George e McCulloch (1993), exemplo 4.2, Tabela 2 e Figura 2.
source("experimentos/george_mcculloch_1993/comum.R", encoding = "UTF-8")
config <- iniciar_experimento("4_2", seed_dados = 19930402L, amostras = 30000L)

n <- 120L
P <- 60L
X <- sweep(matrix(rnorm(n * P), n, P), 1L, rnorm(n), "+")
colnames(X) <- paste0("X", seq_len(P))
beta_real <- rep(0:3, each = 15L)
y <- drop(X %*% beta_real) + rnorm(n, sd = 2)
salvar_csv(data.frame(Y = y, X), file.path(config$pasta, "dados.csv"))

# A calibração usa o erro-padrão do MQO na equação geradora sem intercepto.
ep <- unname(coef(summary(lm(y ~ X - 1)))[, "Std. Error"])
calibracoes <- data.frame(razao = c(1, 1, 10, 10), c = c(5, 10, 100, 500),
                          visitados_artigo = c(25723L, 22468L, 5071L, 1901L),
                          uma_vez_artigo = c(23384L, 19390L, 2171L, 511L))
# A Tabela 2 identifica cada modelo pelos índices que diferem da seleção verdadeira.
erros_artigo <- list(c("", "3", "30", "14", "11"),
                     c("16 20 26 30", "17 20 26 30", "16 30", "30", "16 26 30"),
                     c("", "30", "14", "16 30", "3"),
                     c("17 20 26 30", "17 20 22 26 30", "17 19 20 22 26 30",
                       "17 19 20 26 30", "16 20 26 30"))
freq_artigo <- list(c(51, 28, 26, 25, 21), c(57, 53, 53, 52, 49),
                    c(2457, 770, 755, 411, 406), c(2845, 2109, 1407, 761, 745))

gamma_real <- beta_real != 0
modelo_artigo <- function(erros) {
  indices <- scan(text = erros, what = integer(), quiet = TRUE)
  gamma <- gamma_real
  gamma[indices] <- !gamma[indices]
  id_modelo(gamma)
}
erros_modelo <- function(id) {
  gamma <- strsplit(sub("^g", "", id), "")[[1]] == "1"
  paste(which(gamma != gamma_real), collapse = " ")
}

ajustes <- comparacoes <- melhores <- list()
for (i in seq_len(nrow(calibracoes))) {
  cal <- calibracoes[i, ]
  message("Calibração (", cal$razao, ", ", cal$c, ")")
  # A mistura de modelos exigiria listar os 2^60 subconjuntos.
  ajuste <- ajustar(X, y, beta_real, "normal_mixture", config, seed_mcmc = 4200L + i,
                    tau = ep / cal$razao, c_slab = cal$c)
  referencia <- data.frame(razao = cal$razao, c = cal$c, ordem_artigo = 1:5,
                           erros_artigo = erros_artigo[[i]],
                           modelo = vapply(erros_artigo[[i]], modelo_artigo, character(1)),
                           visitas_artigo = freq_artigo[[i]],
                           proporcao_artigo = freq_artigo[[i]] / 30000)
  comparacoes[[i]] <- comparar_modelos(referencia, ajuste$modelos, config$amostras)

  top <- head(ajuste$modelos, 5)
  melhores[[i]] <- data.frame(razao = cal$razao, c = cal$c, top,
                              escolhas_erradas = vapply(top$modelo, erros_modelo, character(1)))
  ajuste$resumo <- cbind(cal, ajuste$resumo)
  ajuste$variaveis$razao <- cal$razao
  ajuste$modelos$razao <- cal$razao
  ajuste$modelos$c <- cal$c
  ajustes[[i]] <- ajuste

  salvar_ajustes(ajustes, config$pasta)
  salvar_csv(do.call(rbind, comparacoes), file.path(config$pasta, "tabela_2.csv"))
  salvar_csv(do.call(rbind, melhores), file.path(config$pasta, "top5_stan.csv"))
}

grDevices::pdf(file.path(config$pasta, "figura_2.pdf"), width = 8, height = 6)
par(mfrow = c(2, 2), mar = c(4, 4.5, 2, 1))
for (i in seq_along(ajustes)) {
  plot(sort(ajustes[[i]]$modelos$visitas), pch = 16, cex = 0.35,
       xlab = "Modelos visitados (ordem de frequência)", ylab = "Visitas",
       main = sprintf("(%d, %d)", calibracoes$razao[i], calibracoes$c[i]))
}
invisible(dev.off())
