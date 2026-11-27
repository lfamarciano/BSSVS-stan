# George e McCulloch (1993), exemplo 4.1 e Tabela 1.
source("experimentos/george_mcculloch_1993/comum.R", encoding = "UTF-8")
config <- iniciar_experimento("4_1", seed_dados = 19930401L, amostras = 5000L)

beta_real <- c(0, 0, 0, 1, 1.2)
X <- matrix(rnorm(60L * 5L), 60L, 5L, dimnames = list(NULL, paste0("X", 1:5)))
y <- drop(X %*% beta_real) + rnorm(nrow(X), sd = 2.5)

# O segundo problema conserva y e troca X3 por uma variável próxima de X5.
X2 <- X
X2[, 3L] <- X[, 5L] + 0.15 * rnorm(nrow(X))
problemas <- list(X, X2)
metodos <- c("normal_mixture", "models_mixture_optimized", "models_mixture_optimized_map_rect")
salvar_csv(rbind(data.frame(problema = 1L, Y = y, X), data.frame(problema = 2L, Y = y, X2)),
           file.path(config$pasta, "dados.csv"))

referencias <- list(
  data.frame(variaveis_artigo = c("5", "4 5", "2 5", "2 4 5"),
             modelo = c("g00001", "g00011", "g01001", "g01011"),
             proporcao_artigo = c(.258, .242, .070, .055)),
  data.frame(variaveis_artigo = c("3", "5", "3 4", "4 5"),
             modelo = c("g00100", "g00001", "g00110", "g00011"),
             proporcao_artigo = c(.146, .123, .098, .086))
)

ajustes <- comparacoes <- list()
for (i in seq_along(problemas)) {
  X <- problemas[[i]]
  for (metodo in metodos) {
    message("Problema ", i, " / ", metodo)
    normal <- metodo == "normal_mixture"
    # As duas variantes enumerativas usam a mesma semente.
    ajuste <- ajustar(X, y, beta_real, metodo, config,
                      seed_mcmc = 4100L + 10L * i + if (normal) 1L else 2L,
                      tau = 0.33, c_slab = 10)
    tabela <- comparar_modelos(referencias[[i]], ajuste$modelos, config$amostras)
    chave <- paste(i, metodo, sep = "_")
    comparacoes[[chave]] <- data.frame(problema = i, metodo,
                                       cor_X3_X5 = cor(X[, 3], X[, 5]), tabela)
    ajuste$modelos$metodo <- ajuste$variaveis$metodo <- metodo
    ajustes[[chave]] <- lapply(ajuste, function(tabela) data.frame(problema = i, tabela))
  }
  salvar_ajustes(ajustes, config$pasta)
  salvar_csv(do.call(rbind, comparacoes), file.path(config$pasta, "tabela_1.csv"))
}
