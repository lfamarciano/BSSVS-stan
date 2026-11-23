source("generate_BSSVS_data.r")
true.p <- c(0, 1, 0, 1, 1, 1)
which(true.p == 1)
K <- length(true.p)
simu_data <- generate_BSSVS_data(
  n = 500, K = K, block_size = 2, rho = 0.0,
  p_inc = true.p, seed = 666
)
pairs(simu_data$X) # plota os preditores um contra o outro
ols <- lm(simu_data$Y ~ simu_data$X) # mle só pra ver ser da bom
summary(ols)
c(1.5, simu_data$true.betas * true.p) # gabarito do vertor de coeficientes

######################
library(cmdstanr)
options(mc.cores = 4)

probZero <- 1 / 2 #
Q <- 1 - ((probZero)^(1 / simu_data$P)) #
source("beta_elicitator.r")
probPars <- elicit_beta_mean_cv(m0 = Q, cv = 1) ## elicit a prior with mean Q and coefficient of variation 1
# curve(dbeta(x, probPars$a, probPars$b), ylab = "density", xlab = expression(p[i]), main = "Probability of inclusion") # o que está sendo plotado? o que é dbeta?
BSSVS.data <- list(
  N = length(simu_data$Y), # cria uma lista com todos os dados que o modelo BSSVS_linear_regression pede de entrada
  Y = simu_data$Y,
  X = simu_data$X,
  P = simu_data$P,
  tau = rep(0.1, simu_data$P),
  c = rep(100, simu_data$P),
  a_p = probPars$a,
  b_p = probPars$b
)

marg_BSSVS.model <- cmdstan_model("stan/BSSVS_LR_normal_mixture.stan")
system.time(
  MAP <- marg_BSSVS.model$optimize(data = BSSVS.data)
)
system.time(
  marg_BSSVS.posterior <- marg_BSSVS.model$sample(
    data = BSSVS.data,
    parallel_chains = 4,
    adapt_delta = 0.95,
    max_treedepth = 10
  )
)
marg_BSSVS.posterior$print(c("p", "beta", "alpha", "sigma_Y", "gamma"), max_rows = 100)
marg_BSSVS.posterior$cmdstan_diagnose()

beta.hat <- colMeans(marg_BSSVS.posterior$draws("beta", format = "draws_matrix"))

p.hat <- colMeans(marg_BSSVS.posterior$draws("p", format = "draws_matrix"))

getBF <- function(p, q = .5) {
  (p * (1 - q)) / (q * (1 - p))
}
bf_p <- sapply(p.hat, getBF, q = Q) ## weird Bayes factors

# Extrai as amostras dos indicadores gamma (matriz: iterações x P)
gammas <- marg_BSSVS.posterior$draws("gamma", format = "draws_matrix")

# Converte cada linha (iteração) em uma string para representar o "modelo"
models <- apply(gammas, 1, paste, collapse = "-")

# Modelo mais frequente (moda)
best_model_str <- names(which.max(table(models)))
best_model_vec <- as.numeric(strsplit(best_model_str, "-")[[1]])
best_model_indices <- which(best_model_vec == 1)

# Comparação com a verdade
cat("=======================================================\n")
cat("Modelo mais provável a posteriori:", best_model_str, "\n")
cat("Preditores incluídos:", best_model_indices, "\n")
cat("Preditores verdadeiros:", simu_data$included, "\n")
cbind(
  True = simu_data$true.betas[simu_data$included],
  Estimated = beta.hat[simu_data$included]
)

cat("Top 10 modelos mais prováveis a posteriori:\n")
print(sort(table(models), decreasing = TRUE)[1:min(10, length(unique(models)))])

gamma_mean <- colMeans(gammas)
cat("Probabilidades posteriores de inclusão:\n")
print(data.frame(
  predictor = 1:simu_data$P,
  true = true.p,
  p_hat = p.hat,
  gamma_avg = gamma_mean,
  bayes_factor_p = bf_p,
  true_beta_mean = simu_data$true.betas * true.p,
  beta_hat = beta.hat
))

# --- Gerar Gráfico BSSVS ---
source("plot_bssvs.r")
pred_names <- colnames(simu_data$X) # ou paste0("X", 1:simu_data$P)
res_plot <- plot_bssvs(
  predictor_names = pred_names,
  betas = marg_BSSVS.posterior$draws("beta", format = "draws_matrix"),
  gammas = marg_BSSVS.posterior$draws("gamma", format = "draws_matrix"),
  prior_prob = Q, # probabilidade a priori de inclusão (ou prob_zero = 0.5)
  BFs = c(3, 50), # linhas de corte de evidência substancial e decisiva
  title = "BSSVS - Mistura de Normais (Normal Mixture)",
  export = TRUE, # TRUE para gerar PDF/PNG pronto para o LaTeX do TCC
  file_name = "bssvs_normal_mixture_plot",
  file_format = "pdf"
)
# Tabela consolidada com PIP, Bayes Factors e estimativas condicionais
print(res_plot$summary)
