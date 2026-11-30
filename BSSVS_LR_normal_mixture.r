source("utils/generate_BSSVS_data.r")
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

source("utils/plot_bssvs.r")
prior_options <- c("independent", "uniform", "size")
prior <- match.arg(Sys.getenv("BSSVS_PRIOR", "independent"), prior_options)
prior_values <- numeric(0) # Vazio usa o padrão do Stan. Preencha com q ou w para personalizar.
BSSVS.data <- list(
  N = length(simu_data$Y), # cria uma lista com todos os dados que o modelo BSSVS_linear_regression pede de entrada
  Y = simu_data$Y,
  X = simu_data$X,
  P = simu_data$P,
  tau = rep(0.1, simu_data$P),
  c = rep(100, simu_data$P),
  prior_type = match(prior, prior_options),
  n_prior_values = length(prior_values),
  prior_values = as.array(prior_values)
)

marg_BSSVS.model <- cmdstan_model("Stan/BSSVS_LR_normal_mixture.stan")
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
marg_BSSVS.posterior$print(c("beta", "alpha", "sigma_Y", "gamma"), max_rows = 100)
marg_BSSVS.posterior$cmdstan_diagnose()

beta.hat <- colMeans(marg_BSSVS.posterior$draws("beta", format = "draws_matrix"))

prior_inclusion <- as.numeric(marg_BSSVS.posterior$draws("prior_inclusion", format = "draws_matrix")[1, ])
# Colunas da matriz: exclusão (gamma = 0) e inclusão (gamma = 1).
gamma_draws <- marg_BSSVS.posterior$draws("gamma_prob", format = "draws_matrix")
gamma_prob <- matrix(colMeans(gamma_draws), ncol = 2)
bf_gamma <- inclusion_bayes_factor(gamma_prob, prior_inclusion)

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

cat("Probabilidades posteriores de inclusão:\n")
print(data.frame(
  predictor = 1:simu_data$P,
  true = true.p,
  prior_inclusion = prior_inclusion,
  posterior_inclusion = gamma_prob[, 2],
  bayes_factor = bf_gamma,
  true_beta_mean = simu_data$true.betas * true.p,
  beta_hat = beta.hat
))

# --- Gerar Gráfico BSSVS ---
pred_names <- colnames(simu_data$X) # ou paste0("X", 1:simu_data$P)
res_plot <- plot_bssvs(
  predictor_names = pred_names,
  betas = marg_BSSVS.posterior$draws("beta", format = "draws_matrix"),
  gammas = gammas,
  prior_prob = prior_inclusion,
  gamma_prob = gamma_prob,
  BFs = c(3, 50), # linhas de corte de evidência substancial e decisiva
  title = "BSSVS - Mistura de Normais (Normal Mixture)",
  export = TRUE, # TRUE para gerar PDF/PNG pronto para o LaTeX do TCC
  file_name = "bssvs_normal_mixture_plot",
  file_format = "pdf"
)
# Tabela consolidada com PIP, Bayes Factors e estimativas condicionais
print(res_plot$summary)
