source("utils/generate_BSSVS_data.r")
true.p <- c(0, 1, 0, 1, 1, 1)
which(true.p == 1)
K <- length(true.p)
simu_data <- generate_BSSVS_data(
  n = 500, K = K, block_size = 2, rho = 0.0,
  p_inc = true.p, seed = 666
)
# pairs(simu_data$X)
ols <- lm(simu_data$Y ~ simu_data$X)
summary(ols)
c(1.5, simu_data$true.betas * true.p)

######################
library(cmdstanr)
options(mc.cores = 4)

source("utils/plot_bssvs.r")
prior_options <- c("independent", "uniform", "size")
prior <- match.arg(Sys.getenv("BSSVS_PRIOR", "independent"), prior_options)
prior_values <- numeric(0) # Vazio usa o padrão do Stan. Preencha com q ou w para personalizar.
Ind <- as.matrix(
  expand.grid(replicate(simu_data$P, 0:1, simplify = FALSE))
)
storage.mode(Ind) <- "integer"
BSSVS.data <- list(
  N = length(simu_data$Y),
  P = simu_data$P,
  Y = simu_data$Y,
  X = simu_data$X,
  indicators = Ind,
  K = nrow(Ind),
  prior_type = match(prior, prior_options),
  n_prior_values = length(prior_values),
  prior_values = as.array(prior_values)
)

marg_mixture.model <- cmdstan_model("Stan/BSSVS_LR_models_mixture.stan")
# system.time(
#   MAP <- marg_mixture.model$optimize(data = BSSVS.data, init=0)
# )
# Chain 1 Optimization terminated with error:
# Chain 1   Line search failed to achieve a sufficient decrease, no more progress can be made
# Warning: Fitting finished unexpectedly! Use the $output() method for more information.
system.time(
  marg_mixture.posterior <- marg_mixture.model$sample(
    data = BSSVS.data,
    parallel_chains = 4,
    adapt_delta = 0.95,
    max_treedepth = 10
  )
)
# monitor(marg_mixture.posterior)
marg_mixture.posterior$print(c("beta", "alpha", "sigma_Y", "model_index"), max_rows = 100)
marg_mixture.posterior$cmdstan_diagnose()

beta.hat <- colMeans(marg_mixture.posterior$draws("beta", format = "draws_matrix"))

prior_inclusion <- as.numeric(marg_mixture.posterior$draws("prior_inclusion", format = "draws_matrix")[1, ])
# Colunas da matriz: exclusão (gamma = 0) e inclusão (gamma = 1).
gamma_draws <- marg_mixture.posterior$draws("gamma_prob", format = "draws_matrix")
gamma_prob <- matrix(colMeans(gamma_draws), ncol = 2)
bf_gamma <- inclusion_bayes_factor(gamma_prob, prior_inclusion)

models <- as.vector(marg_mixture.posterior$draws("model_index", format = "draws_matrix"))
model_probs <- prop.table(table(models))
best_model <- as.integer(names(which.max(model_probs)))
best_model_indices <- which(BSSVS.data$indicators[best_model, ] == 1)

cat("=======================================================\n")
cat("Modelo mais provável a posteriori:", BSSVS.data$indicators[best_model, ], "\n")
cat("Preditores incluídos:", best_model_indices, "\n")
cat("Preditores verdadeiros:", simu_data$included, "\n")

cat("Top 10 modelos mais prováveis a posteriori:\n")
top_models <- sort(model_probs, decreasing = TRUE)[
  1:min(10, length(unique(models)))
]
top_models_df <- data.frame(
  model = sapply(names(top_models), function(i) {
    paste(Ind[as.integer(i), ], collapse = "-")
  }),
  probability = as.numeric(top_models)
)
print(top_models_df)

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
# Extrai os modelos amostrados e reconstrói a matriz binária gamma (iterações x P)
gammas <- BSSVS.data$indicators[models, , drop = FALSE]
betas <- marg_mixture.posterior$draws("beta", format = "draws_matrix")
pred_names <- colnames(simu_data$X)
res_plot <- plot_bssvs(
  predictor_names = pred_names,
  betas = betas,
  gammas = gammas,
  prior_prob = prior_inclusion,
  gamma_prob = gamma_prob,
  BFs = c(3, 50),
  title = "BSSVS - Mistura de Modelos (Models Mixture)",
  export = TRUE,
  file_name = "bssvs_models_mixture_plot",
  file_format = "pdf"
)
# Imprime o resumo numérico com PIP, BF e Betas Condicionais
print(res_plot$summary)
