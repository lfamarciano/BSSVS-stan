source("generate_BSSVS_data.r")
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

probZero <- 1 / 2
Q <- 1 - ((probZero)^(1 / simu_data$P))
source("beta_elicitator.r")
probPars <- elicit_beta_mean_cv(m0 = Q, cv = 1) ## elicit a prior with mean Q and coefficient of variation 1.
# curve(dbeta(x, probPars$a, probPars$b), ylab = "density", xlab = expression(p[i]), main = "Probability of inclusion")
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
  a_p = probPars$a,
  b_p = probPars$b
)

marg_mixture.model <- cmdstan_model(
  "stan/BSSVS_LR_models_mixture_optimized.stan",
  cpp_options = list(stan_threads = TRUE)
)
# system.time(
#   MAP <- marg_mixture.model$optimize(data = BSSVS.data, init=0)
# )
# Chain 1 Optimization terminated with error:
# Chain 1   Line search failed to achieve a sufficient decrease, no more progress can be made
# Warning: Fitting finished unexpectedly! Use the $output() method for more information.
system.time(
  marg_mixture.posterior <- marg_mixture.model$sample(
    data = BSSVS.data,
    chains = 4,
    parallel_chains = 4,
    threads_per_chain = 2,
    adapt_delta = 0.95,
    max_treedepth = 10
  )
)
# monitor(marg_mixture.posterior)
marg_mixture.posterior$print(c("p", "beta", "alpha", "sigma_Y", "model_index"), max_rows = 100)
marg_mixture.posterior$cmdstan_diagnose()

beta.hat <- colMeans(marg_mixture.posterior$draws("beta", format = "draws_matrix"))

p.hat <- colMeans(marg_mixture.posterior$draws("p", format = "draws_matrix"))

getBF <- function(p, q = .5) {
  (p * (1 - q)) / (q * (1 - p))
}
bf_p <- sapply(p.hat, getBF, q = Q) ## weird Bayes factors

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
gamma_mean <- sapply(1:simu_data$P, function(j) {
  mean(BSSVS.data$indicators[models, j] == 1)
})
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
# Extrai os modelos amostrados e reconstrói a matriz binária gamma (iterações x P)
models <- as.vector(marg_mixture.posterior$draws("model_index", format = "draws_matrix"))
gammas <- BSSVS.data$indicators[models, ]
betas <- marg_mixture.posterior$draws("beta", format = "draws_matrix")
pred_names <- colnames(simu_data$X)
res_plot <- plot_bssvs(
  predictor_names = pred_names,
  betas = betas,
  gammas = gammas,
  prior_prob = Q,
  BFs = c(3, 50),
  title = "BSSVS - Mistura de Modelos (Models Mixture)",
  export = TRUE,
  file_name = "bssvs_models_mixture_plot",
  file_format = "pdf"
)
# Imprime o resumo numérico com PIP, BF e Betas Condicionais
print(res_plot$summary)
