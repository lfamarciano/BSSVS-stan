# Execute da raiz do repositório.
source("experimentos/diabetes/dados/diabetes_data.r", encoding = "UTF-8")
source("experimentos/diabetes/plotar.R", encoding = "UTF-8")

arquivos_stan <- c(mistura_de_normais = "Stan/BSSVS_LR_normal_mixture.stan",
                   mistura_de_modelos = "Stan/BSSVS_LR_models_mixture_optimized.stan")

prioris_diabetes <- function(P) {
  m <- 0:P
  q <- 1 - 2^(-1 / P)
  # Como r^0 = 1, um total de 2 dá metade da massa ao modelo vazio.
  r <- uniroot(function(r) sum(r^m) - 2, c(0, 1), tol = 1e-13)$root
  w <- r^m / sum(r^m)
  list(
    uniforme = list(tipo = 2L, entrada = numeric(), pesos = dbinom(m, P, 0.5)),
    independente = list(tipo = 1L, entrada = numeric(), pesos = dbinom(m, P, q)),
    tamanho_uniforme = list(tipo = 3L, entrada = numeric(), pesos = rep(1 / (P + 1), P + 1)),
    tamanho_parcimonioso = list(tipo = 3L, entrada = w, pesos = w)
  )
}

preparar_diabetes <- function(semente) {
  diabetes <- carregar_diabetes(escala_y = 10)
  X <- diabetes$X
  Y <- diabetes$Y
  P <- ncol(X)
  variaveis <- colnames(X)
  indicadores <- as.matrix(expand.grid(rep(list(0:1), P)))
  colnames(indicadores) <- variaveis
  tamanho <- rowSums(indicadores)
  subconjuntos <- apply(indicadores, 1, function(g) paste(variaveis[g == 1L], collapse = " + "))
  subconjuntos[tamanho == 0L] <- "(vazio)"

  mq <- summary(lm(Y ~ X))
  # Calibração semiautomática de George e McCulloch (1993), razão 1 e c = 5.
  tau <- unname(mq$coefficients[-1, "Std. Error"])
  set.seed(semente)
  iniciais <- lapply(seq_len(4L), function(i) {
    list(alpha = unname(mq$coefficients[1, "Estimate"]) + rnorm(1, sd = 0.2),
         beta = unname(mq$coefficients[-1, "Estimate"]) + rnorm(P, sd = tau),
         sigma_Y = mq$sigma * exp(rnorm(1, sd = 0.1)))
  })

  list(stan = list(N = nrow(X), P = P, X = unname(X), Y = Y),
       indicadores = indicadores, tamanho = tamanho,
       gamma = paste0("g", apply(indicadores, 1, paste0, collapse = "")),
       subconjuntos = subconjuntos, tau = tau, c = rep(5, P),
       escala_y = diabetes$escala_y, iniciais = iniciais, semente = semente)
}

ajustar_configuracao <- function(modelo, metodo, nome_priori, priori, dados, iter_sampling) {
  message(metodo, " / ", nome_priori)
  normal <- metodo == "mistura_de_normais"
  n_cadeias <- 4L
  ind <- dados$indicadores
  P <- ncol(ind)
  extras <- if (normal) list(tau = dados$tau, c = dados$c) else
    list(K = nrow(ind), indicators = unname(ind))
  dados_stan <- c(dados$stan, extras, list(prior_type = priori$tipo,
    n_prior_values = length(priori$entrada), prior_values = as.array(priori$entrada)))

  fit <- modelo$sample(data = dados_stan, seed = dados$semente,
    chains = n_cadeias, parallel_chains = n_cadeias, iter_warmup = 1000L, iter_sampling = iter_sampling,
    metric = "dense_e", adapt_delta = 0.95, max_treedepth = 12L, init = dados$iniciais,
    output_basename = paste(metodo, nome_priori, sep = "_"),
    save_cmdstan_config = TRUE, sig_figs = 12L, refresh = 500L)
  stopifnot(all(fit$return_codes() == 0L))
  draws <- function(v) as.matrix(fit$draws(v, format = "draws_matrix"))
  beta <- draws("beta")

  if (normal) {
    log_razao <- vapply(seq_len(P), function(j) {
      dnorm(beta[, j], sd = dados$c[j] * dados$tau[j], log = TRUE) -
        dnorm(beta[, j], sd = dados$tau[j], log = TRUE)
    }, numeric(nrow(beta)))
    # A densidade da normal estreita comum aos subconjuntos cancela na normalização.
    log_prior <- log(priori$pesos[dados$tamanho + 1L]) - lchoose(P, dados$tamanho)
    log_pesos <- sweep(log_razao %*% t(ind), 2L, log_prior, "+")
    gammas <- draws("gamma")
  } else {
    log_pesos <- draws("lp")
    gammas <- ind[as.integer(draws("model_index")), , drop = FALSE]
  }

  pesos <- exp(log_pesos - matrixStats::rowLogSumExps(log_pesos))
  prob <- colMeans(pesos)
  pip <- drop(crossprod(ind, prob))
  pip_stan <- draws(paste0("gamma_prob[", seq_len(P), ",2]"))
  stopifnot(abs(sum(prob) - 1) < 1e-8, max(abs(pip - colMeans(pip_stan))) < 1e-8)

  # Os sorteios do draws_matrix vêm agrupados por cadeia.
  mcse <- function(x) posterior::mcse_mean(matrix(x, ncol = n_cadeias))
  top <- order(prob, decreasing = TRUE)[1:2]
  diferenca <- pesos[, top[1]] - pesos[, top[2]]
  rm(log_pesos, pesos)

  resumo <- fit$summary(variables = c("alpha", "beta", "sigma_Y", "gamma_prob"))
  diag <- fit$diagnostic_summary(quiet = TRUE)
  colnames(beta) <- colnames(ind)

  list(
    modelos = data.frame(metodo, priori = nome_priori, gamma = dados$gamma,
                         subconjunto = dados$subconjuntos, prob_posterior = prob),
    pip = data.frame(metodo, priori = nome_priori, variavel = colnames(ind), pip),
    diagnosticos = data.frame(metodo, priori = nome_priori,
      amostras_por_cadeia = iter_sampling, rhat_max = max(resumo$rhat, na.rm = TRUE),
      ess_bulk_min = min(resumo$ess_bulk, na.rm = TRUE), divergencias = sum(diag$num_divergent),
      limite_profundidade = sum(diag$num_max_treedepth),
      maior_mcse_pip = max(apply(pip_stan, 2L, mcse), na.rm = TRUE),
      diferenca_top2 = mean(diferenca), mcse_diferenca_top2 = mcse(diferenca)),
    plot = list(beta = beta * dados$escala_y, gamma = gammas,
      prior_prob = as.numeric(draws("prior_inclusion")[1, ]),
      gamma_prob = cbind(drop(crossprod(1 - ind, prob)), pip),
      titulo = paste("Diabetes", rotulos_metodos[[metodo]], rotulos_prioris[[nome_priori]], sep = " — "))
  )
}

executar <- function(pasta = pasta_diabetes, iter_sampling = NULL) {
  if (!is.null(iter_sampling)) {
    stopifnot(length(iter_sampling) == 1L, is.finite(iter_sampling),
              iter_sampling >= 4, iter_sampling == floor(iter_sampling))
  }
  dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
  dados <- preparar_diabetes(semente = 26783L)
  prioris <- prioris_diabetes(dados$stan$P)
  fontes <- c("experimentos/diabetes/ajustar.R", "experimentos/diabetes/dados/diabetes_data.r")
  amostras_extras <- c(mistura_de_modelos_independente = 16000L)
  ajustes <- list()
  for (metodo in names(arquivos_stan)) {
    fonte <- arquivos_stan[[metodo]]
    modelo <- cmdstanr::cmdstan_model(fonte, stanc_options = list("O1"))
    hashes <- unname(tools::md5sum(c(fonte, fontes)))
    for (priori in names(prioris)) {
      chave <- paste(metodo, priori, sep = "_")
      n <- 4000L
      if (chave %in% names(amostras_extras)) n <- amostras_extras[[chave]]
      if (!is.null(iter_sampling)) n <- iter_sampling
      assinatura <- c(n, hashes)
      arquivo <- file.path(pasta, paste0(chave, ".tmp.rds"))
      ajuste <- if (file.exists(arquivo)) readRDS(arquivo)
      if (!identical(attr(ajuste, "assinatura"), assinatura)) {
        ajuste <- ajustar_configuracao(modelo, metodo, priori, prioris[[priori]], dados, n)
        attr(ajuste, "assinatura") <- assinatura
        temporario <- paste0(arquivo, ".novo")
        saveRDS(ajuste, temporario)
        if (!file.rename(temporario, arquivo)) stop("Erro ao salvar ", arquivo)
      }
      ajustes[[chave]] <- ajuste
    }
  }

  unir <- function(campo) do.call(rbind, lapply(ajustes, "[[", campo))
  probs <- unir("modelos")
  probs <- probs[order(probs$metodo, probs$priori, -probs$prob_posterior), ]
  write.csv(probs, file.path(pasta, "probabilidades_modelos.csv"), row.names = FALSE)
  write.csv(unir("pip"), file.path(pasta, "pip.csv"), row.names = FALSE)
  write.csv(unir("diagnosticos"), file.path(pasta, "diagnosticos.csv"), row.names = FALSE)
  saveRDS(lapply(ajustes, "[[", "plot"), file.path(pasta, "amostras_plot.rds"))
  plotar_diabetes(pasta)
  unlink(file.path(pasta, paste0(names(ajustes), ".tmp.rds")))
  invisible(pasta)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) stop("Uso: Rscript ajustar.R [PASTA [AMOSTRAS_POR_CADEIA]]")
  executar(if (length(args)) args[1] else pasta_diabetes,
          if (length(args) == 2L) as.numeric(args[2]))
}

