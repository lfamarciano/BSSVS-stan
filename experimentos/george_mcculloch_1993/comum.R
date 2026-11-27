source("utils/plot_bssvs.r", encoding = "UTF-8")

salvar_csv <- function(tabela, arquivo) {
  write.csv(tabela, arquivo, row.names = FALSE, fileEncoding = "UTF-8")
}

iniciar_experimento <- function(exemplo, seed_dados, amostras) {
  inteiro <- function(nome, padrao) {
    x <- suppressWarnings(as.numeric(Sys.getenv(nome, as.character(padrao))))
    if (!is.finite(x) || x < 1 || x > .Machine$integer.max || x != floor(x)) {
      stop("Informe um inteiro positivo em ", nome)
    }
    as.integer(x)
  }

  config <- list(seed_dados = inteiro("GM93_SEED", seed_dados), cadeias = 4L,
                 warmup = inteiro("GM93_WARMUP", 1000L),
                 amostras = inteiro("GM93_AMOSTRAS", amostras),
                 adapt_delta = 0.95, max_treedepth = 12L)
  if (config$amostras %% config$cadeias != 0L) {
    stop("GM93_AMOSTRAS deve ser divisível pelas quatro cadeias.")
  }

  base <- Sys.getenv("GM93_RESULTADOS", "experimentos/george_mcculloch_1993/resultados")
  dir.create(base, recursive = TRUE, showWarnings = FALSE)
  pasta <- tempfile(paste0(exemplo, "_"), tmpdir = base)
  if (!dir.create(pasta)) stop("Falha ao criar ", pasta)
  message("Resultados em ", normalizePath(pasta, winslash = "/"))

  salvar_csv(as.data.frame(config), file.path(pasta, "configuracao.csv"))
  writeLines(c(paste("CmdStan", cmdstanr::cmdstan_version()), capture.output(sessionInfo())),
             file.path(pasta, "ambiente.txt"))
  set.seed(config$seed_dados)
  c(config, list(pasta = pasta))
}

# O prefixo mantém os zeros iniciais do vetor de indicadores no CSV.
id_modelo <- function(gamma) paste0("g", paste0(as.integer(gamma), collapse = ""))

ajustar <- function(X, y, beta_real, metodo, config, seed_mcmc, tau = NULL, c_slab = NULL) {
  P <- ncol(X)
  normal <- metodo == "normal_mixture"
  paralelo <- metodo == "models_mixture_optimized_map_rect"
  dados <- list(N = nrow(X), P = P, X = X, Y = y, prior_type = 2L,
                n_prior_values = 0L, prior_values = as.array(numeric()))
  if (normal) {
    dados$tau <- rep_len(tau, P)
    dados$c <- rep_len(c_slab, P)
  } else {
    if (P != 5L) stop("A enumeração deste experimento é usada para os 32 modelos do exemplo 4.1.")
    dados$indicators <- as.matrix(expand.grid(rep(list(0:1), P)))
    dados$K <- nrow(dados$indicators)
    if (paralelo) dados$n_model_blocks <- 16L
  }

  arquivo <- file.path("Stan", paste0("BSSVS_LR_", metodo, ".stan"))
  modelo <- cmdstanr::cmdstan_model(arquivo, cpp_options = list(stan_threads = paralelo))
  tempo <- system.time(fit <- modelo$sample(
    data = dados, seed = seed_mcmc, chains = config$cadeias,
    parallel_chains = if (paralelo) 2L else config$cadeias,
    threads_per_chain = if (paralelo) 4L else NULL,
    iter_warmup = config$warmup, iter_sampling = config$amostras %/% config$cadeias,
    adapt_delta = config$adapt_delta, max_treedepth = config$max_treedepth,
    sig_figs = 12L, refresh = 1000L
  ))[["elapsed"]]
  if (any(fit$return_codes() != 0L)) {
    fit$output()
    stop("Falha na amostragem de ", metodo)
  }

  draws <- function(variavel) as.matrix(fit$draws(variavel, format = "draws_matrix"))
  gammas <- if (normal) draws("gamma") else
    dados$indicators[as.integer(draws("model_index")), , drop = FALSE]
  stopifnot(nrow(gammas) == config$amostras)
  ids <- apply(gammas, 1L, id_modelo)
  visitas <- sort(table(ids), decreasing = TRUE)
  modelo_real <- id_modelo(beta_real != 0)

  # O artigo usa contagens de vetores sorteados. A PIP usa os pesos condicionais do Stan.
  colunas <- function(b) paste0("gamma_prob[", seq_len(P), ",", b, "]")
  prob <- cbind(colMeans(draws(colunas(1L))), colMeans(draws(colunas(2L))))
  q <- as.numeric(draws("prior_inclusion")[1, ])
  stopifnot(max(abs(rowSums(prob) - 1)) < 1e-8)
  beta <- draws("beta")

  posterior <- fit$summary(variables = c("alpha", "beta", "sigma_Y", colunas(2L)))
  diag <- fit$diagnostic_summary(quiet = TRUE)
  diag_pip <- posterior[match(colunas(2L), posterior$variable), ]
  extremo <- function(x, f) if (any(is.finite(x))) f(x, na.rm = TRUE) else NA_real_

  list(
    modelos = data.frame(modelo = names(visitas), visitas = as.integer(visitas),
                         proporcao = as.integer(visitas) / length(ids)),
    variaveis = data.frame(variavel = colnames(X), beta_real,
                           tau = if (normal) dados$tau else NA_real_,
                           c = if (normal) dados$c else NA_real_,
                           priori_inclusao = q, pip = prob[, 2], bf = inclusion_bayes_factor(prob, q),
                           media_efeito = colMeans(if (normal) beta else beta * gammas),
                           rhat_pip = diag_pip$rhat, ess_bulk_pip = diag_pip$ess_bulk),
    resumo = data.frame(metodo, N = nrow(X), P, seed_mcmc, stan_md5 = unname(tools::md5sum(arquivo)),
                        amostras = length(ids), modelos_visitados = length(visitas),
                        visitados_uma_vez = sum(visitas == 1L), modelo_real,
                        visitas_modelo_real = sum(ids == modelo_real),
                        modelo_modal = names(visitas)[1], proporcao_modal = max(visitas) / length(ids),
                        segundos_amostragem = tempo, divergencias = sum(diag$num_divergent),
                        limite_profundidade = sum(diag$num_max_treedepth),
                        rhat_max = extremo(posterior$rhat, max),
                        parametro_rhat_max = posterior$variable[which.max(posterior$rhat)][1],
                        ess_bulk_min = extremo(posterior$ess_bulk, min))
  )
}

salvar_ajustes <- function(ajustes, pasta) {
  for (nome in names(ajustes[[1L]])) {
    tabela <- do.call(rbind, lapply(ajustes, "[[", nome))
    salvar_csv(tabela, file.path(pasta, paste0(nome, ".csv")))
  }
}

comparar_modelos <- function(referencia, modelos, amostras) {
  visitas <- modelos$visitas[match(referencia$modelo, modelos$modelo)]
  visitas[is.na(visitas)] <- 0L
  transform(referencia, visitas_stan = visitas, proporcao_stan = visitas / amostras,
            diferenca_proporcao = visitas / amostras - proporcao_artigo)
}
