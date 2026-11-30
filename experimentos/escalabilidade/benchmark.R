# Execute da raiz do repositório.
source("utils/generate_BSSVS_data.r", encoding = "UTF-8")
source("experimentos/escalabilidade/resumir.R", encoding = "UTF-8")

metodos <- data.frame(
  metodo = c("models_mixture", "models_mixture_optimized", "models_mixture_optimized_map_rect",
             "normal_mixture", "normal_mixture_reduce_sum"),
  limite_P = c(14L, 16L, 16L, Inf, Inf),
  paralelo = c(FALSE, FALSE, TRUE, FALSE, TRUE)
)
metodos$enumera <- is.finite(metodos$limite_P)
metodos$arquivo <- file.path("Stan", paste0("BSSVS_LR_", metodos$metodo, ".stan"))
threads <- c(1L, 2L, 4L)

inteiro_ambiente <- function(nome, padrao) {
  x <- suppressWarnings(as.numeric(Sys.getenv(nome, as.character(padrao))))
  if (!is.finite(x) || x < 1 || x > .Machine$integer.max || x != floor(x)) {
    stop("Informe um inteiro positivo em ", nome)
  }
  as.integer(x)
}

configurar <- function() {
  cadeias <- inteiro_ambiente("BSSVS_BENCH_CHAINS", 4L)
  nucleos <- parallel::detectCores(logical = TRUE)
  paralelas <- if (is.na(nucleos)) 1L else min(cadeias, max(1L, nucleos %/% max(threads)))
  cxx <- Sys.getenv("BSSVS_BENCH_CXX")
  if (nzchar(cxx)) cxx <- normalizePath(cxx, winslash = "/", mustWork = TRUE)

  data.frame(
    modo = match.arg(Sys.getenv("BSSVS_BENCH_MODO", "amostragem"), c("amostragem", "gradiente")),
    repeticoes = inteiro_ambiente("BSSVS_BENCH_REPS", 3L),
    avaliacoes = inteiro_ambiente("BSSVS_BENCH_AVALIACOES", 600L),
    warmup = inteiro_ambiente("BSSVS_BENCH_WARMUP", 1000L),
    amostras = inteiro_ambiente("BSSVS_BENCH_DRAWS", 1000L),
    cadeias, paralelas, blocos = 16L, adapt_delta = 0.95, max_treedepth = 10L,
    semente = 20261126L, N_fixo = 512L, P_fixo = 6L,
    N_gerador = 65536L, P_gerador = 60L, cxx
  )
}

planejar <- function(config) {
  cenarios <- rbind(
    data.frame(N = c(128L, 512L, 1024L, 8192L, 65536L), P = config$P_fixo),
    data.frame(N = config$N_fixo, P = c(9L, 12L, 14L, 16L, 24L, 60L))
  )
  if (Sys.getenv("BSSVS_BENCH_RAPIDO") == "1") {
    cenarios <- subset(cenarios, N == config$N_fixo & P == config$P_fixo)
  }

  combinacoes <- expand.grid(threads = threads, repeticao = seq_len(config$repeticoes))
  set.seed(config$semente)
  planos <- lapply(seq_len(nrow(cenarios)), function(i) {
    caso <- cenarios[i, ]
    candidatos <- metodos[caso$P <= metodos$limite_P, c("metodo", "enumera", "paralelo")]
    grade <- merge(candidatos, combinacoes)
    grade <- grade[grade$paralelo | grade$threads == 1L, ]
    grade <- grade[sample.int(nrow(grade)), ]
    data.frame(grade, N = caso$N, P = caso$P, seed_dados = config$semente,
               seed_mcmc = config$semente + 100L + grade$repeticao)
  })
  plano <- do.call(rbind, planos)
  data.frame(id = seq_len(nrow(plano)), plano)
}

dados_cenario <- function(sim, casos, config) {
  N <- casos$N[1]
  P <- casos$P[1]
  comuns <- list(N = N, P = P, X = sim$X[seq_len(N), seq_len(P), drop = FALSE],
                 Y = as.numeric(sim$Y[seq_len(N)]), prior_type = 2L,
                 n_prior_values = 0L, prior_values = as.array(numeric()))
  normais <- c(comuns, list(tau = rep(0.1, P), c = rep(10, P)))
  dados <- list(normal_mixture = normais,
                normal_mixture_reduce_sum = c(normais, list(grainsize = 1L)))
  if (any(casos$enumera)) {
    ind <- as.matrix(expand.grid(rep(list(0:1), P)))
    enumerados <- c(comuns, list(K = nrow(ind), indicators = ind))
    dados$models_mixture <- enumerados
    dados$models_mixture_optimized <- enumerados
    dados$models_mixture_optimized_map_rect <- c(enumerados, list(n_model_blocks = config$blocos))
  }
  dados[unique(casos$metodo)]
}

escrever_lotes <- function(sim, casos, dados, config, pasta) {
  entradas <- setNames(file.path(pasta, paste0(names(dados), ".json")), names(dados))
  for (nome in names(dados)) cmdstanr::write_stan_json(dados[[nome]], entradas[[nome]])

  P <- casos$P[1]
  betas <- sim$true.betas[seq_len(P)] * (seq_len(P) %in% sim$included)
  centro <- c(1.5, betas, log(2))
  repeticoes <- unique(casos[c("repeticao", "seed_mcmc")])
  lotes <- setNames(file.path(pasta, paste0("lote_", repeticoes$repeticao, ".json")),
                   repeticoes$repeticao)
  # Cada repetição usa os mesmos pontos em todos os métodos e números de threads.
  for (i in seq_len(nrow(repeticoes))) {
    set.seed(repeticoes$seed_mcmc[i])
    desvios <- matrix(rnorm(config$avaliacoes * length(centro), sd = 0.1), config$avaliacoes)
    cmdstanr::write_stan_json(list(params_r = sweep(desvios, 2L, centro, "+")), lotes[i])
  }
  list(dados = entradas, parametros = lotes)
}

medir_amostragem <- function(caso, modelo, dados, config) {
  pasta <- tempfile("stan_amostragem_")
  dir.create(pasta)
  on.exit(unlink(list.files(pasta, full.names = TRUE)))
  tempo <- system.time(invisible(capture.output(fit <- modelo$sample(
    data = dados, seed = caso$seed_mcmc, chains = config$cadeias,
    parallel_chains = config$paralelas,
    threads_per_chain = if (caso$paralelo) caso$threads else NULL,
    iter_warmup = config$warmup, iter_sampling = config$amostras,
    adapt_delta = config$adapt_delta, max_treedepth = config$max_treedepth,
    refresh = 0L, diagnostics = NULL, output_dir = pasta
  ))))[["elapsed"]]
  codigos <- fit$return_codes()
  if (any(codigos != 0L)) stop("CmdStan terminou com código ", paste(codigos, collapse = ", "))

  cadeias <- fit$time()$chains
  # Lê apenas os campos usados no relatório, inclusive quando o CSV contém lp por subconjunto.
  csv <- cmdstanr::read_cmdstan_csv(fit$output_files(),
    variables = c("alpha", "beta", "sigma_Y"),
    sampler_diagnostics = c("n_leapfrog__", "divergent__", "treedepth__"))
  diag <- posterior::as_draws_matrix(csv$post_warmup_sampler_diagnostics)
  stopifnot(all(is.finite(cadeias$warmup)), all(is.finite(cadeias$sampling)),
            nrow(diag) == config$amostras * config$cadeias)
  resumo <- posterior::summarise_draws(csv$post_warmup_draws, "rhat", "ess_bulk")
  ess <- min(resumo$ess_bulk)
  saltos <- sum(diag[, "n_leapfrog__"])
  data.frame(caso, modo = config$modo, tempo_s = tempo,
             cadeias = config$cadeias, paralelas = config$paralelas,
             warmup_s = median(cadeias$warmup), amostragem_s = median(cadeias$sampling),
             ms_por_salto = 1000 * sum(cadeias$sampling) / saltos, saltos,
             ess_bulk_min = ess, ess_bulk_s_min = ess / tempo, rhat_max = max(resumo$rhat),
             divergencias = sum(diag[, "divergent__"]),
             limite_profundidade = sum(diag[, "treedepth__"] >= config$max_treedepth))
}

medir_gradiente <- function(caso, modelo, arquivos, config) {
  saida <- tempfile(fileext = ".csv")
  on.exit(unlink(saida))
  lote <- arquivos$parametros[[as.character(caso$repeticao)]]
  args <- c("log_prob", paste0("unconstrained_params=", lote), "jacobian=1",
            "data", paste0("file=", arquivos$dados[[caso$metodo]]),
            "output", paste0("file=", saida), paste0("num_threads=", caso$threads))
  tbb <- file.path(cmdstanr::cmdstan_path(), "stan", "lib", "stan_math", "lib", "tbb")
  tempo <- withr::with_path(tbb, withr::with_envvar(c(STAN_NUM_THREADS = NA_character_), {
    inicio <- Sys.time()
    processx::run(modelo$exe_file(), args)
    as.numeric(Sys.time() - inicio, units = "secs")
  }))
  resposta <- read.csv(saida, comment.char = "#")
  stopifnot(nrow(resposta) == config$avaliacoes, all(is.finite(as.matrix(resposta))))
  data.frame(caso, modo = config$modo, tempo_s = tempo, avaliacoes = config$avaliacoes)
}

fontes_compativeis <- function(atuais, registradas) {
  if (identical(atuais, registradas)) return(TRUE)
  # As versões anteriores do filtro de retomada usam a mesma medição.
  i <- match("experimentos/escalabilidade/benchmark.R", atuais$arquivo)
  md5 <- registradas$md5[i]
  if (!md5 %in% c("27de5620027ce5f24adabb5ca799ef2e", "49140fd36b063b760e182ea13c02b616")) {
    return(FALSE)
  }
  atuais$md5[i] <- md5
  identical(atuais, registradas)
}

salvar_tempos <- function(registros, pasta) {
  destino <- file.path(pasta, "tempos.csv")
  temporario <- file.path(pasta, "tempos.csv.tmp")
  write.csv(do.call(rbind, registros), temporario, row.names = FALSE)
  if (!file.rename(temporario, destino)) stop("Falha ao atualizar ", destino)
}

executar_benchmark <- function(pasta = NULL, pular = NULL) {
  if (!is.null(pular) && (is.null(pasta) || !all(pular %in% metodos$metodo))) {
    stop("--pular exige uma pasta existente e métodos da grade.")
  }
  fontes <- c(metodos$arquivo, "utils/generate_BSSVS_data.r", "experimentos/escalabilidade/benchmark.R")
  versoes <- data.frame(arquivo = fontes, md5 = unname(tools::md5sum(fontes)))
  nova <- is.null(pasta)
  if (nova) {
    config <- configurar()
    plano <- planejar(config)
    base <- Sys.getenv("BSSVS_BENCH_RESULTADOS", "experimentos/escalabilidade/resultados")
    dir.create(base, recursive = TRUE, showWarnings = FALSE)
    pasta <- tempfile(paste0(config$modo, "_"), tmpdir = base)
    if (!dir.create(file.path(pasta, "execucoes"), recursive = TRUE)) stop("Falha ao criar ", pasta)
    write.csv(plano, file.path(pasta, "plano.csv"), row.names = FALSE)
    write.csv(config, file.path(pasta, "configuracao.csv"), row.names = FALSE)
    write.csv(versoes, file.path(pasta, "fontes.csv"), row.names = FALSE)
    write.csv(data.frame(metodos, md5 = versoes$md5[seq_len(nrow(metodos))]),
              file.path(pasta, "modelos.csv"), row.names = FALSE)
    writeLines(c(paste("CmdStan", cmdstanr::cmdstan_version()),
                 paste("CPU", Sys.getenv("PROCESSOR_IDENTIFIER", Sys.info()[["machine"]])),
                 paste("Núcleos lógicos", parallel::detectCores()),
                 capture.output(sessionInfo())), file.path(pasta, "ambiente.txt"))
  } else {
    if (!dir.exists(file.path(pasta, "execucoes"))) stop("Pasta de execução inválida: ", pasta)
    if (!fontes_compativeis(versoes, read.csv(file.path(pasta, "fontes.csv")))) {
      stop("As fontes mudaram desde o início da execução. Inicie uma nova rodada.")
    }
    config <- read.csv(file.path(pasta, "configuracao.csv"), colClasses = c(cxx = "character"))
    plano <- read.csv(file.path(pasta, "plano.csv"))
  }
  message("Resultados em ", normalizePath(pasta, winslash = "/"))

  checkpoints <- file.path(pasta, "execucoes", sprintf("%04d.rds", plano$id))
  concluidos <- file.exists(checkpoints)
  registros <- vector("list", nrow(plano))
  registros[concluidos] <- lapply(checkpoints[concluidos], readRDS)
  selecionados <- !plano$metodo %in% pular
  pendentes <- plano[!concluidos & selecionados, ]
  n_pulados <- sum(!concluidos & !selecionados)
  if (n_pulados) message("Casos pendentes pulados (", paste(pular, collapse = ", "), "): ", n_pulados)
  falhas <- rep(NA_character_, nrow(plano))
  arquivo_falhas <- file.path(pasta, "falhas.csv")
  if (file.exists(arquivo_falhas)) {
    antigas <- read.csv(arquivo_falhas)
    falhas[antigas$id] <- antigas$erro
  }
  salvar_falhas <- function() {
    houve <- !is.na(falhas)
    if (any(houve)) {
      write.csv(data.frame(plano[houve, ], erro = falhas[houve]), arquivo_falhas, row.names = FALSE)
    } else {
      unlink(arquivo_falhas)
    }
  }

  if (nrow(pendentes)) {
    compilar <- function(nome) {
      i <- match(nome, metodos$metodo)
      opcoes <- list(stan_threads = metodos$paralelo[i])
      if (nzchar(config$cxx)) opcoes$CXX <- config$cxx
      cmdstanr::cmdstan_model(metodos$arquivo[i], cpp_options = opcoes, force_recompile = nova)
    }
    nomes <- unique(pendentes$metodo)
    modelos <- setNames(lapply(nomes, compilar), nomes)
    sim <- generate_BSSVS_data(n = config$N_gerador, K = config$P_gerador,
      p_inc = as.integer(seq_len(config$P_gerador) <= 3L), seed = config$semente)
    temporarios <- tempfile("bssvs_gradiente_")
    dir.create(temporarios)
    on.exit(unlink(list.files(temporarios, full.names = TRUE)), add = TRUE)
  }

  # Cada sucesso é gravado antes de seguir para a próxima combinação.
  cenarios <- unique(pendentes[c("N", "P")])
  gradiente <- config$modo == "gradiente"
  for (j in seq_len(nrow(cenarios))) {
    casos <- pendentes[pendentes$N == cenarios$N[j] & pendentes$P == cenarios$P[j], ]
    dados <- dados_cenario(sim, casos, config)
    if (gradiente) arquivos <- escrever_lotes(sim, casos, dados, config, temporarios)
    for (k in seq_len(nrow(casos))) {
      caso <- casos[k, ]
      i <- caso$id
      modelo <- modelos[[caso$metodo]]
      message(sprintf("%d/%d | %s | N=%d P=%d | %d thread(s) | repetição %d",
                      i, nrow(plano), caso$metodo, caso$N, caso$P, caso$threads, caso$repeticao))
      resultado <- tryCatch(
        if (gradiente) medir_gradiente(caso, modelo, arquivos, config) else
          medir_amostragem(caso, modelo, dados[[caso$metodo]], config),
        error = identity
      )
      if (inherits(resultado, "error")) {
        falhas[i] <- conditionMessage(resultado)
        message("Falha na execução ", i, ". ", falhas[i])
        salvar_falhas()
      } else {
        temporario <- paste0(checkpoints[i], ".tmp")
        saveRDS(resultado, temporario)
        if (!file.rename(temporario, checkpoints[i])) stop("Falha ao registrar a execução ", i)
        registros[[i]] <- resultado
        if (!is.na(falhas[i])) {
          falhas[i] <- NA_character_
          salvar_falhas()
        }
        salvar_tempos(registros, pasta)
      }
    }
  }

  if (any(file.exists(checkpoints))) {
    salvar_tempos(registros, pasta)
    resumir_benchmark(pasta)
  }
  if (any(!is.na(falhas[selecionados]))) stop("Há execuções pendentes. Consulte falhas.csv.")
  message("Execuções concluídas: ", sum(file.exists(checkpoints)), "/", nrow(plano))
  invisible(pasta)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L || (length(args) == 2L && !startsWith(args[2], "--pular="))) {
    stop("Uso: Rscript benchmark.R [PASTA_DA_EXECUCAO [--pular=METODO1,METODO2]]")
  }
  pular <- if (length(args) == 2L) trimws(strsplit(sub("^--pular=", "", args[2]), ",", fixed = TRUE)[[1]])
  executar_benchmark(if (length(args)) args[1], pular)
}
