resumir_benchmark <- function(pasta) {
  tempos <- read.csv(file.path(pasta, "tempos.csv"))
  config <- read.csv(file.path(pasta, "configuracao.csv"))
  N_fixo <- if (is.null(config$N_fixo)) 128L else config$N_fixo
  P_fixo <- if (is.null(config$P_fixo)) 6L else config$P_fixo
  chaves <- c("metodo", "threads", "N", "P")
  grupos <- split(tempos, tempos[chaves], drop = TRUE)
  modo <- unique(tempos$modo)
  stopifnot(length(modo) == 1L)
  resumir_grupo <- function(d) {
    comum <- data.frame(d[1, chaves], modo, repeticoes = nrow(d),
                        tempo_mediana_s = median(d$tempo_s),
                        tempo_min_s = min(d$tempo_s), tempo_max_s = max(d$tempo_s))
    if (modo == "gradiente") {
      return(data.frame(comum, avaliacoes = unique(d$avaliacoes),
                        ms_por_avaliacao = median(1000 * d$tempo_s / d$avaliacoes)))
    }
    ms_por_salto <- if (is.null(d$ms_por_salto)) 1000 * d$amostragem_s / d$saltos else d$ms_por_salto
    amostragem <- data.frame(comum, warmup_mediana_s = median(d$warmup_s),
                             amostragem_mediana_s = median(d$amostragem_s),
                             saltos_mediana = median(d$saltos), ms_por_salto = median(ms_por_salto),
                             divergencias = sum(d$divergencias),
                             limite_profundidade = sum(d$limite_profundidade))
    if (is.null(d$ess_bulk_min)) {
      amostragem$r_mediana_s <- median(d$r_s)
    } else {
      amostragem$ess_bulk_min_mediana <- median(d$ess_bulk_min)
      amostragem$ess_bulk_s_min_mediana <- median(d$ess_bulk_s_min)
      amostragem$rhat_max <- max(d$rhat_max)
    }
    amostragem
  }
  resumo <- do.call(rbind, lapply(grupos, resumir_grupo))
  resumo <- resumo[order(resumo$N, resumo$P, resumo$metodo, resumo$threads), ]
  resumo$repeticoes_planejadas <- config$repeticoes

  referencia <- c(models_mixture_optimized_map_rect = "models_mixture_optimized",
                  normal_mixture_reduce_sum = "normal_mixture")
  serial <- resumo[resumo$threads == 1L, ]
  chave <- function(metodo, N, P) paste(metodo, N, P)
  # As razões de tempo usam grupos com todas as repetições.
  tempo_completo <- function(d) {
    ifelse(d$repeticoes == d$repeticoes_planejadas, d$tempo_mediana_s, NA_real_)
  }
  tempos_seriais <- setNames(tempo_completo(serial), chave(serial$metodo, serial$N, serial$P))
  speedup <- function(base) {
    unname(tempos_seriais[chave(base, resumo$N, resumo$P)]) / tempo_completo(resumo)
  }
  resumo$speedup_vs_serial <- speedup(referencia[resumo$metodo])
  resumo$speedup_vs_1_thread <- speedup(resumo$metodo)
  write.csv(resumo, file.path(pasta, "resumo.csv"), row.names = FALSE)

  nomes <- c(models_mixture = "Mistura de modelos",
             models_mixture_optimized = "Mistura de modelos otimizada",
             models_mixture_optimized_map_rect = "Mistura de modelos otimizada + map_rect",
             normal_mixture = "Mistura de normais",
             normal_mixture_reduce_sum = "Mistura de normais + reduce_sum")
  cores <- setNames(c("#3F4A5A", "#B05413", "#B05413", "#176774", "#176774"), names(nomes))
  estilos <- setNames(c(1, 1, 2, 1, 2), names(nomes))
  # Exibe as versões paralelas com quatro threads. As demais ficam no CSV.
  mostrar <- resumo[resumo$threads == 4L | !resumo$metodo %in% names(referencia), ]
  rotulo <- if (modo == "gradiente") "Tempo do lote (s)" else "Tempo de parede do sample() (s)"
  painel <- function(d, eixo, titulo) {
    if (nrow(d) == 0L) {
      plot.new()
      title(main = titulo)
      return(invisible(NULL))
    }
    plot(d[[eixo]], d$tempo_mediana_s, type = "n", log = "xy", xaxt = "n",
         xlab = eixo, ylab = rotulo, main = titulo)
    axis(1, at = sort(unique(d[[eixo]])), labels = sort(unique(d[[eixo]])))
    grid(nx = NA)
    for (m in names(nomes)) {
      serie <- d[d$metodo == m, ]
      serie <- serie[order(serie[[eixo]]), ]
      if (nrow(serie) == 0L) next
      lines(serie[[eixo]], serie$tempo_mediana_s, type = "b", col = cores[m],
            lty = estilos[m], pch = if (estilos[m] == 1) 16 else 1, lwd = 1.5)
    }
  }
  nome_pdf <- if (is.null(config$N_fixo)) "escalabilidade.pdf" else paste0("escalabilidade_", modo, ".pdf")
  grDevices::pdf(file.path(pasta, nome_pdf), width = 11.5, height = 5.5)
  on.exit(grDevices::dev.off())
  layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(4, 1))
  par(mar = c(4, 4.5, 2.5, 1))
  painel(mostrar[mostrar$P == P_fixo, ], "N", sprintf("Observações (P = %d)", P_fixo))
  painel(mostrar[mostrar$N == N_fixo, ], "P", sprintf("Preditores (N = %d)", N_fixo))
  par(mar = rep(0, 4))
  plot.new()
  legend("center", legend = paste0(nomes, c("", "", " (4 threads)", "", " (4 threads)")),
         col = cores, lty = estilos, pch = c(16, 16, 1, 16, 1), bty = "n", ncol = 2, cex = 0.9)
  invisible(resumo)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Uso: Rscript experimentos/escalabilidade/resumir.R PASTA")
  resumir_benchmark(args[1])
}
