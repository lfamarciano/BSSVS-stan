# Painéis de inclusão e de efeito condicional à inclusão.
# Adaptado da metodologia de Luiz Max Carvalho, Philippe Lemey e Nuno Faria.

plot_bssvs <- function(predictor_names, betas, gammas, prob_zero = 0.5,
                       prior_prob = NULL, BFs = c(3, 50), alpha = 0.95,
                       title = "", export = FALSE, file_name = "bssvs_plot",
                       file_format = "pdf", width = 10, height = 5,
                       gamma_prob = NULL,
                       effect_label = "Coeficiente condicional à inclusão") {
  betas <- as.matrix(betas)
  gammas <- as.matrix(gammas)
  P <- length(predictor_names)
  if (ncol(betas) != P || ncol(gammas) != P || nrow(betas) != nrow(gammas)) {
    stop("betas e gammas devem ter o mesmo número de amostras e uma coluna por preditor.")
  }

  if (is.null(prior_prob)) {
    prior_prob <- 1 - prob_zero^(1 / P)
  }
  if (!length(prior_prob) %in% c(1L, P) ||
      any(!is.finite(prior_prob) | prior_prob < 0 | prior_prob > 1)) {
    stop("prior_prob deve ter um valor ou P probabilidades entre 0 e 1.")
  }
  q <- rep_len(prior_prob, P)

  if (is.null(gamma_prob)) {
    pip <- colMeans(gammas)
    gamma_prob <- cbind(1 - pip, pip)
  }
  if (!identical(dim(gamma_prob), c(P, 2L))) {
    stop("gamma_prob deve ter uma linha por preditor e duas colunas.")
  }

  # O resumo de beta usa só as iterações em que gamma vale 1.
  intervalos <- c((1 - alpha) / 2, (1 + alpha) / 2)
  coeficientes <- lapply(seq_len(P), function(j) {
    incluidos <- betas[which(gammas[, j] == 1), j]
    if (!length(incluidos)) {
      return(data.frame(mean = NA_real_, median = NA_real_, lwr = NA_real_,
                        upr = NA_real_, n_inc = 0))
    }
    limites <- quantile(incluidos, intervalos, names = FALSE)
    data.frame(mean = mean(incluidos), median = median(incluidos),
               lwr = limites[1], upr = limites[2], n_inc = length(incluidos))
  })
  posicao <- seq_len(P)
  dados <- data.frame(label = predictor_names, posicao,
                      inicio = posicao - 0.5, fim = posicao + 0.5,
                      cor = rep(c("#E8E8FA", "#FFFFFF"), length.out = P),
                      pip = gamma_prob[, 2], do.call(rbind, coeficientes))

  # BF = B corresponde à PIP Bq / (1 - q + Bq).
  validos <- q > 0 & q < 1
  cortes <- data.frame(
    inicio = rep(dados$inicio[validos], length(BFs)),
    fim = rep(dados$fim[validos], length(BFs)),
    pip = as.vector(outer(q[validos], BFs, function(q, bf) bf * q / (1 - q + bf * q))),
    limiar = factor(rep(seq_along(BFs), each = sum(validos)))
  )

  suppressPackageStartupMessages(library(ggplot2))
  tema <- theme_classic(base_size = 11) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(), axis.line.x = element_line(linewidth = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))

  nomes <- ggplot(dados) +
    geom_rect(aes(xmin = 0, xmax = 1, ymin = inicio, ymax = fim, fill = cor),
              alpha = 0.6, show.legend = FALSE) +
    scale_fill_identity() +
    geom_text(aes(x = 0.05, y = posicao, label = label), hjust = 0, size = 3.6,
              fontface = "bold", color = "#222222") +
    scale_y_reverse(expand = c(0, 0)) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() +
    theme(plot.margin = margin(t = 20, r = 5, b = 20, l = 10))

  estilos <- c("dashed", "solid", "dotted", "dotdash", "longdash", "twodash")
  inclusao <- ggplot(dados) +
    geom_rect(aes(ymin = 0, ymax = 1, xmin = inicio, xmax = fim, fill = cor),
              alpha = 0.6, show.legend = FALSE) +
    scale_fill_identity() +
    geom_segment(data = cortes, aes(x = inicio, xend = fim, y = pip,
                                    yend = pip, linetype = limiar),
                 color = "#444444", linewidth = 0.6) +
    scale_linetype_manual(name = "Fator de Bayes", breaks = as.character(seq_along(BFs)),
                          labels = function(i) paste0("BF = ", BFs[as.integer(i)]),
                          values = rep(estilos, length.out = length(BFs)),
                          guide = guide_legend(nrow = 1L)) +
    geom_col(aes(x = posicao, y = pip), fill = "#000080", color = "#000040", width = 0.35) +
    coord_flip() +
    scale_x_reverse(expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2), expand = c(0, 0)) +
    labs(x = NULL, y = "Probabilidade posterior de inclusão") +
    tema +
    theme(legend.position = "bottom", plot.margin = margin(t = 20, r = 5, b = 10, l = 5))

  lwr <- dados$lwr[is.finite(dados$lwr)]
  upr <- dados$upr[is.finite(dados$upr)]
  menor <- if (length(lwr)) min(lwr) else -1
  maior <- if (length(upr)) max(upr) else 1
  limite <- 1.15 * max(abs(c(menor, maior, 0.5)))
  efeito <- ggplot(dados) +
    geom_rect(aes(ymin = -limite, ymax = limite, xmin = inicio, xmax = fim, fill = cor),
              alpha = 0.6, show.legend = FALSE) +
    scale_fill_identity() +
    geom_hline(yintercept = 0, color = "#222222", linewidth = 0.7) +
    geom_linerange(aes(x = posicao, ymin = lwr, ymax = upr),
                   linewidth = 0.7, color = "#111111", na.rm = TRUE) +
    geom_point(aes(x = posicao, y = mean), size = 3.2, pch = 21,
               fill = "#87CEEB", color = "black", na.rm = TRUE) +
    coord_flip() +
    scale_x_reverse(expand = c(0, 0)) +
    scale_y_continuous(limits = c(-limite, limite), expand = c(0, 0)) +
    labs(x = NULL, y = effect_label) +
    tema +
    theme(plot.margin = margin(t = 20, r = 15, b = 10, l = 14))

  paineis <- list(nomes, inclusao, efeito)
  larguras <- c(1.3, 1.5, 2)
  tem_patchwork <- requireNamespace("patchwork", quietly = TRUE)
  combinado <- NULL
  if (tem_patchwork) {
    combinado <- patchwork::wrap_plots(paineis, ncol = 3, widths = larguras)
    if (nzchar(title)) combinado <- combinado + patchwork::plot_annotation(title = title)
  } else if (requireNamespace("gridExtra", quietly = TRUE)) {
    paineis <- lapply(paineis, ggplotGrob)
    # Alinha as linhas dos preditores mesmo com a legenda sob um único painel.
    alturas <- do.call(grid::unit.pmax, lapply(paineis, function(p) p$heights))
    paineis <- lapply(paineis, function(p) {
      p$heights <- alturas
      p
    })
    combinado <- gridExtra::arrangeGrob(grobs = paineis, ncol = 3, widths = larguras,
                                       top = if (nzchar(title)) title else NULL)
  }

  if (export) {
    arquivo <- paste0(file_name, ".", file_format)
    if (file_format == "pdf") {
      grDevices::pdf(arquivo, width = width, height = height)
    } else {
      grDevices::png(arquivo, width = width, height = height, units = "in", res = 300)
    }
    on.exit(grDevices::dev.off(), add = TRUE)
  }

  if (tem_patchwork) {
    print(combinado)
  } else if (!is.null(combinado)) {
    grid::grid.newpage()
    grid::grid.draw(combinado)
  } else {
    grid::grid.newpage()
    grade <- grid::grid.layout(1, 3, widths = grid::unit(larguras, "null"))
    grid::pushViewport(grid::viewport(layout = grade))
    for (i in seq_along(paineis)) {
      print(paineis[[i]], vp = grid::viewport(layout.pos.row = 1, layout.pos.col = i))
    }
    grid::popViewport()
  }
  if (export) message("Gráfico salvo em ", arquivo)

  resumo <- data.frame(
    Predictor = dados$label,
    PIP = round(dados$pip, 4),
    BayesFactor = round(inclusion_bayes_factor(gamma_prob, q), 2),
    CondMean = round(dados$mean, 4),
    CondMedian = round(dados$median, 4),
    CondLwr95 = round(dados$lwr, 4),
    CondUpr95 = round(dados$upr, 4),
    CountIncluded = dados$n_inc
  )
  invisible(list(plot = combinado, summary = resumo))
}

# As colunas de gamma_prob são as probabilidades de exclusão e inclusão.
inclusion_bayes_factor <- function(gamma_prob, prior_prob) {
  q <- rep_len(prior_prob, nrow(gamma_prob))
  validos <- q > 0 & q < 1
  bf <- rep(NA_real_, nrow(gamma_prob))
  bf[validos] <- (gamma_prob[validos, 2] / gamma_prob[validos, 1]) *
    ((1 - q[validos]) / q[validos])
  bf
}

plot_bssvs_cmdstan <- function(fit, predictor_names,
                               model_type = c("normal_mixture", "models_mixture"),
                               indicators_matrix = NULL, prob_zero = 0.5,
                               prior_prob = NULL, ...) {
  model_type <- match.arg(model_type)
  draws <- function(nome) fit$draws(nome, format = "draws_matrix")
  if (missing(prob_zero) && is.null(prior_prob) &&
      "prior_inclusion" %in% fit$metadata()$stan_variables) {
    prior_prob <- as.numeric(draws("prior_inclusion")[1, ])
  }
  if (model_type == "normal_mixture") {
    gammas <- draws("gamma")
  } else {
    if (is.null(indicators_matrix)) stop("Informe indicators_matrix para a mistura de modelos.")
    gammas <- indicators_matrix[as.integer(draws("model_index")), , drop = FALSE]
  }

  plot_bssvs(predictor_names, draws("beta"), gammas, prob_zero = prob_zero,
             prior_prob = prior_prob, ...)
}
