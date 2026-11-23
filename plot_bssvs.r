#' Plot BSSVS Results: Inclusion Probabilities and Conditional Coefficients
#'
#' Adaptado para modelos BSSVS no Stan (marginalizados ou com MCMC tradicional)
#' Baseado na metodologia de Luiz Max Carvalho, Philippe Lemey e Nuno Faria.
#'
#' @param predictor_names Vetor de caracteres com os nomes dos preditores.
#' @param betas Matriz (S x P) com as amostras a posteriori dos coeficientes beta.
#' @param gammas Matriz (S x P) com as amostras dos indicadores de inclusão gamma (0 ou 1).
#' @param prob_zero Probabilidade a priori de nenhum preditor estar incluído (default: 0.5).
#' @param prior_prob Probabilidade a priori de inclusão q (se informada, sobrepõe prob_zero).
#' @param BFs Vetor com os valores de Fator de Bayes para as linhas de corte (default: c(3, 50)).
#' @param alpha Nível de credibilidade para o intervalo dos coeficientes (default: 0.95).
#' @param title Título do gráfico (opcional).
#' @param export Booleano. Se TRUE, salva o gráfico em arquivo (default: FALSE).
#' @param file_name Nome do arquivo caso export = TRUE (sem extensão, default: "bssvs_plot").
#' @param file_format Formato do arquivo ("pdf" ou "png", default: "pdf").
#' @param width Largura da figura em polegadas (default: 10).
#' @param height Altura da figura em polegadas (default: 5).
#'
#' @return Uma lista contendo:
#'   - `plot`: o objeto gráfico combinado (patchwork ou gtable).
#'   - `summary`: um data.frame com PIP, Fatores de Bayes e estatísticas dos coeficientes condicionais.
#' @export
plot_bssvs <- function(predictor_names,
                       betas,
                       gammas,
                       prob_zero = 0.5,
                       prior_prob = NULL,
                       BFs = c(3, 50),
                       alpha = 0.95,
                       title = "",
                       export = FALSE,
                       file_name = "bssvs_plot",
                       file_format = "pdf",
                       width = 10,
                       height = 5) {
  # Garantir matrizes numéricas
  betas <- as.matrix(betas)
  gammas <- as.matrix(gammas)
  
  P <- length(predictor_names)
  if (ncol(betas) != P || ncol(gammas) != P) {
    stop(sprintf("Dimensão incompatível: predictor_names tem %d elementos, mas betas tem %d colunas e gammas tem %d colunas.",
                 P, ncol(betas), ncol(gammas)))
  }
  
  # Probabilidade a priori de inclusão (q)
  if (is.null(prior_prob)) {
    q <- 1 - (prob_zero)^(1 / P)
  } else {
    q <- prior_prob
  }
  
  # Prior Odds
  prior_odds <- q / (1 - q)
  
  # Limiares de probabilidade a posteriori para cada BF
  # cutoff = (BF * prior_odds) / (1 + BF * prior_odds) = (q * BF) / (q * (BF - 1) + 1)
  cutoffs <- (BFs * prior_odds) / (1 + BFs * prior_odds)
  
  # Resumo dos coeficientes condicionais (beta | gamma = 1)
  cond_list <- vector("list", P)
  pip <- numeric(P)
  bayes_factors <- numeric(P)
  
  for (j in seq_len(P)) {
    inc_pos <- which(gammas[, j] == 1)
    pip[j] <- length(inc_pos) / nrow(gammas)
    
    # Fator de Bayes para o preditor j
    post_odds_j <- if (pip[j] >= 1) Inf else (pip[j] / (1 - pip[j]))
    bayes_factors[j] <- post_odds_j / prior_odds
    
    if (length(inc_pos) == 0) {
      cond_list[[j]] <- data.frame(
        mean = 0.0,
        median = 0.0,
        lwr = 0.0,
        upr = 0.0,
        n_inc = 0
      )
    } else {
      b_cond <- betas[inc_pos, j]
      cond_list[[j]] <- data.frame(
        mean = mean(b_cond),
        median = median(b_cond),
        lwr = as.numeric(quantile(b_cond, probs = (1 - alpha) / 2)),
        upr = as.numeric(quantile(b_cond, probs = (1 + alpha) / 2)),
        n_inc = length(inc_pos)
      )
    }
  }
  
  cond_df <- do.call(rbind, cond_list)
  
  # Data frame principal consolidado
  plot_data <- data.frame(
    predictor = factor(predictor_names, levels = rev(predictor_names)), # ordem invertida para o topo ser o 1º
    label = predictor_names,
    y_pos = seq_len(P),
    start = seq_len(P) - 0.5,
    end = seq_len(P) + 0.5,
    color = rep(c("#E8E8FA", "#FFFFFF"), length.out = P), # Faixas lavanda e branco
    pip = pip,
    bf = bayes_factors,
    mean_effect = cond_df$mean,
    median_effect = cond_df$median,
    lwr_effect = cond_df$lwr,
    upr_effect = cond_df$upr,
    n_inc = cond_df$n_inc,
    stringsAsFactors = FALSE
  )
  
  # Carregar pacotes gráficos
  suppressPackageStartupMessages({
    require(ggplot2)
    has_patchwork <- requireNamespace("patchwork", quietly = TRUE)
    has_gridExtra <- requireNamespace("gridExtra", quietly = TRUE)
  })
  
  # --- PAINEL 1: NOMES DOS PREDITORES ---
  p_names <- ggplot(plot_data) +
    geom_rect(aes(xmin = -0.05, xmax = 1.05, ymin = start, ymax = end, fill = color),
              alpha = 0.6, show.legend = FALSE) +
    scale_fill_identity() +
    geom_text(aes(x = 0.05, y = y_pos, label = label),
              hjust = 0, size = 3.6, fontface = "bold", color = "#222222") +
    scale_y_reverse(expand = c(0, 0)) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() +
    theme(
      plot.margin = margin(t = 20, r = 5, b = 20, l = 10)
    )
  
  # --- PAINEL 2: PROBABILIDADE DE INCLUSÃO (E[gamma]) ---
  p_pip <- ggplot(plot_data) +
    geom_rect(aes(ymin = 0, ymax = 1, xmin = start, xmax = end, fill = color),
              alpha = 0.6, show.legend = FALSE) +
    scale_fill_identity() +
    # Linhas de corte dos Fatores de Bayes
    geom_hline(yintercept = cutoffs[1], linetype = "dashed", color = "#444444", linewidth = 0.6) +
    {
      if (length(cutoffs) >= 2) {
        geom_hline(yintercept = cutoffs[2], linetype = "solid", color = "#111111", linewidth = 0.7)
      }
    } +
    # Barra da probabilidade de inclusão
    geom_bar(aes(x = y_pos, y = pip), stat = "identity",
             fill = "#000080", color = "#000040", width = 0.35) +
    coord_flip() +
    scale_x_reverse(expand = c(0, 0)) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.2),
      expand = c(0, 0)
    ) +
    labs(
      x = NULL,
      y = expression(paste("Inclusion probability  ", E(gamma)))
    ) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      axis.line.x = element_line(color = "black", linewidth = 0.5),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      plot.margin = margin(t = 20, r = 5, b = 10, l = 5)
    )
  
  # --- PAINEL 3: COEFICIENTE CONDICIONAL (beta | gamma = 1) ---
  # Definir limites simétricos e adequados para o eixo de coeficientes
  finite_lwr <- plot_data$lwr_effect[is.finite(plot_data$lwr_effect)]
  finite_upr <- plot_data$upr_effect[is.finite(plot_data$upr_effect)]
  
  min_val <- if (length(finite_lwr) > 0) min(finite_lwr, na.rm = TRUE) else -1
  max_val <- if (length(finite_upr) > 0) max(finite_upr, na.rm = TRUE) else 1
  
  bound <- max(abs(c(min_val, max_val, 0.5))) * 1.15
  ylim1 <- -bound
  ylim2 <- bound
  
  p_eff <- ggplot(plot_data) +
    geom_rect(aes(ymin = ylim1, ymax = ylim2, xmin = start, xmax = end, fill = color),
              alpha = 0.6, show.legend = FALSE) +
    scale_fill_identity() +
    # Linha de efeito nulo (beta = 0)
    geom_hline(yintercept = 0, color = "#222222", linewidth = 0.7) +
    # Intervalo de credibilidade
    geom_linerange(aes(x = y_pos, ymin = lwr_effect, ymax = upr_effect),
                   linewidth = 0.7, color = "#111111", na.rm = TRUE) +
    # Média posterior condicional
    geom_point(aes(x = y_pos, y = mean_effect),
               size = 3.2, pch = 21, fill = "#87CEEB", color = "black", na.rm = TRUE) +
    coord_flip() +
    scale_x_reverse(expand = c(0, 0)) +
    scale_y_continuous(
      limits = c(ylim1, ylim2),
      expand = c(0, 0)
    ) +
    labs(
      x = NULL,
      y = expression(paste("Conditional coefficient  ", (beta * " | " * gamma == 1)))
    ) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      axis.line.x = element_line(color = "black", linewidth = 0.5),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      plot.margin = margin(t = 20, r = 15, b = 10, l = 5)
    )
  
  # --- COMBINAR OS 3 PAINÉIS ---
  if (has_patchwork) {
    combined_plot <- (p_names | p_pip | p_eff) +
      patchwork::plot_layout(widths = c(1.3, 1.5, 2.0))
    if (nzchar(title)) {
      combined_plot <- combined_plot + patchwork::plot_annotation(title = title)
    }
  } else if (has_gridExtra) {
    combined_plot <- gridExtra::arrangeGrob(
      p_names, p_pip, p_eff,
      ncol = 3,
      widths = c(1.3, 1.5, 2.0),
      top = if (nzchar(title)) title else NULL
    )
  } else {
    require(grid)
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(1, 3, widths = unit(c(1.3, 1.5, 2.0), "null"))))
    print(p_names, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
    print(p_pip, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
    print(p_eff, vp = viewport(layout.pos.row = 1, layout.pos.col = 3))
    combined_plot <- NULL
  }
  
  # Exportação opcional
  if (export) {
    full_file <- paste0(file_name, ".", file_format)
    if (file_format == "pdf") {
      pdf(full_file, width = width, height = height)
    } else {
      png(full_file, width = width, height = height, units = "in", res = 300)
    }
    
    if (has_patchwork) {
      print(combined_plot)
    } else if (has_gridExtra) {
      grid::grid.draw(combined_plot)
    }
    dev.off()
    cat(sprintf("Gráfico exportado com sucesso para '%s'.\n", full_file))
  }
  
  # Retorno limpo
  summary_table <- data.frame(
    Predictor = plot_data$label,
    PIP = round(plot_data$pip, 4),
    BayesFactor = round(plot_data$bf, 2),
    CondMean = round(plot_data$mean_effect, 4),
    CondMedian = round(plot_data$median_effect, 4),
    CondLwr95 = round(plot_data$lwr_effect, 4),
    CondUpr95 = round(plot_data$upr_effect, 4),
    CountIncluded = plot_data$n_inc
  )
  
  # Se estiver rodando interativamente, desenha o plot na tela/RStudio
  if (!export) {
    if (has_patchwork) {
      print(combined_plot)
    } else if (has_gridExtra) {
      grid::grid.newpage()
      grid::grid.draw(combined_plot)
    }
  }
  
  invisible(list(
    plot = combined_plot,
    summary = summary_table
  ))
}

#' Função auxiliar para extrair matrizes de draws e gerar o gráfico diretamente do CmdStanMCMC
#'
#' @param fit Objeto CmdStanMCMC retornado por cmdstan_model$sample()
#' @param predictor_names Vetor com nomes dos preditores
#' @param model_type Tipo do modelo: "normal_mixture" ou "models_mixture"
#' @param indicators_matrix Matriz de combinações binárias (necessário apenas para model_type = "models_mixture")
#' @param ... Argumentos adicionais repassados para plot_bssvs()
#' @export
plot_bssvs_cmdstan <- function(fit,
                               predictor_names,
                               model_type = c("normal_mixture", "models_mixture"),
                               indicators_matrix = NULL,
                               ...) {
  model_type <- match.arg(model_type)
  betas <- fit$draws("beta", format = "draws_matrix")
  
  if (model_type == "normal_mixture") {
    gammas <- fit$draws("gamma", format = "draws_matrix")
  } else {
    if (is.null(indicators_matrix)) {
      stop("Para 'models_mixture', você precisa fornecer a matriz de indicadores (Ind ou BSSVS.data$indicators).")
    }
    models <- as.vector(fit$draws("model_index", format = "draws_matrix"))
    gammas <- indicators_matrix[models, ]
  }
  
  plot_bssvs(
    predictor_names = predictor_names,
    betas = betas,
    gammas = gammas,
    ...
  )
}
