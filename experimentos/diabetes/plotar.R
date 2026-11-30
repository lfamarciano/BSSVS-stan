# Execute da raiz do repositório.
source("utils/plot_bssvs.r", encoding = "UTF-8")

pasta_diabetes <- "experimentos/diabetes/resultados"
rotulos_metodos <- c(mistura_de_modelos = "Mistura de modelos",
                     mistura_de_normais = "Mistura de normais")
rotulos_prioris <- c(uniforme = "Uniforme", independente = "Independente (50% no vazio)",
                     tamanho_uniforme = "Uniforme no tamanho",
                     tamanho_parcimonioso = "Tamanho parcimonioso")

plotar_diabetes <- function(pasta = pasta_diabetes) {
  if (!requireNamespace("patchwork", quietly = TRUE) && !requireNamespace("gridExtra", quietly = TRUE)) {
    stop("Instale patchwork ou gridExtra para exportar os painéis do plot_bssvs.")
  }
  ajustes <- readRDS(file.path(pasta, "amostras_plot.rds"))
  pip <- read.csv(file.path(pasta, "pip.csv"))
  modelos <- read.csv(file.path(pasta, "probabilidades_modelos.csv"))
  grupos <- unique(pip[c("metodo", "priori")])
  stopifnot(setequal(names(ajustes), paste(grupos$metodo, grupos$priori, sep = "_")))

  destino <- file.path(pasta, "plots")
  dir.create(destino, showWarnings = FALSE)
  efeitos <- melhores <- vector("list", nrow(grupos))
  for (i in seq_len(nrow(grupos))) {
    metodo <- grupos$metodo[i]
    priori <- grupos$priori[i]
    nome <- paste(metodo, priori, sep = "_")
    ajuste <- ajustes[[nome]]
    ordem <- order(ajuste$gamma_prob[, 2], decreasing = TRUE)
    variaveis <- colnames(ajuste$beta)[ordem]
    prior_prob <- ajuste$prior_prob[ordem]
    gamma_prob <- ajuste$gamma_prob[ordem, , drop = FALSE]
    p <- pip[pip$metodo == metodo & pip$priori == priori, ]
    stopifnot(isTRUE(all.equal(p$pip[match(variaveis, p$variavel)], gamma_prob[, 2],
                               tolerance = 1e-8, check.attributes = FALSE)))
    painel <- plot_bssvs(
      predictor_names = variaveis,
      betas = ajuste$beta[, ordem, drop = FALSE],
      gammas = ajuste$gamma[, ordem, drop = FALSE],
      prior_prob = prior_prob, gamma_prob = gamma_prob, title = ajuste$titulo,
      effect_label = "Coeficiente condicional (pontos por 1 DP)",
      file_name = file.path(destino, nome), export = TRUE, width = 11, height = 5.5
    )$summary
    efeitos[[i]] <- data.frame(metodo, priori, variavel = painel$Predictor, prior_prob,
      pip = gamma_prob[, 2], prob_exclusao = gamma_prob[, 1],
      bf10 = inclusion_bayes_factor(gamma_prob, prior_prob),
      media_condicional = painel$CondMean, mediana_condicional = painel$CondMedian,
      ic95_inf = painel$CondLwr95, ic95_sup = painel$CondUpr95, n_inclusoes = painel$CountIncluded)

    m <- modelos[modelos$metodo == metodo & modelos$priori == priori, ]
    stopifnot(nrow(m) > 0L)
    tamanho <- nchar(gsub("[^1]", "", m$gamma))
    melhores[[i]] <- data.frame(m[which.max(m$prob_posterior), ],
                                 tamanho_medio = sum(tamanho * m$prob_posterior))
  }

  write.csv(do.call(rbind, efeitos), file.path(pasta, "efeitos_condicionais.csv"), row.names = FALSE)
  write.csv(do.call(rbind, melhores), file.path(pasta, "resumo_modelos.csv"), row.names = FALSE)

  ordem <- names(sort(tapply(pip$pip, pip$variavel, mean)))
  pip$variavel <- factor(pip$variavel, levels = ordem)
  pip$priori <- factor(pip$priori, levels = names(rotulos_prioris), labels = rotulos_prioris)
  pip$metodo <- factor(pip$metodo, levels = names(rotulos_metodos), labels = rotulos_metodos)
  grafico <- ggplot2::ggplot(pip, ggplot2::aes(pip, variavel, fill = metodo)) +
    ggplot2::geom_col(width = 0.64, show.legend = FALSE) +
    ggplot2::facet_grid(priori ~ metodo) +
    ggplot2::scale_x_continuous(limits = c(0, 1), breaks = c(0, .25, .5, .75, 1)) +
    ggplot2::scale_fill_manual(values = c("#215971", "#367558")) +
    ggplot2::labs(x = "Probabilidade posterior de inclusão", y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
  ggplot2::ggsave(file.path(pasta, "pip.pdf"), grafico, width = 9, height = 11)
  invisible(destino)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1L) stop("Uso: Rscript plotar.R [PASTA]")
  plotar_diabetes(if (length(args)) args[1] else pasta_diabetes)
}

