# BSSVS-Stan

Este repositório reúne implementações em Stan para seleção bayesiana de variáveis em regressão linear. As implementações seguem as formulações de [George e McCulloch](https://www.jstor.org/stable/2290777) e de [Kuo e Mallick](https://www.jstor.org/stable/25053023) e marginalizam os indicadores de inclusão para permitir o ajuste em Stan.

O projeto foi desenvolvido por Luís Felipe de Abreu Marciano como Trabalho de Conclusão de Curso em Ciência de Dados e Inteligência Artificial na Escola de Matemática Aplicada da Fundação Getulio Vargas (FGV EMAp), sob orientação de Luiz Max Carvalho.

- [Stan](Stan/) reúne os modelos, incluindo as versões otimizadas e paralelas.
- [Experimentos](experimentos/) reúne os scripts em R para a reprodução dos experimentos de George e McCulloch, a avaliação de escalabilidade e a aplicação a dados de diabetes.
- [TCC](tcc/tcc.pdf) apresenta as formulações, os experimentos e os resultados.
