# Experimentos 4.1 e 4.2 de George e McCulloch (1993)

Execute da raiz do repositório com R, CmdStanR e CmdStan configurados.

```powershell
Rscript --encoding=UTF-8 experimentos/george_mcculloch_1993/experimento_4_1.R
Rscript --encoding=UTF-8 experimentos/george_mcculloch_1993/experimento_4_2.R
```

Cada execução cria uma pasta em `resultados/` com os dados simulados, a configuração da amostragem, as sementes e os hashes dos arquivos Stan. Cada ajuste usa quatro cadeias com 1.000 iterações de aquecimento por cadeia. Há 5.000 sorteios posteriores no 4.1 e 30.000 no 4.2, os mesmos totais do artigo. [George e McCulloch, seção 4](../../Refs/1993_George_JASA.pdf)

## Desenho

- **4.1.** São 60 observações com cinco preditores e efeitos em X4 e X5. O segundo problema conserva a resposta e substitui X3 por uma variável próxima de X5. A mistura de normais usa τ = 0,33 e c = 10. As misturas de modelos otimizada e com `map_rect` enumeram os 32 subconjuntos.
- **4.2.** São 120 observações com 60 preditores, dos quais 45 têm efeito. A mistura de normais usa τ igual ao erro-padrão do MQO sem intercepto dividido pela razão da calibração. Os pares (razão, c) são (1, 5), (1, 10), (10, 100) e (10, 500). A enumeração exata da mistura de modelos exigiria 2⁶⁰ linhas de indicadores, acima do limite do inteiro `K` no Stan. `map_rect` divide a lista em blocos, então também precisa dessa lista.

Os ajustes Stan usam a priori uniforme sobre os subconjuntos, NUTS, intercepto com priori normal de desvio-padrão 10 e σ com priori meia-Cauchy de escala 2,5. O artigo usa Gibbs e outra especificação para a variância residual. Os dados são novas realizações das equações do artigo. A mistura de modelos fixa em zero os efeitos excluídos.

## Arquivos para comparação

| Arquivo | Conteúdo |
| --- | --- |
| `tabela_1.csv` e `tabela_2.csv` | Frequências no Stan dos mesmos subconjuntos mostrados no artigo, inclusive zero quando o subconjunto ficou sem visitas. |
| `modelos.csv` | Contagem de sorteios e proporção de cada subconjunto visitado. |
| `variaveis.csv` | Efeitos verdadeiros, PIPs calculadas pelos pesos condicionais do Stan, fatores de Bayes e diagnósticos da PIP. |
| `resumo.csv` | Quantidade de subconjuntos distintos, visitados uma vez, modelo mais frequente, visitas ao verdadeiro e diagnósticos do ajuste. No 4.2, inclui as contagens publicadas. |
| `top5_stan.csv` e `figura_2.pdf` | Os cinco modelos mais frequentes de cada calibração do 4.2 e a distribuição ordenada das contagens. |

O identificador `g01001` representa o modelo com X2 e X5. Em `top5_stan.csv`, os índices listados em `escolhas_erradas` indicam as posições em que o vetor difere do modelo verdadeiro.

Para variar a realização ou executar uma rodada curta, use `GM93_SEED`, `GM93_AMOSTRAS` (total por ajuste, múltiplo de quatro), `GM93_WARMUP` (por cadeia) ou `GM93_RESULTADOS` (diretório de saída).

## Rodada salva

- **4.1** · [Tabela 1](resultados/4_1_c343607595/tabela_1.csv) · [PIPs](resultados/4_1_c343607595/variaveis.csv) · [Resumo](resultados/4_1_c343607595/resumo.csv)
- **4.2** · [Tabela 2](resultados/4_2_26482e344eee/tabela_2.csv) · [Figura 2](resultados/4_2_26482e344eee/figura_2.pdf) · [PIPs](resultados/4_2_26482e344eee/variaveis.csv) · [Resumo](resultados/4_2_26482e344eee/resumo.csv)

A [síntese para o TCC](../RESULTADOS_TCC.md) reúne os resultados das duas simulações.
