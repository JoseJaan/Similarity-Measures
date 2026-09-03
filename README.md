# Similarity-Measures

Medidas de similaridade binária aplicadas ao espaço de rótulos de conjuntos de dados
multirrótulo. Para cada par de rótulos monta-se a tabela de contingência `(a, b, c, d)`,
aplicam-se as medidas e comparam-se os resultados por valor e por ordenação.

## Requisitos

R 4.0 ou superior. `02-contingency.R` e `05-check-measures.R` usam apenas `utils` e
`stats`; `01-select-datasets.R` exige `cluster`, e `03-analyze.R` e `04-controlled.R`
exigem `ggplot2` e `scales`. Verificado em R 4.5.3.

## Um experimento

Todo experimento é uma chamada de `similarities()` seguida das figuras e tabelas que se
quer olhar. Do console:

```r
source("start.R")

sim <- similarities(c("birds", "enron"), c("jaccard", "sokal_michener", "phi"))

plot_distribution(sim)
plot_scatter(sim, "jaccard", "sokal_michener")
plot_by_feature(sim, "local_sparsity")
table_agreement(sim)
```

`sim` é um data frame com uma linha por par de rótulos: a contingência, as
características do par e uma coluna por medida. Toda função de figura e de tabela recebe
esse data frame e devolve o objeto, sem gravar nada. Para o arquivo entrar no texto:

```r
save_figure(plot_correlation(sim), "correlacao-medidas")
save_table(table_summary(sim), "resumo-medidas")
```

Sem argumentos, `similarities()` usa todos os conjuntos já calculados e as 13 medidas do
registro. Uma medida nova não precisa passar pelo registro:

```r
sim <- similarities("birds", list("jaccard", so_d = function(a, b, c, d, n) d / n))
```

As 107 medidas de GATTO (2021) entram do mesmo jeito, e `gatto_ids()` lista os nomes:

```r
sim <- similarities("birds", gatto_measures(c("ample.e", "cole.e.1")))
```

Uma grade de contingência construída à mão, ou uma das grades sintéticas de
`src/synthetic.R`, entra no lugar dos nomes de conjunto e produz um `sim` de mesma forma,
com as mesmas figuras disponíveis:

```r
sim <- similarities(absence_grid(), c("jaccard", "sokal_michener"))
plot_curve(sim, "local_sparsity")
```

## Pipeline

```
Rscript experiments/01-select-datasets.R   seleciona os conjuntos de dados
Rscript experiments/02-contingency.R       contingência de cada conjunto
Rscript experiments/03-analyze.R           figuras e tabelas
Rscript experiments/04-controlled.R        grades sintéticas, sem dados reais
Rscript experiments/05-check-measures.R    verificação das fórmulas
```

`run.sh` roda a sequência inteira. Cada script é uma casca fina sobre as mesmas funções
usadas do console.

| Script | Argumento | Valores | Padrão |
| --- | --- | --- | --- |
| `01` | `--k` | número de conjuntos a selecionar | `10` |
| `02` | `--dataset` | pasta em `data/datasets/`, `selected` ou `all` | `selected` |
| `02` | `--rebuild` | recalcula mesmo com cache | desligado |
| `03` | `--datasets` | nomes separados por vírgula | os selecionados |
| `03` | `--measures` | ids separados por vírgula | todas as registradas |

Duas variáveis de ambiente alteram o padrão: `SIMILARITY_DATA_DIR` aponta para outra
pasta de conjuntos de dados, e `SIMILARITY_OVERLEAF_IMGS` espelha as figuras num projeto
LaTeX. Com a segunda vazia, nada é escrito fora deste repositório.

## As medidas

Treze medidas registradas em `src/measures.R`, todas em pé de igualdade. Qual delas entra
numa análise é decidido na chamada, não no registro.

| Família | Medidas |
| --- | --- |
| Coocorrência | Jaccard, Dice, Ochiai, Simpson, Kulczynski II |
| Inclusiva | Russel-Rao |
| Casamento | Sokal-Michener, Rogers-Tanimoto, Sokal-Sneath V, Hamann |
| Correlação | Yule Q, Phi |
| Informação | NMI |

Sokal-Sneath V é escrita direto da fórmula de CHOI, CHA e TAPPERT (2010). As funções
`sokal.sneath.e.5a` e `5b` de GATTO (2021) escrevem `(a + d)` onde a fórmula pede
`(a + b)`, e `sokal.sneath.e.4a` e `4b` avaliam `a/a+b` como `1 + b`; por isso nenhuma
das quatro é reusada.

## Verificação

`05-check-measures.R` roda 85 verificações: casos extremos com valor deduzido da
definição (rótulos idênticos, complementares, independentes, um rótulo sempre ausente,
entre outros) e as identidades algébricas sobre os pares reais, com tolerância `1e-12`:

- `Dice = 2J/(1+J)`, `Rogers-Tanimoto = SM/(2−SM)`, `Hamann = 2·SM − 1`;
- `Sokal-Sneath V = Ochiai(presenças) × Ochiai(ausências)`;
- `Sokal-Sneath V − Phi = bc/√((a+b)(a+c)(b+d)(c+d))`.

## Estrutura

```
config.R                caminhos, derivados de ROOT_DIR
start.R                 carrega tudo, ponto de entrada do console
data/datasets/          conjuntos de dados, fora do controle de versão
data/datasets-catalog.csv
src/measures.R          registro das medidas: fórmula, nome, família, referência
src/data.R              contingência em cache e similarities()
src/compare.R           verbos de comparação: agreement, discrimination, correlações
src/plots.R             figuras, uma função por figura, devolvem ggplot
src/reports.R           tabelas, uma função por tabela, devolvem data frame
src/synthetic.R         grades de contingência construídas
external/gatto2021/     as 107 medidas de origem
experiments/            cascas finas sobre as funções acima
results/contingency/    uma tabela de contingência por conjunto
figures/  tables/       saída de save_figure() e save_table()
```
