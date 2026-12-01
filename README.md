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

Sem argumentos, `similarities()` usa todos os conjuntos já calculados e as 14 medidas do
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
Rscript experiments/06-questions.R         as cinco perguntas de pesquisa
Rscript experiments/07-tcc.R               o recorte do TCC, por questão exploratória
Rscript experiments/08-python-fixtures.R   valores de referência para a biblioteca labelsim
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
| `06` | `--datasets` | nomes separados por vírgula | o bloco pareado |
| `06` | `--contrast` | nomes separados por vírgula | a escada de densidade |
| `06` | `--measures` | ids separados por vírgula | as oito do recorte |
| `06` | `--questions` | `q1` a `q6`, separados por vírgula | todas |
| `07` | `--datasets` | nomes separados por vírgula | os seis do recorte |
| `07` | `--measures` | ids separados por vírgula | as sete do recorte |
| `07` | `--questoes` | `qp1` a `qp7` e `sintese`, separados por vírgula | todas |
| `07` | `--replicates` | réplicas da reamostragem (QP6) e da subamostragem (QP4) de instâncias | `100` |

Duas variáveis de ambiente alteram o padrão: `SIMILARITY_DATA_DIR` aponta para outra
pasta de conjuntos de dados, e `SIMILARITY_OVERLEAF_IMGS` espelha as figuras num projeto
LaTeX. Com a segunda vazia, nada é escrito fora deste repositório.

## As medidas

Catorze medidas registradas em `src/measures.R`, todas em pé de igualdade. Qual delas entra
numa análise é decidido na chamada, não no registro.

| Família | Medidas |
| --- | --- |
| Coocorrência | Jaccard, Dice, Sokal-Sneath I, Ochiai, Simpson, Kulczynski II |
| Inclusiva | Russel-Rao |
| Casamento | Sokal-Michener, Rogers-Tanimoto, Sokal-Sneath V, Hamann |
| Correlação | Yule Q, Phi |
| Informação | NMI |

Sokal-Sneath V é escrita direto da fórmula de CHOI, CHA e TAPPERT (2010). As funções
`sokal.sneath.e.5a` e `5b` de GATTO (2021) escrevem `(a + d)` onde a fórmula pede
`(a + b)`, e `sokal.sneath.e.4a` e `4b` avaliam `a/a+b` como `1 + b`; por isso nenhuma
das quatro é reusada.

## As cinco perguntas de pesquisa

`06-questions.R` responde, cada uma com um experimento declarado, às perguntas:

| | Pergunta | Instrumento |
| --- | --- | --- |
| Q1 | impacto de considerar apenas a coocorrência `a` | `cooccurrence_grid()`, teto `min(p_i, p_j)`, `rank_displacement()` |
| Q2 | efeito da penalização das discordâncias `b`, `c` | `disagreement_grid()`, vão entre Kulczynski II e Ochiai |
| Q3 | sensibilidade a cada componente | `component_sensitivity()`, conferida contra a derivada analítica |
| Q4 | robustez à esparsidade | `absence_grid()` e `pad_contingency()` sobre os conjuntos reais |
| Q5 | rótulos raros e frequentes | `independence_reference()`, correção por acaso |
| Q6 | as oito medidas são redundantes entre si | concordância de valor contra concordância de ranking |

O recorte é de oito medidas: Jaccard, Ochiai, Kulczynski II, Russel-Rao, Sokal-Michener,
Phi, Yule Q e NMI. Três numeradores distintos, `a`, `a + d` e `ad − bc`, mais NMI, que é
a única fora desse esquema.

### O bloco pareado de conjuntos de dados

`select_datasets()` cobre o espaço das propriedades. `select_matched_datasets()` resolve
o problema oposto, que é o desta pergunta: **fixar a estrutura e variar só o domínio**.
Entram os conjuntos com 12 a 30 rótulos e densidade entre 0,03 e 0,10, um por família, e
a escolha se dá em rodadas por domínio, sempre pelo mais próximo do centro do bloco.

| Conjunto | Domínio | Rótulos | Instâncias | Densidade | Cardinalidade | Pares |
| --- | --- | --- | --- | --- | --- | --- |
| HumanGO | biologia | 14 | 3.106 | 0,085 | 1,19 | 91 |
| birds | áudio | 19 | 645 | 0,053 | 1,01 | 171 |
| yahoo_recreation | texto | 22 | 12.828 | 0,065 | 1,43 | 231 |
| ohsumed | biologia | 23 | 13.929 | 0,072 | 1,66 | 253 |

Com a estrutura aproximadamente constante, nenhuma diferença entre os conjuntos pode ser
atribuída a ela, e a repetição do mesmo comportamento em domínios diferentes passa a ser
evidência de que o efeito é propriedade da fórmula. Duas limitações a declarar: o bloco
cobre três domínios, porque imagem e música só existem em disco com estrutura muito
distante da janela; e `MeanIR` não é pareado, entrando como covariável.

Fora do bloco, quatro conjuntos de contraste dão uma escada de densidade de duas ordens
de grandeza para a Q4: `Eurlex-dc` (0,003), `corel16k005` (0,018), `enron` (0,064) e
`Cal500` (0,150).

As saídas vão para `figures/perguntas/` e `tables/perguntas/`, sem tocar no recorte de
treze medidas em `figures/` e `tables/`.

## O recorte do TCC

`07-tcc.R` produz tudo o que o texto do TCC usa: sete medidas, uma ou duas por família
(Jaccard, Ochiai, Russel-Rao, Sokal-Michener, Phi, Yule Q e NMI), sobre seis conjuntos,
um por domínio, com duas ordens de grandeza de densidade e de número de rótulos
(HumanGO, birds, enron, Cal500, corel16k005 e Eurlex-dc). O trabalho é exploratório: não
há hipótese declarada de antemão, e o script se organiza pelas questões que o texto
responde.

| | Questão | Saídas |
| --- | --- | --- |
| QP1 | Como cada medida distribui seus valores, e o que é um valor alto em cada uma? | resumo, distribuições, faixas relativas à independência, concentração, valores indefinidos |
| QP2 | As medidas concordam no valor e na ordem? Quais são equivalentes? | identidades das excluídas, Kulczynski II e Simpson contra Ochiai, concordância par a par, W de Kendall, grupos de medidas |
| QP3 | Como cada termo `a`, `b`, `c`, `d` influencia cada medida? | grades sintéticas, cenários A a E, sensibilidade por componente, efeito de `d` |
| QP4 | Como a esparsidade e as propriedades dos conjuntos afetam cada medida? | divergência por faixa de `d/n`, inflação de `d`, Sokal-Michener e raridade, saturação de Yule Q, propriedades dos conjuntos e intervenções de `src/interventions.R` (subamostragem, remoção de instâncias vazias e de um único rótulo, faixa atingível, parte marginal) |
| QP5 | Coocorrência, associação e informação apontam os mesmos pares? | Jaccard e Ochiai contra Phi, sinal da NMI, referência de independência |
| QP6 | Como as medidas tratam rótulos raros e frequentes? | viés de frequência, estratos e tercis, teto de Russel-Rao, deslocamento de posição, reamostragem |
| QP7 | A estrutura de relações entre rótulos depende da medida? | vizinho mais próximo de cada rótulo por medida, pares exemplares |
| síntese | Há medida mais adequada, ou depende do cenário? | Friedman e Nemenyi sobre os conjuntos, perfil de cada medida |

Cada arquivo leva o prefixo da questão (`qp1-` a `qp7-`, `sintese-`) e vai para
`figures/tcc/` e `tables/tcc/`; a concordância par a par e a reamostragem brutas ficam em
`results/tcc/`. Os conjuntos de dados são a unidade de inferência, porque pares do mesmo
conjunto compartilham rótulos.

Até 2026-10-20 o mesmo script se organizava por hipóteses, e as saídas tinham outros
nomes. Os números não mudaram, só os nomes:

| Saída atual | Nome anterior |
| --- | --- |
| `qp1-resumo-medidas`, `qp1-distribuicao` | `h1-resumo-medidas`, `h1-distribuicao` |
| `qp1-distribuicao-por-conjunto` | `q4-escada-densidade` |
| `qp1-faixas-interpretacao` | `h4-faixas-interpretacao` |
| `qp1-concentracao` | `q4-colapso` |
| `qp1-indefinidos` | `g10-indefinidos` |
| `qp2-identidades` | `hn1-identidades` |
| `qp2-concordancia-medidas` | `h1-concordancia-medidas`, com a coluna Spearman menos Pearson de `q6-concordancia-medidas` |
| `qp2-w-kendall`, `qp2-concordancia-topo`, `qp2-correlacao-medidas` | `h1-w-kendall`, `h1-concordancia-topo`, `h1-correlacao-medidas` |
| `qp2-dendrograma-medidas`, `qp2-grupos-por-conjunto` | `sh4-dendrograma-medidas`, `sh4-grupos-por-conjunto` |
| `qp2-grupos-redundantes` | `q6-grupos-redundantes` |
| `qp3-coocorrencia-marginais-fixas`, `qp3-correlacao-frequencia` | `q1-coocorrencia-marginais-fixas`, `q1-correlacao-frequencia` |
| `qp3-discordancia-magnitude`, `qp3-discordancia-reparticao`, `qp3-discordancia-dados-reais` | as mesmas com prefixo `q2-` |
| `qp3-correlacao-discordancia` | `q2-sensibilidade-discordancia` |
| `qp3-ausencia-sintetica` | `q4-inflacao-d-sintetica` |
| `qp3-sensibilidade-*` | `q3-sensibilidade-*` |
| `qp3-efeito-d`, `qp3-grupos-d` | `sh1-efeito-d`, `sh1-grupos-d` |
| `qp4-divergencia-jaccard-sm`, `qp4-propriedades-conjuntos` | `h3-divergencia-jaccard-sm`, `h3-propriedades` |
| `qp4-inflacao-d-real`, `qp4-estabilidade-ranking`, `qp4-robustez-esparsidade` | as mesmas com prefixo `q4-` |
| `qp4-sokal-michener-raridade`, `qp4-saturacao-yule` | `hn2-raridade`, `hn5-saturacao-yule` |
| `qp5-jaccard-phi`, `qp5-ochiai-phi` | `sh2-jaccard-phi`, `sh2-ochiai-phi` |
| `qp5-sinal-nmi` | `hn4-sinal-nmi` |
| `qp5-referencia-independencia` | `q5-referencia-independencia` |
| `qp6-vies-frequencia` | `q5-vies-frequencia` (tabela), `q5-vies-antes-depois` (figura) |
| `qp6-estratos-frequencia`, `qp6-tercis-frequencia` | as mesmas com prefixo `q5-` |
| `qp6-composicao-topo` | `q1-top20-composicao` |
| `qp6-teto-russell-rao` | `hn3-teto-russell-rao` (tabela), `q1-teto-russell-rao` (figura) |
| `qp6-deslocamento-ranking` | `q1-deslocamento-ranking` |
| `qp6-estabilidade-reamostragem` | `hn6-estabilidade` |
| `qp7-pares-exemplares` | `h4-pares-exemplares` |
| `sintese-friedman-nemenyi`, `sintese-perfil-medidas` | `c-friedman-nemenyi`, `q6-carteira-medidas` |

São novas `qp2-excluidas-coocorrencia`, `qp3-cenarios-controlados` e `qp7-vizinho-mais-proximo`, esta no lugar de `hn7-agrupamento-rotulos`, que fixava o número de grupos em sqrt(q/2).

Em 2026-10-26 a QP4 ganhou as intervenções sobre as características de cada conjunto, em
`src/interventions.R`, com as saídas novas:

| Saída | Característica | O que mede |
| --- | --- | --- |
| `qp4-subamostragem`, `qp4-subamostragem-pares` | número de instâncias | subamostragem sem reposição em frações 1, 1/2, 1/4, ... até o tamanho do menor conjunto; Spearman com o conjunto completo, deriva, pares com `a = 0` |
| `qp4-remocao-vazias`, `qp4-remocao-vazias-conjuntos` | densidade | remoção das instâncias sem rótulo, inverso exato da inflação de `d` |
| `qp4-remocao-isoladas`, `qp4-remocao-isoladas-conjuntos` | rótulos isolados | remoção das instâncias com um único rótulo, que muda `b`, `c` e `d` sem mudar `a` |
| `qp4-faixa-atingivel` | desbalanceamento | faixa de valores que cada medida pode atingir dadas as frequências do par |
| `qp4-scumble-par` | SCUMBLE | Spearman com `p_max / p_min` entre os pares que coocorrem |
| `qp4-parte-marginal` | frequências | Spearman entre o valor observado e o valor sob independência |
| `qp4-correlacao-ausencia`, `qp4-densidade-cardinalidade` | densidade e cardinalidade | correlação com `d/n` por par e com as propriedades entre conjuntos |
| `qp4-sintese` | todas | Spearman mediano de cada medida em cada intervenção |

A subamostragem bruta vai para `results/tcc/subamostragem.csv`. A invariância à escala,
ao subconjunto de rótulos, a remoção de instâncias e a faixa atingível são conferidas na
Parte C de `05-check-measures.R`.

Em 2026-10-28 a QP7 passou a gravar também os dados por conjunto: `qp7-vizinho-por-conjunto`
(sobreposição média de cada medida com as demais, conjunto a conjunto),
`results/tcc/vizinho-mais-proximo.csv` (sobreposição de cada par de medidas em cada conjunto)
e `results/tcc/vizinho-empates.csv` (rótulos com mais de um vizinho empatado, ou sem
vizinho, por medida e conjunto).

Também em 2026-10-28, a síntese trocou os dois critérios que dependiam de parâmetro, a
entropia em 20 faixas e a fração a menos de 0,01 do máximo, pela fração de valores
distintos e pelo IIQ dividido pelo comprimento da escala. `friedman_nemenyi()` arredonda
os valores na oitava casa antes de ordenar, para que erro de ponto flutuante conte como
empate. `sintese-perfil-medidas` passou a trazer a mediana de cada critério, e os valores
por conjunto vão para `results/tcc/sintese-criterios.csv`.

## Verificação

`05-check-measures.R` roda 113 verificações em três partes, com tolerância `1e-12`.

Parte A, casos extremos com valor deduzido da definição: rótulos idênticos,
complementares, independentes, um rótulo sempre ausente, um rótulo raro contido no
frequente, dois rótulos que nunca coocorrem num conjunto esparso.

Parte B, identidades algébricas sobre os pares reais:

- `Dice = 2J/(1+J)`, `Sokal-Sneath I = J/(2−J)`, `Rogers-Tanimoto = SM/(2−SM)`,
  `Hamann = 2·SM − 1`;
- `Sokal-Michener = Russel-Rao + d/n`;
- `Sokal-Sneath V = Ochiai(presenças) × Ochiai(ausências)`;
- `Sokal-Sneath V − Phi = bc/√((a+b)(a+c)(b+d)(c+d))`;
- Kulczynski II e Ochiai como média aritmética e média geométrica de `P(j|i)` e `P(i|j)`,
  do que decorre `Kulczynski II ≥ Ochiai` em todo par.

Parte C, os instrumentos das perguntas de pesquisa, sem os quais um resultado das Q3, Q4
e Q5 poderia ser artefato do próprio instrumento:

- a derivada numérica de `component_slopes()` contra a forma fechada, para Jaccard,
  Russel-Rao, Sokal-Michener e Ochiai;
- `pad_contingency(m)` contra o recálculo da contingência a partir da matriz de rótulos
  com `m` linhas nulas acrescentadas;
- Jaccard, Dice, Ochiai, Simpson e Kulczynski II imóveis sob a inflação de `d`;
- `independence_reference()` preservando as marginais e anulando Phi, Yule Q e NMI, com
  Hamann valendo o previsto `(1 − 2p_i)(1 − 2p_j)`, que é a diferença entre medir
  associação e medir concordância.

## Biblioteca Python

As medidas também estão na biblioteca Python `labelsim`, num repositório próprio
(`MedidasSimilaridades/labelsim`). Ela reúne as 107 medidas de GATTO (2021) e a NMI em duas
variantes, as fórmulas publicadas e a transcrição fiel do código R original.

`08-python-fixtures.R` grava em `results/python-fixtures/` os valores de referência dos
testes da biblioteca, que são as 107 funções de `external/gatto2021/` e as 14 medidas de
`src/measures.R` avaliadas numa grade de tabelas de contingência e nos pares de birds. Os
CSVs são copiados para `labelsim/tests/fixtures/`.

A biblioteca segue a orientação da Tabela 1 de CHOI, CHA e TAPPERT (2010), em que `b` conta
as instâncias com `i` ausente e `j` presente. `src/contingency.R` usa a orientação oposta.
A diferença não altera nenhuma das 14 medidas daqui, que são simétricas em `b` e `c`.

## Estrutura

```
config.R                caminhos, derivados de ROOT_DIR
start.R                 carrega tudo, ponto de entrada do console
data/datasets/          conjuntos de dados, fora do controle de versão
data/datasets-catalog.csv
src/measures.R          registro das medidas: fórmula, nome, família, referência
src/data.R              contingência em cache e similarities()
src/compare.R           verbos de comparação: agreement, discrimination, correlações
src/sensitivity.R       sensibilidade por componente e referência de independência
src/plots.R             figuras, uma função por figura, devolvem ggplot
src/reports.R           tabelas, uma função por tabela, devolvem data frame
src/questions.R         figuras e tabelas específicas das cinco perguntas
src/exploration.R       figuras e tabelas das questões do TCC
src/synthetic.R         grades de contingência construídas
external/gatto2021/     as 107 medidas de origem
experiments/            cascas finas sobre as funções acima
results/contingency/    uma tabela de contingência por conjunto
results/python-fixtures/ valores de referência para os testes da biblioteca labelsim
figures/  tables/       saída de save_figure() e save_table()
figures/perguntas/      saída de 06-questions.R
tables/perguntas/
figures/tcc/            saída de 07-tcc.R
tables/tcc/
results/tcc/
```
