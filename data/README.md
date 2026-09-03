# Dados

## O que está versionado

Apenas `datasets-catalog.csv`, com 17 KB e uma linha para cada um dos 91 conjuntos
benchmark. É dele que o código lê `LabelStart` e `LabelEnd`, os limites das colunas de
rótulo dentro do CSV de cada conjunto, e é sobre ele que `01-select-datasets.R` roda a
seleção. As colunas relevantes:

| Coluna | Uso |
|---|---|
| `Name` | Nome canônico do conjunto; define a correspondência com a pasta em `datasets/` |
| `Domain` | Domínio de aplicação, usado no critério de diversidade da seleção |
| `LabelStart`, `LabelEnd` | Índices da primeira e da última coluna de rótulo no CSV |
| `Labels`, `Instances`, `Cardinality`, `Density`, `Mean.IR`, `Scumble`, `TCS` | Espaço de propriedades do k-medoides |

As demais colunas do catálogo não são usadas. Em particular `ULD` foi descartada por ser
inconsistente entre os dois catálogos disponíveis, e `xn`, `yn`, `gridn` e `max.neigbors`
dimensionam um mapa de Kohonen que não faz parte deste trabalho. Três linhas do catálogo
têm defeitos conhecidos, corrigidos em código; o README da raiz explica quais.

## O que não está versionado

A pasta `datasets/` está no `.gitignore`. São 18 pacotes de conjuntos de dados que somam
cerca de 162 GB, o que não cabe em um repositório git.

Origem: a pasta compartilhada indicada no `instrucao.txt` do projeto, com os pacotes já
tratados e verificados pela coorientadora. Para reproduzir o experimento, baixe os
conjuntos e coloque cada um em `data/datasets/<nome>/`, ou aponte
`SIMILARITY_DATA_DIR` para onde eles já estiverem.

## Estrutura esperada de cada conjunto

O código lê exatamente quatro arquivos por conjunto:

| Arquivo | Para quê |
|---|---|
| `<nome>.csv` | O conjunto completo. As colunas `LabelStart..LabelEnd` formam a matriz binária de rótulos |
| `dataset-measures.csv` | Conferência das propriedades globais recalculadas de `M` |
| `label-measures.csv` | Conferência da contagem de positivos de cada rótulo |
| `dependency_diversity.csv` | Origem de `rDep` |

Um conjunto sem `<nome>.csv` ou sem `dataset-measures.csv` é simplesmente ignorado por
`list_datasets()`, e não entra na execução.

Os pacotes trazem também `<nome>.arff`, `<nome>.xml`, `<nome>-treated.csv`,
`input-info.csv`, `label-names.csv`, `label-sets.csv` e as subpastas `Iterative/` e
`Stratified/` com as dobras de validação cruzada. **Nada disso é lido.** As duas subpastas
de dobras respondem por praticamente todo o volume em disco: em `yahoo_social`, por
exemplo, são 24 GB dos 25 GB da pasta, contra 1,2 GB do CSV que o código de fato abre.

A matriz de rótulos nunca é reconstruída a partir de `label-sets.csv`, ainda que o
resultado fosse idêntico e muito mais barato: ler o dado bruto faz parte do procedimento
experimental, e os arquivos auxiliares servem só como conferência independente de que o
recorte de colunas está correto.
