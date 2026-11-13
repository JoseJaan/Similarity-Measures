#!/bin/sh
# Executa o pipeline completo: selecao, contingencia, analise, experimento controlado,
# verificacao das medidas, as cinco perguntas de pesquisa e o recorte do TCC.
#
# Uso: ./run.sh
#
# Variaveis de ambiente reconhecidas:
#   SIMILARITY_DATA_DIR       outra pasta de datasets, no lugar de data/datasets
#   SIMILARITY_OVERLEAF_IMGS  espelha as figuras no projeto LaTeX do TCC
set -e
cd "$(dirname "$0")"

if ! command -v Rscript > /dev/null 2>&1; then
  echo "Rscript nao encontrado. Instale o R: sudo apt install r-base" >&2
  exit 1
fi

DATA="${SIMILARITY_DATA_DIR:-data/datasets}"
if [ ! -d "$DATA" ]; then
  echo "Pasta de datasets nao encontrada em $DATA. Veja data/README.md." >&2
  exit 1
fi

Rscript experiments/01-select-datasets.R
Rscript experiments/02-contingency.R
Rscript experiments/03-analyze.R
Rscript experiments/04-controlled.R
Rscript experiments/05-check-measures.R
Rscript experiments/06-questions.R
Rscript experiments/07-tcc.R
