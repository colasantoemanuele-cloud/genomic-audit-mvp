#!/bin/sh
# Esegue in locale (Linux) i passi di .github/workflows/test.yml su una copia pulita della copia di lavoro,
# con Python 3.12 e 3.13. Windows e macOS non sono eseguibili qui (dichiarato).
REPO=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
for py in 3.12 3.13; do
  D=${GA_ANALISI:-$HOME/genomic-audit-analisi}/ci/py$py; rm -rf $D; mkdir -p $D
  (cd $REPO && git ls-files -co --exclude-standard -z | xargs -0 -I{} cp --parents {} $D/)
  cd $D
  echo "== Python $py $(date)"
  UV_PROJECT_ENVIRONMENT=$D/.venv uv sync --python $py --extra dev --extra pathway 2>&1 | tail -2
  uv run --python $py ruff check . 2>&1 | tail -1
  nice -n 5 uv run --python $py pytest -q -n 4 -p no:cacheprovider -m "not slow" 2>&1 | tail -2
done
