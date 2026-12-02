#!/usr/bin/env bash

set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$PROJECT_ROOT"

BASH="$(command -v bash)"

if [[ -n "${VIRTUAL_ENV:-}" && -x "${VIRTUAL_ENV}/bin/python" ]]; then
    PYTHON="${VIRTUAL_ENV}/bin/python"
elif [[ -x "$PROJECT_ROOT/.venv/bin/python" ]]; then
    PYTHON="$PROJECT_ROOT/.venv/bin/python"
else
    PYTHON="$(command -v python)"
fi




"$BASH" scripts/download_radiopharma.sh
"$PYTHON" scripts/csv_from_downloaded_radiopharma_csvs.py
"$PYTHON"  scripts/map_target_genes_and_species.py \
    -i radiopharma_tracers_from_downloaded_csvs.csv \
    -o radiopharma_tracers_mapped_genes_species.csv \
    -m fill-missing
"$PYTHON" scripts/normalize_tracer_names.py \
    -i radiopharma_tracers_mapped_genes_species.csv \
    -o radiopharma_tracers_normalized.csv
"$PYTHON" scripts/sort_rows_by_tracer_entry.py \
    -i radiopharma_tracers_normalized.csv \
    -o radiopharma_tracers_sorted.csv



