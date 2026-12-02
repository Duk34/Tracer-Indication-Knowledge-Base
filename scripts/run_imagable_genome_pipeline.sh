#!/usr/bin/env bash

set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$PROJECT_ROOT"

if [[ -n "${VIRTUAL_ENV:-}" && -x "${VIRTUAL_ENV}/bin/python" ]]; then
    PYTHON="${VIRTUAL_ENV}/bin/python"
elif [[ -x "$PROJECT_ROOT/.venv/bin/python" ]]; then
    PYTHON="$PROJECT_ROOT/.venv/bin/python"
else
    PYTHON="$(command -v python)"
fi



"$PYTHON" scripts/download_imagable_genome_supplementary_data.py
"$PYTHON" scripts/imagable_genome_data_to_curation_scheme.py
"$PYTHON"  scripts/map_target_UniProtKB_ID_and_species.py \
    -i imageable_genome.csv \
    -o imageable_genome_mapped_uniprot.csv \
    -m fill-missing
"$PYTHON" scripts/get_radionuclides_from_synonyms.py \
    -i imageable_genome_mapped_uniprot.csv \
    -o imageable_genome_mapped_radionuclides.csv \
    -m fill-missing
"$PYTHON" scripts/normalize_tracer_names.py \
    -i imageable_genome_mapped_radionuclides.csv \
    -o imageable_genome_normalized.csv
"$PYTHON" scripts/sort_rows_by_tracer_entry.py \
    -i imageable_genome_normalized.csv \
    -o imageable_genome_sorted.csv