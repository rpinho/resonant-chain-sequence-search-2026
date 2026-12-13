#!/bin/bash
# Reproduce everything. Order follows FREEZE.md: nulls -> injections (controls) -> scoring -> ladder.
# Set FETCH=1 to re-query the archive/ExoFOP (tables change over time; the frozen run used data/raw/MANIFEST.txt).
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-.venv/bin/python}
export NUMBA_NUM_THREADS=${NUMBA_NUM_THREADS:-6}
[ "${FETCH:-0}" = 1 ] && src/fetch.sh
mkdir -p data/raw/oeis results/nulls
[ -f data/raw/oeis/stripped.gz ] || { curl -sSL -o data/raw/oeis/stripped.gz https://oeis.org/stripped.gz; curl -sSL -o data/raw/oeis/names.gz https://oeis.org/names.gz; }
$PY -I src/build_dictionary.py data/raw/oeis results/dictionary_rebuilt.json
cmp <($PY -I -c "import json;d=json.load(open('dictionary/dictionary.json'));print(json.dumps(d['entries']))") \
    <($PY -I -c "import json;d=json.load(open('results/dictionary_rebuilt.json'));print(json.dumps(d['entries']))") \
  && echo "dictionary rebuild identical" || echo "WARNING: OEIS changed; the frozen dictionary/dictionary.json is used"
$PY -I src/build_systems.py data/raw results
for c in archive koi toi; do $PY -I src/nulls.py data/raw results $c; done
for c in archive koi toi; do $PY -I src/injections.py data/raw results $c; done
for c in archive koi toi; do $PY -I src/score.py data/raw results $c; done
# ladder.py writes known_chains.csv and injections.csv, which injections_ladder.py needs; ladder.py then reads
# eps_full_table.csv on its second pass (A3/A4 limits).
$PY -I src/ladder.py data/raw results
$PY -I src/injections_ladder.py data/raw results
$PY -I src/ladder.py data/raw results
$PY -I src/robustness.py data/raw results
$PY -m pytest -q tests
