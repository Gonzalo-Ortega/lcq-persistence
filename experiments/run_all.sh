#!/bin/bash
# Every experiment, check, figure and table, from the repository root:
#
#   experiments/run_all.sh
#
# The GAP comparison (gap_baseline.py) needs SageMath with GAP's nq, and is
# skipped without it. About 15 minutes in all, a third of it in GAP; memory
# stays under 3 GB.
set -e
cd "$(dirname "$0")/.."
python=${PYTHON:-python3}

$python experiments/run_experiments.py all

if $python -c 'import sage' 2> /dev/null; then
    for name in X2 Y2 X3 Y3 torus klein rp2w handmade links molecules; do
        $python experiments/gap_baseline.py $name # one GAP session each
    done
else
    echo 'no SageMath: gap_baseline.py skipped'
fi

$python experiments/check_results.py || true # the failed checks are listed
$python experiments/make_figures.py
$python experiments/make_tables.py
$python experiments/make_paper_tables.py
