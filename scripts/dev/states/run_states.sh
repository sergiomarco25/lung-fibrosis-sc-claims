#!/bin/bash
# Round 4: state labels (author or transferred), marker agreement and state pseudobulk for the given datasets, one after
# the other, on a compute node. Models must be trained first (oktopy states train human mouse).
# Usage: srun ... scripts/dev/states/run_states.sh DATASET...
cd "$HOME/notebooks/lung_fibrosis_claims" || exit 1
OK=${OK:-$HOME/notebooks/lung_fibrosis_claims/.venv/bin/oktopy}
mkdir -p logs/states
for ds in "$@"; do
  start=$(date +%s)
  "$OK" states "$ds" > "logs/states/$ds.log" 2>&1
  echo "$ds exit $? in $(( $(date +%s) - start )) s" | tee -a logs/states/summary.log
done
