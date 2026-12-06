#!/bin/bash
# oktopy from the project .venv (0.3.3, species restriction). Steps pseudobulk -> atlas for every dataset of [pipeline] datasets (compute node, one process per step).
export TMPDIR=$HOME/notebooks/lung_fibrosis_claims/data/lung_fibrosis_claims/tmp; mkdir -p $TMPDIR
export PATH=$HOME/.local/share/mamba/envs/mast_rev/bin:$PATH
cd $HOME/notebooks/lung_fibrosis_claims
$HOME/notebooks/lung_fibrosis_claims/.venv/bin/oktopy run --from ${1:-pseudobulk} ${2:+--to $2} 2>&1
echo "exit $? $(date)"
