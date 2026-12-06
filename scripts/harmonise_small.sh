#!/bin/bash
# Harmonise, pseudobulk and DE-cache datasets given as arguments (compute node). TMPDIR on Lustre (node /tmp may be full).
export TMPDIR=$HOME/notebooks/lung_fibrosis_claims/data/lung_fibrosis_claims/tmp; mkdir -p $TMPDIR
export PATH=$HOME/.local/share/mamba/envs/mast_rev/bin:$PATH
cd $HOME/notebooks/lung_fibrosis_claims
OK=${OK:-$HOME/notebooks/lung_fibrosis_claims/.venv/bin/oktopy}
for d in "$@"; do
  echo "=== $d harmonise $(date)"; $OK harmonise $d 2>&1; echo "exit $? $(date)"
done
