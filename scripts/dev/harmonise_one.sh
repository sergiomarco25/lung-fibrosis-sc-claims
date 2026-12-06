#!/bin/bash
# Harmonise one dataset with peak-memory accounting (compute node). Usage: harmonise_one.sh <dataset>
export TMPDIR=$HOME/notebooks/lung_fibrosis_claims/data/lung_fibrosis_claims/tmp; mkdir -p $TMPDIR
export PATH=$HOME/.local/share/mamba/envs/mast_rev/bin:$PATH
cd $HOME/notebooks/lung_fibrosis_claims
mkdir -p logs/expansion
echo "=== $1 harmonise $(date) on $(hostname)"
$HOME/miniconda3/envs/rapids_singlecell/bin/oktopy harmonise $1 > logs/expansion/$1.log 2>&1
echo "exit $? $(date)" >> logs/expansion/$1.log
