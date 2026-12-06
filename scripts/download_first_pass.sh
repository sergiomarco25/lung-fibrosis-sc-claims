#!/bin/bash
# First-pass downloads approved by the user on 2026-12-03 (inventory/SELECTION_PROPOSAL.md). Each dataset in its own raw/<id>/ folder,
# with SOURCE.txt (URLs, date). Resumable (wget -c). Run on a compute node: srun ... bash scripts/download_first_pass.sh
set -u
R=$HOME/notebooks/lung_fibrosis_claims/raw
geo(){ g=$1; echo "https://ftp.ncbi.nlm.nih.gov/geo/series/${g:0:${#g}-3}nnn/$g/suppl/$2"; }
get(){ id=$1; shift; mkdir -p $R/$id; for u in "$@"; do echo "$u" >> $R/$id/SOURCE.txt; wget -nv -c --tries=50 --timeout=60 --waitretry=10 --retry-connrefused -P $R/$id "$u" && echo "ok $id $(basename $u)" || echo "FAIL $id $u"; done; date -I >> $R/$id/SOURCE.txt; }
get natri2024 https://datasets.cellxgene.cziscience.com/c3d9262e-0dc5-4eca-bf20-56e6d96d0306.h5ad
get adams2020 $(for f in RawCounts_Sparse.mtx.gz AllCells.GeneIDs.txt.gz AllCells.cellBarcodes.txt.gz AllCells.Samples.CellType.MetadataTable.txt.gz; do geo GSE136831 GSE136831_$f; done)
get reyfman2019 $(geo GSE122960 GSE122960_RAW.tar)
get ediga2025 $(geo GSE279404 GSE279404_RAW.tar) $(geo GSE279404 GSE279404_All_metadata.csv.gz)
get strunz2020 $(for p in WholeLung HighResolution; do for f in barcodes.txt.gz cellinfo.csv.gz genes.txt.gz rawcounts.mtx.gz; do geo GSE141259 GSE141259_${p}_$f; done; done)
get truchi2025 $(geo GSE234197 GSE234197_RAW.tar) $(geo GSE234197 GSE234197_HTOs_assignment.xlsx)
get peyser2019 $(geo GSE129605 GSE129605_RAW.tar)
get aran2019 $(geo GSE111664 GSE111664_RAW.tar)
for g in GSE136831 GSE122960 GSE279404 GSE141259 GSE234197 GSE129605 GSE111664; do :; done
du -sh $R/*
echo DONE
