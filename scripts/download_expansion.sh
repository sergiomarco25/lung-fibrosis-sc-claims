#!/bin/bash
# Expanded core set approved by the user on 2026-12-03 ("go with download and so on"; inventory/SELECTION_PROPOSAL.md,
# Expansion proposal without adams2025 and zhang2026). Each dataset in raw/<id>/ with SOURCE.txt; the GEO series matrix
# (sample characteristics) with each. Resumable (wget -c). Run on a compute node.
set -u
R=$HOME/notebooks/lung_fibrosis_claims/raw
geo(){ g=$1; echo "https://ftp.ncbi.nlm.nih.gov/geo/series/${g:0:${#g}-3}nnn/$g/suppl/$2"; }
mat(){ g=$1; echo "https://ftp.ncbi.nlm.nih.gov/geo/series/${g:0:${#g}-3}nnn/$g/matrix/${g}_series_matrix.txt.gz"; }
gsm(){ s=$1; echo "https://ftp.ncbi.nlm.nih.gov/geo/samples/${s:0:${#s}-3}nnn/$s/suppl/$2"; }
get(){ id=$1; shift; mkdir -p $R/$id; for u in "$@"; do echo "$u" >> $R/$id/SOURCE.txt; wget -nv -c --tries=50 --timeout=60 --waitretry=10 --retry-connrefused -P $R/$id "$u" && echo "ok $id $(basename $u)" || echo "FAIL $id $u"; done; date -I >> $R/$id/SOURCE.txt; }
# human tissue
V=(GSM6598817_SC45 GSM6598818_SC56 GSM6598819_SC87 GSM6598820_SC93 GSM6598821_SC94 GSM6598822_SC153 GSM6598823_SC154 GSM6598824_SC156 GSM6598825_SC174 GSM6598826_SC175 GSM6598827_SC307 GSM6598828_SC313 GSM6598829_SC315 GSM6598830_SC317 GSM6598831_SC323 GSM6598832_SC325 GSM6598833_SC333 GSM6598834_SC334)
get valenzi2023 $(mat GSE214085) $(geo GSE214085 filelist.txt) $(for v in ${V[@]}; do gsm ${v%%_*} ${v}raw_feature_bc_matrix.h5; done)
get zhou2024 $(mat GSE244781) $(geo GSE244781 GSE244781_RAW.tar)
get jaeger2022 $(mat GSE141939) $(for f in barcodes.tsv.gz genes.tsv.gz mtx.gz; do geo GSE141939 GSE141939_Brushes.processed.$f; done)
get derooij2023 $(mat GSE159585) $(geo GSE159585 GSE159585_snRNAseq_raw_counts.csv.gz) $(geo GSE159585 GSE159585_snRNAseq_metadata.csv.gz)
get angeleslopez2025 $(mat GSE283885) $(geo GSE283885 GSE283885_RAW.tar)
get serezani2026 $(mat GSE326573) $(geo GSE326573 GSE326573_RAW.tar)
get habermann2020 $(mat GSE135893) $(for f in matrix.mtx.gz barcodes.tsv.gz genes.tsv.gz IPF_metadata.csv.gz; do geo GSE135893 GSE135893_$f; done)
# blood and lavage
get unterman2024 $(mat GSE233844) $(geo GSE233844 GSE233844_RAW.tar)
get zhao2024 $(mat GSE271789) $(geo GSE271789 GSE271789_RAW.tar) $(geo GSE271789 GSE271789_demuxlet-outputs.zip)
get moore2026 $(mat GSE288459) $(geo GSE288459 GSE288459_RAW.tar)
get markov2025 $(mat GSE303859) $(geo GSE303859 GSE303859_RAW.tar)
# mouse
get enomoto2024 $(mat GSE264278) $(geo GSE264278 GSE264278_RAW.tar)
get hasegawa2024 $(mat GSE274372) $(geo GSE274372 GSE274372_RAW.tar) $(geo GSE274372 GSE274372_cds_object.rds.gz)
get moos2024 $(mat GSE247520) $(geo GSE247520 GSE247520_processed.tar.gz)
get wu2025 $(mat GSE273467) $(geo GSE273467 GSE273467_RAW.tar)
get mayr2024 $(mat GSE207687) $(for f in BLEO_barcodes.txt.gz BLEO_metadata.txt.gz BLEO_raw_counts.mtx.gz PBS_barcodes.txt.gz PBS_metadata.txt.gz PBS_raw_counts.mtx.gz genes.txt.gz; do geo GSE207687 GSE207687_Tcf21Labeled_$f; done)
get tsukui2024 $(mat GSE210341) $(geo GSE210341 GSE210341_RAW.tar) $(geo GSE210341 GSE210341_README_demultiplexing.txt)
get liang2022 $(mat GSE157995) $(geo GSE157995 GSE157995_RAW.tar)
# spatial
get kurche2024 $(mat GSE267521) $(geo GSE267521 GSE267521_Matrix.txt.gz) $(geo GSE267521 GSE267521_RAW.tar)
get vannan2025 $(mat GSE250346) $(geo GSE250346 GSE250346_Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds) $(geo GSE250346 GSE250346_RDS_README.txt)
get blumhagen2026 $(mat GSE282639) $(geo GSE282639 GSE282639_RAW.tar)
get franzen2024 $(mat GSE267904) $(geo GSE267904 GSE267904_RAW.tar)
du -sh $R/*
echo DONE
# Multi-platform series: the series matrix is split per platform (added after the first run).
for x in valenzi2023:GSE214085:GPL18573,GPL24676 zhou2024:GSE244781:GPL18573,GPL20795,GPL24676 derooij2023:GSE159585:GPL20301,GPL24676 habermann2020:GSE135893:GPL18573,GPL20301,GPL24676 zhao2024:GSE271789:GPL20301,GPL34281 wu2025:GSE273467:GPL21626,GPL30172; do
  IFS=: read id g pl <<< "$x"; for p in ${pl//,/ }; do get $id "https://ftp.ncbi.nlm.nih.gov/geo/series/${g:0:${#g}-3}nnn/$g/matrix/$g-${p}_series_matrix.txt.gz"; done; done
