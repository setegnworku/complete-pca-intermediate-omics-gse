#!/bin/bash
# Purpose : download the 20 simulated data sets of Christensen et al. (2021) as published by Zhao et al. (2022),
#           https://github.com/zhaotianjing/NN-MM (folder Part1_NNLMM_vs_singlestep/data/), and Zhao et al.'s published
#           NN-GBLUP accuracies (used only to compare our runs with theirs). The data are not redistributed here.
# Output  : <work>/pca_experiment/data/data<k>/{omics.txt,GRM_geno.txt,y.txt,tbv.txt,tbv_m.txt,select_1055_index_data<k>.txt}
#           <work>/zhao_published/accuracy_final.omics_gblup_1200.txt
#           <work>/jwas_experiment/masks/missingIndex.rep<k>.pct0.<10|30|50|70>z.txt  (Zhao et al.'s masks of missing
#           omics, used in 04_missing_omics; renamed to the names the job scripts expect; 80 files, checked to be
#           byte-identical to the masks used for the paper)
#           and the directory layout used by the Julia scripts:
#           <work>/jwas_experiment/{scripts,JWASenv16,results,data,masks,logs}
# Usage   : bash download_zhao_data.sh [work directory, default ../work]
# Adapted from the set-up script used for data sets 11-20 (same URL and files); the copies used for data sets 1-10
# were checked to be byte-identical to a fresh download of data set 1.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
W=${1:-$HERE/../work}
URL=https://raw.githubusercontent.com/zhaotianjing/NN-MM/main/Part1_NNLMM_vs_singlestep
mkdir -p "$W/pca_experiment/data" "$W/zhao_published"
mkdir -p "$W/jwas_experiment/"{scripts,results,data,masks,logs,JWASenv16}
cp "$HERE/../environment/Project.toml" "$HERE/../environment/Manifest.toml" "$W/jwas_experiment/JWASenv16/"
cp "$HERE/nngblup_features.jl" "$HERE/compute_dispersion_v2.jl" "$HERE/pca_reduce.jl" "$W/jwas_experiment/scripts/"
for d in $(seq 1 20); do
  out=$W/pca_experiment/data/data$d
  mkdir -p "$out"
  for f in GRM_geno.txt omics.txt tbv_m.txt tbv.txt y.txt select_1055_index_data$d.txt; do
    curl -sfL --retry 3 -o "$out/$f" "$URL/data/data$d/$f"
  done
  echo "data$d: omics $(wc -l < "$out/omics.txt") x $(head -1 "$out/omics.txt" | wc -w); GRM $(wc -l < "$out/GRM_geno.txt") rows"
done
curl -sfL --retry 3 -o "$W/zhao_published/accuracy_final.omics_gblup_1200.txt" \
  "$URL/results/no_missing/NNGBLUP_results/accuracy_final.omics_gblup_1200.txt"
# Zhao et al.'s masks for missing omics (data sets 1-20; 10, 30, 50 and 70% of the training individuals)
MURL=$URL/nnlmm_script/missing_pattern_i/missing_index
for d in $(seq 1 20); do
  for p in 0.1 0.3 0.5 0.7; do
    curl -sfL --retry 3 -o "$W/jwas_experiment/masks/missingIndex.rep$d.pct${p}0z.txt" "$MURL/missingIndex.pct$p.rep$d.txt"
  done
done
echo "masks: $(ls "$W/jwas_experiment/masks" | wc -l) files"
echo "done: $W"
