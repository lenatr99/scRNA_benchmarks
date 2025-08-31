#!/bin/bash

# List of organisms to process
organisms=(
dicty
rhesus_monkey
pigtailed_macaque
mouse_lemur
mouse
pig
frog
zebrafish
)

# Loop over each organism and run the command
for organism in "${organisms[@]}"; do

  echo "Running for organism: $organism"
  python orthologs_03_find_best.py --organism "$organism" \
    | tee "../results/orthologs/orthologs_${organism}.txt"
  echo ""
done

