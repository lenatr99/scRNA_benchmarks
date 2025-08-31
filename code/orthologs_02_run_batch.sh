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

default_clade=7742  # Vertebrates for most organisms
dicty_clade=2759    # We need to move down to Eukaryota since we are looking at dicty genes
version=v12
human_id=9606_1
# Loop over each organism and run the command
for organism in "${organisms[@]}"; do
  # Use special clade for dicty
  if [ "$organism" = "dicty" ]; then
    clade=$dicty_clade
    save_data_flag="--save_data"
  else
    clade=$default_clade
    save_data_flag="--save_data"
  fi

  echo "Running for organism: $organism (clade: $clade) (version: $version) (human_id: $human_id)"
  python orthologs_01_csv.py --organism "$organism" --clade "$clade" --version "$version" --human_id "$human_id" $save_data_flag
  echo ""
done


# We also need to get the ids for the human genes from ncbi because the ones in orthoDB file are all over the place and wont match the ids in foundation models.

# Download OrthoDB gene references file if it doesn't exist
orthodb_file="../data/odb12v1_gene_xrefs.tab.gz"
if [ ! -f "$orthodb_file" ]; then
  echo "Downloading OrthoDB gene references file..."
  wget -O "$orthodb_file" "https://data.orthodb.org/current/download/odb12v1_gene_xrefs.tab.gz"
  if [ $? -eq 0 ]; then
    echo "Successfully downloaded $orthodb_file"
  else
    echo "Error: Failed to download $orthodb_file"
    exit 1
  fi
else
  echo "OrthoDB gene references file already exists: $orthodb_file"
fi

human_annotations_file="../data/human_annotations.txt"
human_ncbi_annotations_file="../data/human_ncbi_annotations.txt"

# Check if human annotations file already exists
if [ ! -f "$human_annotations_file" ]; then
  echo "Creating human annotations file..."
  time pigz -dc ../data/odb12v1_gene_xrefs.tab.gz | grep '^9606_1:' > "$human_annotations_file"
else
  echo "Skipping human annotations file creation (already exists: $human_annotations_file)"
fi

# Check if human NCBI annotations file already exists
if [ ! -f "$human_ncbi_annotations_file" ]; then
  echo "Creating human NCBI annotations file..."
  awk -F'\t' '$3 == "NCBIgid"' "$human_annotations_file" > "$human_ncbi_annotations_file"
else
  echo "Skipping human NCBI annotations file creation (already exists: $human_ncbi_annotations_file)"
fi