import csv
import json

# Step 1: Load human ID → NCBI Gene ID
human_to_ncbi = {}
with open("../data/human_ncbi_annotations.txt") as f:
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) == 3 and parts[2] == "NCBIgid":
            human_id, ncbi_id = parts[0], parts[1]
            human_to_ncbi[human_id] = ncbi_id

# Step 2: Load NCBI Gene ID → Symbol
ncbi_to_symbol = {}
with open("../data/Homo_sapiens.gene_info") as f:
    for line in f:
        if line.startswith("#"):
            continue  # skip header
        parts = line.strip().split("\t")
        if len(parts) > 2:
            ncbi_id, symbol = parts[1], parts[2]
            ncbi_to_symbol[ncbi_id] = symbol

# Step 3: Build the final mapping
ortholog_map = {}
with open("../results/orthologs/02_orthologs_dicty_human_best_orthologs_1to1.csv") as f:
    reader = csv.DictReader(f)
    for row in reader:
        dicty_gene = row["dicty_gene_name"]
        human_orthodb_id = row["best_human_id"]

        # Chain the mappings
        ncbi_id = human_to_ncbi.get(human_orthodb_id)
        if not ncbi_id:
            continue
        symbol = ncbi_to_symbol.get(ncbi_id)
        if not symbol:
            continue

        ortholog_map[dicty_gene] = [symbol]

# Step 4: Save as JSON
with open("../data/ortholog_mapping_orthodb.json", "w") as out:
    json.dump(ortholog_map, out, indent=2)

print(f"Saved {len(ortholog_map)} ortholog mappings to ortholog_mapping_orthodb.json")
