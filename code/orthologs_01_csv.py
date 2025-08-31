"""
Script to generate a CSV file with Dictyostelium gene IDs and their orthologous human gene IDs
"""

import requests
import csv
import time
import argparse
from collections import defaultdict

ORGANISMS = {
    "dicty": "352472_0",
    "rhesus_monkey": "9544_0",
    "pigtailed_macaque": "9541_0",
    "mouse_lemur": "30608_0",
    "mouse": "10090_1",
    "pig": "9823_0",
    "frog": "8364_0",
    "zebrafish": "7955_0",
}  # These are given in the ../data/odb12v1_species.tab.gz file


def get_all_genes_in_species(species_id, version="v12"):
    """Get all genes in a species by counting FASTA headers"""
    url = f"https://data.orthodb.org/{version}/fasta"
    params = {"species": species_id}

    try:
        print(f"Fetching all genes for species {species_id}...")
        time.sleep(1)  # Rate limiting
        response = requests.get(url, params=params)
        response.raise_for_status()

        # Count FASTA headers
        fasta_content = response.text

        header_count = 0
        for line in fasta_content.split("\n"):
            if line.startswith(">"):
                header_count += 1

        return header_count
    except requests.RequestException as e:
        print(f"Error fetching gene data: {e}")
        return 0


def get_orthologs_between_species(species1_id, species2_id, clade=None, version="v12"):
    """Get orthologous genes between two species, with caching option"""

    # Fetch fresh data from API
    url = f"https://data.orthodb.org/{version}/orthologs"
    params = {"species": species1_id, "species2": species2_id}
    if clade:
        params["clade"] = clade

    try:
        print(f"Fetching orthologs between {species1_id} and {species2_id}...")
        time.sleep(1)  # Rate limiting
        response = requests.get(url, params=params)
        response.raise_for_status()
        data = response.json()

        return data.get("data", [])
    except requests.RequestException as e:
        print(f"Error fetching ortholog data: {e}")
        return []


def parse_ortholog_pairs(ortholog_data):
    """Parse ortholog pairs and organize by species"""

    ortholog_pairs = []
    dicty_to_human = defaultdict(list)  # Handle one-to-many relationships

    for ortholog_pair in ortholog_data:
        if len(ortholog_pair) == 2:
            gene1, gene2 = ortholog_pair

            # Determine which is D. discoideum and which is human based on the param field
            if gene1.get("param", "").startswith(ORGANISM_TAXON_ID):
                dicty_gene = gene1
                human_gene = gene2
            else:
                dicty_gene = gene2
                human_gene = gene1

            # Extract gene information
            dicty_id = dicty_gene.get("param", "")
            dicty_name = dicty_gene.get("id", "")
            human_id = human_gene.get("param", "")
            human_name = human_gene.get("id", "")

            pair_info = {
                "dicty_orthodb_id": dicty_id,
                "dicty_gene_name": dicty_name,
                "human_orthodb_id": human_id,
                "human_gene_name": human_name,
            }

            ortholog_pairs.append(pair_info)
            dicty_to_human[dicty_id].append(pair_info)

    return ortholog_pairs, dicty_to_human


def generate_csv_files(ortholog_pairs, dicty_to_human, organism):
    """Generate CSV files with ortholog information"""

    # CSV 1: All ortholog pairs (one-to-many relationships preserved)
    csv_filename = (
        f"../results/orthologs/01_orthologs_{organism}_human_orthologs_all_pairs.csv"
    )

    with open(csv_filename, "w", newline="", encoding="utf-8") as csvfile:
        fieldnames = [
            "dicty_orthodb_id",
            "dicty_gene_name",
            "human_orthodb_id",
            "human_gene_name",
        ]
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)

        writer.writeheader()
        for pair in ortholog_pairs:
            writer.writerow(pair)

    # print(f"Generated {csv_filename} with {len(ortholog_pairs)} ortholog pairs")

    # CSV 2: Unique Dicty genes with their human orthologs (summarized)
    csv_summary_filename = (
        f"../results/orthologs/01_orthologs_{organism}_human_orthologs_summary.csv"
    )

    with open(csv_summary_filename, "w", newline="", encoding="utf-8") as csvfile:
        fieldnames = [
            "dicty_orthodb_id",
            "dicty_gene_name",
            "num_human_orthologs",
            "human_gene_names",
            "human_orthodb_ids",
        ]
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)

        writer.writeheader()
        for dicty_id, human_orthologs in dicty_to_human.items():
            # Get dicty gene name (should be same for all entries)
            dicty_name = human_orthologs[0]["dicty_gene_name"]

            # Collect all human gene information
            human_names = [pair["human_gene_name"] for pair in human_orthologs]
            human_ids = [pair["human_orthodb_id"] for pair in human_orthologs]

            writer.writerow(
                {
                    "dicty_orthodb_id": dicty_id,
                    "dicty_gene_name": dicty_name,
                    "num_human_orthologs": len(human_orthologs),
                    "human_gene_names": "; ".join(human_names),
                    "human_orthodb_ids": "; ".join(human_ids),
                }
            )

    # CSV 3: Human genes with their Dicty orthologs
    human_to_dicty = defaultdict(list)
    for pair in ortholog_pairs:
        human_id = pair["human_orthodb_id"]
        human_to_dicty[human_id].append(pair)

    csv_human_filename = (
        f"../results/orthologs/01_orthologs_human_{organism}_orthologs_summary.csv"
    )

    with open(csv_human_filename, "w", newline="", encoding="utf-8") as csvfile:
        fieldnames = [
            "human_orthodb_id",
            "human_gene_name",
            "num_dicty_orthologs",
            "dicty_gene_names",
            "dicty_orthodb_ids",
        ]
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)

        writer.writeheader()
        for human_id, dicty_orthologs in human_to_dicty.items():
            # Get human gene name (should be same for all entries)
            human_name = dicty_orthologs[0]["human_gene_name"]

            # Collect all dicty gene information
            dicty_names = [pair["dicty_gene_name"] for pair in dicty_orthologs]
            dicty_ids = [pair["dicty_orthodb_id"] for pair in dicty_orthologs]

            writer.writerow(
                {
                    "human_orthodb_id": human_id,
                    "human_gene_name": human_name,
                    "num_dicty_orthologs": len(dicty_orthologs),
                    "dicty_gene_names": "; ".join(dicty_names),
                    "dicty_orthodb_ids": "; ".join(dicty_ids),
                }
            )


def print_statistics(
    ortholog_pairs, dicty_to_human, total_organism_genes, organism_name
):
    """Print summary statistics"""

    print(f"\n=== ORTHOLOG STATISTICS ===")
    print(f"Total ortholog pairs: {len(ortholog_pairs)}")
    print(f"Unique {organism_name} genes with human orthologs: {len(dicty_to_human)}")
    print(
        f"Percentage of {organism_name} genes with human orthologs: {len(dicty_to_human) / total_organism_genes * 100:.2f}%"
    )
    # Count human genes
    unique_human_genes = set(pair["human_orthodb_id"] for pair in ortholog_pairs)
    print(
        f"Unique human genes with {organism_name} orthologs: {len(unique_human_genes)}"
    )

    # Count one-to-many relationships
    multi_ortholog_dicty = sum(
        1 for orthologs in dicty_to_human.values() if len(orthologs) > 1
    )
    print(
        f"{organism_name} genes with multiple human orthologs: {multi_ortholog_dicty}"
    )

    # Count one-to-one relationships
    one_to_one_dicty = sum(
        1 for orthologs in dicty_to_human.values() if len(orthologs) == 1
    )
    print(f"One-to-one {organism_name} orthologs: {one_to_one_dicty}")


def main():
    # Parse command line arguments
    parser = argparse.ArgumentParser(
        description="Generate CSV files with organism-human orthologs"
    )
    parser.add_argument(
        "--organism",
        default="dicty",
        help=f"Organism to use (options: {', '.join(ORGANISMS.keys())}). Default: dicty",
    )
    parser.add_argument(
        "--clade",
        default=None,
        help="Clade to use (options: 2759 (eukaryota), 7742 (Vertebrata)). Default: None",
    )
    parser.add_argument(
        "--version",
        default="v12",
        help="Version of OrthoDB to use (options: v11, v12). Default: v12",
    )
    parser.add_argument(
        "--human_id",
        default="9606_1",
        help="Human ID to use (options: 9606_0, 9606_1). Default: 9606_1",
    )
    parser.add_argument(
        "--save_data",
        action="store_true",
        help="Save the data to the data directory. Default: False",
    )
    args = parser.parse_args()

    # Look up organism in dictionary
    if args.organism not in ORGANISMS:
        print(
            f"Error: Unknown organism '{args.organism}'. Available options: {', '.join(ORGANISMS.keys())}"
        )
        return

    # Set organism taxon ID based on the argument
    global ORGANISM_TAXON_ID
    ORGANISM_TAXON_ID = ORGANISMS[args.organism]

    organism_name = "D. discoideum" if args.organism == "dicty" else args.organism
    print(f"=== Generating CSV Files for {organism_name}-Human Orthologs ===\n")
    total_organism_genes = get_all_genes_in_species(
        ORGANISM_TAXON_ID, version=args.version
    )
    print(f"Total {organism_name} genes: {total_organism_genes}")

    # Get ortholog data (use cached if available)
    print("1. Fetching ortholog data...")
    ortholog_data = get_orthologs_between_species(
        args.human_id, ORGANISM_TAXON_ID, clade=args.clade, version=args.version
    )

    if not ortholog_data:
        print("No ortholog data available. Exiting.")
        return

    print(f"Retrieved {len(ortholog_data)} ortholog pairs")

    # Parse the data
    print("\n2. Parsing ortholog pairs...")
    ortholog_pairs, dicty_to_human = parse_ortholog_pairs(ortholog_data)

    # Generate CSV files
    if args.save_data:
        print("\n3. Generating CSV files...")
        generate_csv_files(ortholog_pairs, dicty_to_human, args.organism)
    else:
        print("\n3. Skipping CSV file generation...")

    # Print statistics
    print_statistics(
        ortholog_pairs, dicty_to_human, total_organism_genes, organism_name
    )


if __name__ == "__main__":
    main()
