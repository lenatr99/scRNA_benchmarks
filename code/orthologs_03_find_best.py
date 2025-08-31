"""
Script to determine the best 1-to-1 ortholog for each organism gene
using multiple strategies and confidence scoring
"""

import pandas as pd
import argparse
import json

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

gene_counts = json.load(open("../results/orthologs/gene_counts.json", "r"))

def load_ortholog_data(organism):
    """Load the ortholog data from CSV files"""
    print("Loading ortholog data...")

    # Load the summary data
    organism_summary = pd.read_csv(
        f"../results/orthologs/01_orthologs_{organism}_human_orthologs_summary.csv"
    )
    human_summary = pd.read_csv(
        f"../results/orthologs/01_orthologs_human_{organism}_orthologs_summary.csv"
    )
    all_pairs = pd.read_csv(
        f"../results/orthologs/01_orthologs_{organism}_human_orthologs_all_pairs.csv"
    )

    organism_name = "D. discoideum" if organism == "dicty" else organism
    print(f"Loaded {len(organism_summary)} {organism_name} genes")
    print(f"Loaded {len(human_summary)} human genes")
    print(f"Loaded {len(all_pairs)} ortholog pairs")

    return organism_summary, human_summary, all_pairs


def strategy_1_already_unique(organism_summary):
    """Strategy 1: Genes that already have only 1 human ortholog"""
    unique_orthologs = organism_summary[organism_summary["num_human_orthologs"] == 1].copy()

    # Parse the single ortholog information
    unique_orthologs["best_human_gene"] = unique_orthologs["human_gene_names"]
    unique_orthologs["best_human_id"] = unique_orthologs["human_orthodb_ids"]
    unique_orthologs["confidence_score"] = 1.0  # Perfect confidence for 1-to-1
    unique_orthologs["selection_method"] = "unique_ortholog"

    print(f"Strategy 1: {len(unique_orthologs)} genes with unique orthologs")
    return unique_orthologs[
        [
            "dicty_orthodb_id",
            "dicty_gene_name",
            "best_human_gene",
            "best_human_id",
            "confidence_score",
            "selection_method",
        ]
    ]


def strategy_2_reciprocal_best_hit(organism_summary, human_summary):
    """Strategy 2: Reciprocal best hit - genes that are each other's best ortholog"""
    print("Strategy 2: Finding reciprocal best hits...")

    # Find human genes that have only 1 organism ortholog
    human_unique = human_summary[human_summary["num_dicty_orthologs"] == 1]
    human_to_organism = {}
    for _, row in human_unique.iterrows():
        human_to_organism[row["human_orthodb_id"]] = row["dicty_orthodb_ids"]

    reciprocal_hits = []

    # Check organism genes with multiple human orthologs
    multi_orthologs = organism_summary[organism_summary["num_human_orthologs"] > 1]

    for _, organism_row in multi_orthologs.iterrows():
        organism_id = organism_row["dicty_orthodb_id"]
        human_ids = organism_row["human_orthodb_ids"].split("; ")
        human_names = organism_row["human_gene_names"].split("; ")

        # Check if any of the human orthologs point back uniquely to this organism gene
        for i, human_id in enumerate(human_ids):
            if human_id in human_to_organism and human_to_organism[human_id] == organism_id:
                reciprocal_hits.append(
                    {
                        "dicty_orthodb_id": organism_id,
                        "dicty_gene_name": organism_row["dicty_gene_name"],
                        "best_human_gene": human_names[i],
                        "best_human_id": human_id,
                        "confidence_score": 0.95,  # High confidence for reciprocal hits
                        "selection_method": "reciprocal_best_hit",
                    }
                )
                break

    reciprocal_df = pd.DataFrame(reciprocal_hits)
    print(f"Strategy 2: Found {len(reciprocal_df)} reciprocal best hits")
    return reciprocal_df


def strategy_3_human_gene_specificity(organism_summary, human_summary):
    """Strategy 3: Choose human ortholog with fewest organism orthologs (most specific)"""
    print("Strategy 3: Selecting most specific human orthologs...")

    # Create mapping of human gene specificity
    human_specificity = {}
    for _, row in human_summary.iterrows():
        human_specificity[row["human_orthodb_id"]] = row["num_dicty_orthologs"]

    specific_orthologs = []

    # Process genes not yet assigned
    multi_orthologs = organism_summary[organism_summary["num_human_orthologs"] > 1]

    for _, organism_row in multi_orthologs.iterrows():
        organism_id = organism_row["dicty_orthodb_id"]
        human_ids = organism_row["human_orthodb_ids"].split("; ")
        human_names = organism_row["human_gene_names"].split("; ")

        # Find the human gene with the fewest organism orthologs
        best_specificity = float("inf")
        best_human_idx = 0

        for i, human_id in enumerate(human_ids):
            specificity = human_specificity.get(human_id, float("inf"))
            if specificity < best_specificity:
                best_specificity = specificity
                best_human_idx = i

        # Calculate confidence based on specificity
        confidence = 1.0 / (
            1.0 + best_specificity * 0.1
        )  # Lower specificity = lower confidence

        specific_orthologs.append(
            {
                "dicty_orthodb_id": organism_id,
                "dicty_gene_name": organism_row["dicty_gene_name"],
                "best_human_gene": human_names[best_human_idx],
                "best_human_id": human_ids[best_human_idx],
                "confidence_score": confidence,
                "selection_method": f"most_specific_human(n={best_specificity})",
                "human_ortholog_count": best_specificity,
            }
        )

    specific_df = pd.DataFrame(specific_orthologs)
    print(f"Strategy 3: Assigned {len(specific_df)} genes based on human specificity")
    return specific_df


def strategy_4_first_ortholog_fallback(organism_summary):
    """Strategy 4: Fallback - choose first ortholog for remaining genes"""
    print("Strategy 4: Fallback to first ortholog for remaining genes...")

    fallback_orthologs = []

    multi_orthologs = organism_summary[organism_summary["num_human_orthologs"] > 1]

    for _, organism_row in multi_orthologs.iterrows():
        human_names = organism_row["human_gene_names"].split("; ")
        human_ids = organism_row["human_orthodb_ids"].split("; ")

        fallback_orthologs.append(
            {
                "dicty_orthodb_id": organism_row["dicty_orthodb_id"],
                "dicty_gene_name": organism_row["dicty_gene_name"],
                "best_human_gene": human_names[0],
                "best_human_id": human_ids[0],
                "confidence_score": 0.5,  # Low confidence for fallback
                "selection_method": "first_ortholog_fallback",
            }
        )

    fallback_df = pd.DataFrame(fallback_orthologs)
    print(f"Strategy 4: Fallback assignment for {len(fallback_df)} genes")
    return fallback_df


def combine_strategies_with_priority(strategy_results):
    """Combine results from different strategies with priority order"""
    print("\nCombining strategies with priority order...")

    # Priority order: 1 > 2 > 3 > 4
    combined = pd.DataFrame()
    assigned_genes = set()

    for i, (strategy_name, df) in enumerate(strategy_results.items(), 1):
        if df.empty:
            continue

        # Only include genes not yet assigned
        new_assignments = df[~df["dicty_orthodb_id"].isin(assigned_genes)]

        if not new_assignments.empty:
            combined = pd.concat([combined, new_assignments], ignore_index=True)
            assigned_genes.update(new_assignments["dicty_orthodb_id"])
            print(
                f"  Strategy {i} ({strategy_name}): Added {len(new_assignments)} new assignments"
            )

    return combined


def analyze_confidence_distribution(best_orthologs):
    """Analyze the confidence distribution of assignments"""
    print(f"\n=== CONFIDENCE ANALYSIS ===")

    # Confidence distribution
    confidence_bins = pd.cut(
        best_orthologs["confidence_score"],
        bins=[0, 0.5, 0.7, 0.8, 0.9, 1.0],
        labels=[
            "Low (0.0-0.5)",
            "Medium (0.5-0.7)",
            "Good (0.7-0.8)",
            "High (0.8-0.9)",
            "Very High (0.9-1.0)",
        ],
    )

    print(f"\nConfidence distribution:")
    confidence_counts = confidence_bins.value_counts().sort_index()
    for conf_range, count in confidence_counts.items():
        percentage = (count / len(best_orthologs)) * 100
        print(f"  {conf_range}: {count} genes ({percentage:.1f}%)")

    print(f"\nOverall statistics:")
    print(f"  Mean confidence: {best_orthologs['confidence_score'].mean():.3f}")
    print(f"  Median confidence: {best_orthologs['confidence_score'].median():.3f}")
    print(
        f"  High confidence (>0.8): {(best_orthologs['confidence_score'] > 0.8).sum()} genes"
    )


def main():
    """Main function to find best 1-to-1 orthologs"""
    
    # Parse command line arguments
    parser = argparse.ArgumentParser(
        description="Find best 1-to-1 orthologs for organism genes"
    )
    parser.add_argument(
        "--organism",
        default="dicty",
        help=f"Organism to use (options: {', '.join(ORGANISMS.keys())}). Default: dicty",
    )
    args = parser.parse_args()

    # Look up organism in dictionary
    if args.organism not in ORGANISMS:
        print(
            f"Error: Unknown organism '{args.organism}'. Available options: {', '.join(ORGANISMS.keys())}"
        )
        return

    organism_name = "D. discoideum" if args.organism == "dicty" else args.organism
    print(f"=== Finding Best 1-to-1 Orthologs for {organism_name} Genes ===\n")

    # Load data
    organism_summary, human_summary, all_pairs = load_ortholog_data(args.organism)

    print(
        f"\nStarting with {len(organism_summary)} {organism_name} genes with human orthologs"
    )
    print(
        f"  {(organism_summary['num_human_orthologs'] == 1).sum()} already have unique orthologs"
    )
    print(
        f"  {(organism_summary['num_human_orthologs'] > 1).sum()} have multiple orthologs"
    )

    # Apply strategies in order of confidence
    print(f"\n=== APPLYING ORTHOLOG SELECTION STRATEGIES ===")

    strategy_results = {}

    # Strategy 1: Already unique orthologs
    strategy_results["unique"] = strategy_1_already_unique(organism_summary)

    # Strategy 2: Reciprocal best hits
    strategy_results["reciprocal"] = strategy_2_reciprocal_best_hit(
        organism_summary, human_summary
    )

    # Strategy 3: Human gene specificity
    strategy_results["specificity"] = strategy_3_human_gene_specificity(
        organism_summary, human_summary
    )

    # Combine strategies with priority
    best_orthologs = combine_strategies_with_priority(strategy_results)

    # For any remaining genes, use fallback strategy
    assigned_genes = set(best_orthologs["dicty_orthodb_id"])
    remaining_genes = organism_summary[
        ~organism_summary["dicty_orthodb_id"].isin(assigned_genes)
    ]

    if not remaining_genes.empty:
        print(
            f"\nApplying fallback strategy for {len(remaining_genes)} remaining genes..."
        )
        fallback_results = strategy_4_first_ortholog_fallback(remaining_genes)
        best_orthologs = pd.concat(
            [best_orthologs, fallback_results], ignore_index=True
        )

    # Filter to only include genes with confidence > 0.7
    high_confidence_orthologs = best_orthologs[best_orthologs["confidence_score"] > 0.7].copy()
    
    # Analyze results
    print(f"\n=== RESULTS SUMMARY ===")
    print(
        f"Successfully assigned best orthologs for {len(best_orthologs)} {organism_name} genes"
    )
    print(
        f"Coverage: {len(best_orthologs) / len(organism_summary) * 100:.1f}% of genes with orthologs"
    )
    
    print(f"\n=== HIGH CONFIDENCE FILTERING (>0.7) ===")
    print(
        f"High confidence orthologs (>0.7): {len(high_confidence_orthologs)} genes"
    )
    print(
        f"High confidence coverage: {len(high_confidence_orthologs) / len(organism_summary) * 100:.1f}% of genes with orthologs"
    )

    # Analyze confidence distribution
    analyze_confidence_distribution(best_orthologs)

    # Save results - only the high confidence ones
    output_file = (
        f"../results/orthologs/02_orthologs_{args.organism}_human_best_orthologs_1to1.csv"
    )
    high_confidence_orthologs.to_csv(output_file, index=False)
    print(f"\nHigh confidence results (>0.7) saved to: {output_file}")

    print(f"Percentage of genes with orthologs: {len(high_confidence_orthologs) / gene_counts[args.organism] * 100:.1f}%")

    return high_confidence_orthologs


if __name__ == "__main__":
    results = main()
