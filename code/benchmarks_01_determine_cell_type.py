import warnings
import sys
import os

# Add the parent directory to the Python path so we can import from src
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import scanpy as sc
import numpy as np
import pandas as pd
import argparse

from src.gene_lists import (
    cell_type,
    regulon_clusters,
    cAMP_genes,
    milestones,
    cell_cycle,
)

# The xor and or are used to determine if one cell can be assigned multiple cell types - xor means NO
GENE_SETS = {
    "cell_type": (cell_type, "xor"),
    "cAMP_genes": (cAMP_genes, "xor"),
    "milestones": (milestones, "or"),
    "regulon_clusters": (regulon_clusters, "or"),
    "cell_cycle": (cell_cycle, "or"),
}

import matplotlib.pyplot as plt

plt.style.context("default")
warnings.simplefilter("ignore", ResourceWarning)


def classify_cells_by_gene_signature(
    adata, gene_sets, gene_sets_name, show_plots=False
):
    """Cell classification using Otsu's thresholding method."""
    prob_df = pd.DataFrame(index=adata.obs_names)
    score_df = pd.DataFrame(index=adata.obs_names)
    assignment_score_df = pd.DataFrame(index=adata.obs_names)
    thresholds_dict = {}

    for cell_type, gene_list in gene_sets.items():
        print(f"\nProcessing {cell_type}...")

        # Calculate signature scores
        genes_mask = adata.var["gene_ids"].isin(gene_list)
        n_genes_found = genes_mask.sum()

        if n_genes_found == 0:
            print(f"  No genes found for {cell_type}")
            continue

        signature_scores = np.asarray(adata[:, genes_mask].X.mean(axis=1)).ravel()
        print(f"  Found {n_genes_found}/{len(gene_list)} genes")
        print(
            f"  Score range: {signature_scores.min():.3f} to {signature_scores.max():.3f}"
        )

        score_df[cell_type] = signature_scores

        # Otsu's thresholding + assignment calculation
        if len(np.unique(signature_scores)) <= 1:
            threshold, above_threshold_amounts, high_score_mask = (
                0.0,
                np.zeros(len(signature_scores)),
                np.zeros(len(signature_scores), dtype=bool),
            )
        else:
            try:
                hist, bin_edges = np.histogram(signature_scores, bins=256)
                bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
                total_weight, total_mean = np.sum(hist), np.sum(
                    bin_centers * hist
                ) / np.sum(hist)

                max_variance, threshold = 0, bin_centers[0]
                for i in range(len(hist)):
                    w0 = np.sum(hist[: i + 1])
                    if w0 == 0 or w0 == total_weight:
                        continue
                    mu0 = np.sum(bin_centers[: i + 1] * hist[: i + 1]) / w0
                    w1 = total_weight - w0
                    mu1 = (total_mean * total_weight - mu0 * w0) / w1
                    variance = w0 * w1 * (mu0 - mu1) ** 2
                    if variance > max_variance:
                        max_variance, threshold = variance, bin_centers[i]

                if show_plots:
                    plt.hist(signature_scores, bins=256)
                    plt.axvline(threshold, color="red")
                    plt.show()
            except:
                threshold = np.median(signature_scores)

            high_score_mask = signature_scores >= threshold
            above_threshold_amounts = np.maximum(
                0,
                (
                    (signature_scores - threshold) / max(threshold, 1e-8)
                    if threshold > 0
                    else signature_scores - threshold
                ),
            )

        print(f"  Threshold: {threshold:.4f}")
        print(
            f"  Selected {high_score_mask.sum()} cells ({high_score_mask.mean()*100:.1f}%)"
        )

        # Store results
        prob_df[cell_type] = np.where(high_score_mask, 1.0, 0.0)
        assignment_score_df[cell_type] = above_threshold_amounts
        thresholds_dict[cell_type] = threshold

    best_cell_type = assignment_score_df.idxmax(axis=1)
    max_above_threshold = assignment_score_df.max(axis=1)
    adata.obs[gene_sets_name] = best_cell_type.where(
        max_above_threshold > 0, other=None
    )

    return adata


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Determine discriminative cell types based on expression of gene sets"
    )
    parser.add_argument(
        "--gene_sets",
        default="cell_type",
        help="Gene sets to use for classification (options: cell_type, cAMP_genes, milestones, regulon_clusters, cell_cycle)",
    )
    parser.add_argument(
        "--show_plots",
        action="store_true",
        default=False,
        help="Show plots",
    )
    args = parser.parse_args()
    if args.gene_sets not in GENE_SETS.keys():
        print(
            f"Error: Unknown gene sets '{args.gene_sets}'. Available options: {', '.join(GENE_SETS.keys())}"
        )
        exit(1)

    gene_sets_ = GENE_SETS[args.gene_sets][0]

    adata = sc.read(filename="../data/AX4.h5ad")
    org_adata = adata.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.scale(adata, max_value=10)
    print(f"Determining {args.gene_sets}...")
    if GENE_SETS[args.gene_sets][1] == "xor":
        adata = classify_cells_by_gene_signature(
            adata,
            gene_sets_,
            args.gene_sets,
            args.show_plots,
        )
        if args.show_plots:
            sc.pl.embedding(
                adata,
                basis="X_uce_umap",
                color=[args.gene_sets],
                title=f"Mean expression of {args.gene_sets}",
                size=5,
                alpha=0.3,
                frameon=False,
                show=False,
                cmap="viridis",
            )
            fig = plt.gcf()
            fig.set_size_inches(15, 5)
            plt.tight_layout()
            plt.show()
        org_adata.obs[args.gene_sets] = adata.obs[args.gene_sets]
        org_adata.write("../data/AX4.h5ad")
    elif GENE_SETS[args.gene_sets][1] == "or":
        for gene_key, gene_list in gene_sets_.items():
            gene_sets = {gene_key: gene_list}
            if len(gene_list) == 0:
                continue

            genes_to_use = []
            if "gene_ids" in adata.var:
                genes_mask = adata.var["gene_ids"].isin(gene_list)
                genes_to_use = adata.var_names[genes_mask].tolist()

            if genes_to_use:
                # Calculate mean expression score and add to obs
                score_name = f'{gene_key.replace(" ", "_").replace("/", "_")}_expr'
                if GENE_SETS[args.gene_sets][1] == "or":
                    adata = classify_cells_by_gene_signature(
                        adata,
                        gene_sets,
                        gene_key,
                        args.show_plots,
                    )
                sc.tl.score_genes(adata, genes_to_use, score_name=score_name)
                if args.show_plots:
                    sc.pl.embedding(
                        adata,
                        basis="X_uce_umap",
                        color=[score_name, gene_key],
                        title=f"Mean expression of {gene_key}",
                        size=5,
                        alpha=0.3,
                        frameon=False,
                        show=False,
                        cmap="viridis",
                    )
                    fig = plt.gcf()
                    fig.set_size_inches(15, 5)
                    plt.tight_layout()
                    plt.show()
            else:
                print(f"Skipping '{gene_key}' as no genes were found in the data.")
            org_adata.obs[gene_key] = adata.obs[gene_key]
        org_adata.write("../data/AX4.h5ad")
