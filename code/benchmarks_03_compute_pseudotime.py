"""
Compute pseudotime for all embeddings and create trajectory conservation plots.
"""

import warnings
import os
import argparse
import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
import random
from sklearn.preprocessing import StandardScaler
from tqdm.auto import tqdm

# Set random seeds
random.seed(0)
np.random.seed(0)
os.environ["PYTHONHASHSEED"] = "42"

warnings.filterwarnings("ignore")
plt.style.use("default")


def lins_concordance(y_true, y_pred):
    """
    Lin's concordance correlation coefficient (ρ_c).
    Returns a value in [-1, 1]; 1 → perfect agreement.
    """
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)

    mean_true, mean_pred = y_true.mean(), y_pred.mean()
    var_true, var_pred = y_true.var(ddof=1), y_pred.var(ddof=1)
    cov = np.cov(y_true, y_pred, ddof=1)[0, 1]

    numerator = 2 * cov
    denominator = var_true + var_pred + (mean_true - mean_pred) ** 2
    return numerator / denominator


def _spearman_metric(a, b):
    """Robust Spearman correlation that handles NaNs."""
    r, _ = spearmanr(a, b, nan_policy="omit")
    return r


def _stratified_sample_indices(groups, rng):
    """Return bootstrap indices sampled WITH replacement, stratified by groups."""
    groups = np.asarray(groups)
    idx = np.arange(groups.size)
    boot_idx = []
    for g in np.unique(groups):
        g_idx = idx[groups == g]
        boot_idx.append(rng.choice(g_idx, size=g_idx.size, replace=True))
    return np.concatenate(boot_idx)


def _flip_if_needed(y, pt):
    """Flip pseudotime orientation if Spearman vs y is negative."""
    r = _spearman_metric(y, pt)
    if r < 0:
        # invert orientation
        pt = pt.max() - pt
    return pt


def normalize_root_probs(scores):
    """Normalize root scores to probabilities, falling back to uniform if degenerate."""
    # Shift to positive and normalize; falling back to uniform if degenerate
    s = np.asarray(scores, dtype=float)
    s = s - s.min() + 1e-6
    p = s / s.sum()
    if not np.isfinite(p).all() or (p.sum() <= 0):
        p = np.ones_like(s) / s.size
    return p


def precompute_pseudotime_candidates_fast(
    adata_method, cell_subset, candidate_roots, scale=20.0
):
    """
    Fast precomputation: do diffmap once, then only DPT per root.
    Returns matrix of shape (n_roots, n_cells_in_subset).
    """
    idx_subset = adata_method.obs_names.get_indexer(cell_subset)
    y_all = adata_method.obs.loc[cell_subset, "real_time_h"].to_numpy()

    # neighbors already computed; do diffmap ONCE
    if "X_diffmap" not in adata_method.obsm:
        sc.tl.diffmap(adata_method)

    pts = np.empty((len(candidate_roots), idx_subset.size), dtype=np.float32)
    for i, rp in enumerate(candidate_roots):
        adata_method.uns["iroot"] = int(rp)
        sc.tl.dpt(adata_method)  # uses existing diffmap
        pt = adata_method.obs["dpt_pseudotime"].to_numpy()[idx_subset]
        pts[i] = _flip_if_needed(y_all, pt) * scale
    return pts


def bootstrap_ci(
    y,
    x,
    metric_fn,
    groups=None,
    n_boot=1000,
    alpha=0.05,
    seed=0,
    show_progress=False,
    desc="Bootstrap",
):
    """Compute bootstrap confidence interval for a metric."""
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    rng = np.random.default_rng(seed)
    stats = np.empty(n_boot, dtype=float)
    iterator = range(n_boot)
    if show_progress:
        iterator = tqdm(iterator, desc=desc, leave=False)
    for i in iterator:
        if groups is None:
            idx = rng.integers(0, y.size, size=y.size)
        else:
            idx = _stratified_sample_indices(groups, rng)
        stats[i] = metric_fn(y[idx], x[idx])
    lo = np.quantile(stats, alpha / 2)
    hi = np.quantile(stats, 1 - alpha / 2)
    return lo, hi, stats


def bootstrap_ci_cells_and_roots(
    y,
    pt_matrix,  # shape (n_roots, n_cells)
    groups=None,
    root_probs=None,  # weights for candidate roots (sum to 1) or None for uniform
    n_boot=1000,
    K=50,  # number of roots to sample per bootstrap replicate
    alpha=0.05,
    seed=0,
    show_progress=False,
    desc="Bootstrap (cells + roots)",
):
    """Bootstrap that samples both cells and a subset of roots per replicate."""
    y = np.asarray(y, dtype=float)
    n_roots, n_cells = pt_matrix.shape
    rng = np.random.default_rng(seed)
    if root_probs is None:
        root_probs = np.full(n_roots, 1 / n_roots)

    stats_s = np.empty(n_boot, dtype=float)
    stats_c = np.empty(n_boot, dtype=float)

    iterator = range(n_boot)
    if show_progress:
        iterator = tqdm(iterator, desc=desc, leave=False)

    for i in iterator:
        # stratified resampling of cells
        if groups is None:
            idx = rng.integers(0, n_cells, size=n_cells)
        else:
            idx = _stratified_sample_indices(groups, rng)

        # sample K roots with replacement according to root_probs
        rdraw = rng.choice(n_roots, size=K, replace=True, p=root_probs)

        # compute metrics for sampled roots on resampled cells
        s_per = [_spearman_metric(y[idx], pt_matrix[r, idx]) for r in rdraw]
        c_per = [lins_concordance(y[idx], pt_matrix[r, idx]) for r in rdraw]

        # mean across sampled roots
        stats_s[i] = np.mean(s_per)
        stats_c[i] = np.mean(c_per)

    s_lo, s_hi = np.quantile(stats_s, [alpha / 2, 1 - alpha / 2])
    c_lo, c_hi = np.quantile(stats_c, [alpha / 2, 1 - alpha / 2])
    return (s_lo, s_hi, stats_s), (c_lo, c_hi, stats_c)


def sample_candidate_roots(adata, n_candidates=200, method="stratified", seed=0):
    """
    Sample candidate root cells from 00hr timepoint.

    Args:
        adata: AnnData object
        n_candidates: Number of candidate roots to sample
        method: "uniform" for uniform random sampling, "stratified" for stratified by Leiden clusters
        seed: Random seed

    Returns:
        candidate_roots (List[int]): candidate root indices in FULL adata
        candidate_scores (np.ndarray): uniform weights (all equal)
        adata_temp (AnnData): temp object for 00hr cells (for debugging/plots)
    """
    rng = np.random.default_rng(seed)

    # Get 00hr cells
    adata_temp = adata[adata.obs["time"] == "00hr"].copy()
    zero_idx = np.where(adata.obs["time"] == "00hr")[0]

    if method == "uniform":
        # Uniform random sampling from all 00hr cells
        n_sample = min(n_candidates, zero_idx.size)
        sampled_global_idx = rng.choice(zero_idx, size=n_sample, replace=False)
        candidate_roots = sampled_global_idx.tolist()

    elif method == "stratified":
        # Stratified sampling: cluster 00hr and sample proportionally
        sc.pp.normalize_total(adata_temp)
        sc.pp.log1p(adata_temp)
        sc.pp.scale(adata_temp)
        sc.tl.pca(adata_temp)
        sc.pp.neighbors(adata_temp, use_rep="X_pca")
        sc.tl.leiden(adata_temp, resolution=1.0)

        candidate_roots = []
        for clust, sub in adata_temp.obs.groupby("leiden"):
            # Proportional sampling from each cluster
            n = max(1, int(len(sub) / len(adata_temp) * n_candidates))
            n = min(n, len(sub))  # Don't exceed cluster size
            sampled_local = rng.choice(sub.index, size=n, replace=False)
            # Convert to global indices
            sampled_global = [adata.obs_names.get_loc(cid) for cid in sampled_local]
            candidate_roots.extend(sampled_global)

    else:
        raise ValueError(f"Unknown method: {method}")

    # Uniform weights for all candidates (no bias)
    candidate_scores = np.ones(len(candidate_roots))

    # Pick first as standard root for visualization
    standard_root = candidate_roots[0]

    return standard_root, candidate_roots, candidate_scores, adata_temp


def process_embeddings(
    adata,
    org_adata,
    available_embeddings,
    standard_root,
    candidate_roots,
    candidate_scores,
    n_boot,
    alpha,
    show_progress,
    k_roots=50,
):
    """Process all embeddings and compute pseudotime + metrics, with progress bars."""
    results = []
    iterator = (
        available_embeddings
        if not show_progress
        else tqdm(available_embeddings, desc="Embeddings", leave=True)
    )
    root_probs = normalize_root_probs(candidate_scores)

    for method in iterator:
        adata_method = adata.copy()
        sc.pp.neighbors(adata_method, use_rep=method)

        # cells with ground-truth time
        cell_subset = adata_method.obs.index[adata_method.obs["real_time_h"].notnull()]
        adata_ti = adata_method[cell_subset].copy()

        # --- precompute pseudotime for all candidate roots (for CI) ---
        pt_matrix = precompute_pseudotime_candidates_fast(
            adata_method, cell_subset, candidate_roots, scale=20.0
        )

        # --- point estimate: root-weighted mean of per-root metrics ---
        y_all = adata_ti.obs["real_time_h"].to_numpy()
        per_root_s = np.array([_spearman_metric(y_all, pt) for pt in pt_matrix])
        per_root_c = np.array([lins_concordance(y_all, pt) for pt in pt_matrix])
        spearman_val = np.average(per_root_s, weights=root_probs)
        lins_val = np.average(per_root_c, weights=root_probs)

        # For visualization: store weighted-average pseudotime
        pt_weighted = np.average(pt_matrix, axis=0, weights=root_probs)
        adata_ti.obs["dpt_pseudotime"] = pt_weighted
        adata.obs[f"{method}_dpt_pseudotime"] = adata_ti.obs["dpt_pseudotime"]
        org_adata.obs[f"{method}_dpt_pseudotime"] = adata_ti.obs["dpt_pseudotime"]

        # --- bootstrap CIs that sample both cells and roots ---
        groups = adata_ti.obs["time"].to_numpy()
        K = min(k_roots, len(candidate_roots))  # Sample up to k_roots per bootstrap
        (s_lo, s_hi, _), (c_lo, c_hi, _) = bootstrap_ci_cells_and_roots(
            y_all,
            pt_matrix,
            groups=groups,
            root_probs=root_probs,
            n_boot=n_boot,
            K=K,
            alpha=alpha,
            seed=0,
            show_progress=show_progress,
            desc=f"Boot CIs (cells+roots) {method}",
        )

        results.append(
            {
                "method": method,
                "spearman_bal": spearman_val,
                "spearman_ci_lo": s_lo,
                "spearman_ci_hi": s_hi,
                "lins_bal": lins_val,
                "lins_ci_lo": c_lo,
                "lins_ci_hi": c_hi,
            }
        )

        print(
            f" {method}: Spearman={np.clip(spearman_val, -1, 1):.3f} "
            f"[{np.clip(s_lo, -1, 1):.3f}, {np.clip(s_hi, -1, 1):.3f}]; "
            f"Lin's ρ_c={np.clip(lins_val, -1, 1):.3f} "
            f"[{np.clip(c_lo, -1, 1):.3f}, {np.clip(c_hi, -1, 1):.3f}]"
        )

    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Compute pseudotime for all embeddings"
    )
    parser.add_argument(
        "--n_boot",
        type=int,
        default=1000,
        help="Bootstrap iterations for CIs (default: 1000)",
    )
    parser.add_argument(
        "--alpha", type=float, default=0.05, help="Alpha for CIs (default: 0.05)"
    )
    parser.add_argument(
        "--progress", action="store_true", default=False, help="Show progress bars"
    )
    parser.add_argument(
        "--n_candidates",
        type=int,
        default=500,
        help="Number of candidate roots to sample (default: 500)",
    )
    parser.add_argument(
        "--root_method",
        choices=["uniform", "stratified"],
        default="uniform",
        help="Root sampling method: uniform or stratified (default: uniform)",
    )
    parser.add_argument(
        "--k_roots",
        type=int,
        default=50,
        help="Number of roots to sample per bootstrap replicate (default: 50)",
    )
    args = parser.parse_args()

    # Load data and setup
    adata = sc.read("../data/AX4.h5ad")
    org_adata = adata.copy()
    adata.obs["real_time_h"] = (
        adata.obs["time"].astype(str).str.extract(r"(\d+)").astype(float)
    )
    adata.obs["all"] = "all"

    available_embeddings = [
        "X_pca",
        "X_uce",
        "X_scVI",
        "X_geneformer_orto",
        "X_scGPT_orto",
    ]

    # Sample candidate root cells
    standard_root, candidate_roots, candidate_scores, adata_temp = (
        sample_candidate_roots(
            adata, n_candidates=args.n_candidates, method=args.root_method, seed=0
        )
    )
    print(
        f"Sampled {len(candidate_roots)} candidate roots using {args.root_method} method"
    )
    print(f"Standard root (for visualization): {standard_root}")

    # Process all embeddings
    results = process_embeddings(
        adata,
        org_adata,
        available_embeddings,
        standard_root,
        candidate_roots,
        candidate_scores,
        n_boot=args.n_boot,
        alpha=args.alpha,
        show_progress=args.progress,
        k_roots=args.k_roots,
    )

    # Results summary
    results_df = pd.DataFrame(results)
    results_df = results_df.sort_values("lins_bal", ascending=False).reset_index(
        drop=True
    )
    results_df["rank"] = range(1, len(results_df) + 1)

    print("\nTrajectory Conservation Ranking (with 95% CIs):")
    print("Rank | Method             | Spearman [CI] (p)          | Lin's ρ_c [CI] (p)")
    print("-" * 90)
    for _, row in results_df.iterrows():
        print(
            f"{row['rank']:<4} | {row['method']:<18} | "
            f"{np.clip(row['spearman_bal'], -1, 1):.3f} [{np.clip(row['spearman_ci_lo'], -1, 1):.3f}, {np.clip(row['spearman_ci_hi'], -1, 1):.3f}] "
            f"| "
            f"{np.clip(row['lins_bal'], -1, 1):.3f} [{np.clip(row['lins_ci_lo'], -1, 1):.3f}, {np.clip(row['lins_ci_hi'], -1, 1):.3f}] "
        )

    # Save results
    os.makedirs("../results/pseudotime", exist_ok=True)
    results_df.to_csv(
        "../results/pseudotime/trajectory_conservation_results.csv", index=False
    )
    print(
        f"\nResults saved to: ../results/pseudotime/trajectory_conservation_results.csv"
    )
    org_adata.write("../data/AX4.h5ad")
