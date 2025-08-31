# Single-Cell RNA Embeddings Benchmark

A comprehensive evaluation framework for comparing single-cell RNA-seq foundation models on *Dictyostelium discoideum* development data.

## Overview

This project benchmarks five different embedding methods on single-cell RNA-seq data from *D. discoideum* development, evaluating their ability to capture biological processes and developmental trajectories:

- **UCE** - Universal Cell Embeddings foundation model
- **Geneformer** - Transformer-based foundation model for single-cell genomics  
- **scGPT** - Generative pre-trained transformer for single cells
- **scVI** - Variational autoencoder for single-cell data
- **PCA** - Principal component analysis baseline

## Key Features

- **Ortholog Mapping**: Automated pipeline to map *D. discoideum* genes to human orthologs using OrthoDB
- **Biological Benchmarks**: Cell type classification, developmental milestone detection, and pseudotime trajectory analysis
- **Integration Metrics**: SCIB (Single-Cell Integration Benchmark) evaluation framework
- **Trajectory Conservation**: Pseudotime analysis with bootstrap confidence intervals

## Project Structure

```
├── code/                          # Analysis scripts and notebooks
│   ├── embed_*.ipynb             # Embedding generation notebooks
│   ├── benchmarks_*.py           # Biological evaluation scripts  
│   ├── orthologs_*.py            # Ortholog mapping pipeline
│   └── src/gene_lists.py         # Curated gene sets for evaluation
├── data/                         # Single-cell data and resources
├── envs/                         # Conda environment specifications
├── models/                       # Foundation model repositories
├── results/                      # Benchmark results and plots
```

## Quick Start

### Environment Setup

Create the main environment:
```bash
mamba env create -f envs/environment.yml --channel-priority flexible
mamba activate scRNA_embed
```

For specific models, use their dedicated environments:
```bash
# For Geneformer
mamba env create -f envs/environment_geneformer.yml --channel-priority flexible

# For UCE  
mamba env create -f envs/environment_UCE.yml --channel-priority flexible

# For scVI
mamba env create -f envs/environment_scVI.yml --channel-priority flexible
```

### Running Benchmarks

1. **Generate Embeddings**: Use the `embed_*.ipynb` notebooks to create embeddings for each method

2. **Cell Type Classification**:
   ```bash
   python code/benchmarks_01_determine_cell_type.py --gene_sets cell_type
   ```

3. **Biological Score Evaluation**: Run `code/benchmarks_02_compute_avgBIO.ipynb`

4. **Pseudotime Analysis**:
   ```bash
   python code/benchmarks_03_compute_pseudotime.py --n_boot 1000
   ```

## Evaluation Metrics

### Biological Benchmarks
- **Cell Type Classification**: Using curated prestalk/prespore gene signatures
- **cAMP-induced gene expression**: Analysis of cAMP-induced gene expression
- **Developmental Milestones**: Detection of key developmental stages
- **Regulon Activity**: Transcriptional regulatory module analysis
- **Cell Cycle Phases**: S-phase and M-phase marker expression

### Integration Quality
- **NMI/ARI**: Clustering agreement with biological labels
- **Silhouette Score**: Embedding quality assessment
- **Graph Connectivity**: Preservation of local neighborhood structure

### Trajectory Conservation
- **Spearman Correlation**: Pseudotime vs. real developmental time
- **Lin's Concordance**: Agreement between predicted and actual trajectories
- **Bootstrap CIs**: Statistical confidence assessment
## Citation

This work is part of a Master's thesis on evaluating single-cell foundation models for developmental biology applications.

## Dependencies

Key packages include:
- `scanpy` - Single-cell analysis
- `scvi-tools` - Variational inference methods
- `transformers` - Hugging Face models
- `scib` - Integration benchmarking
- `pandas`, `numpy`, `scipy` - Data manipulation and statistics