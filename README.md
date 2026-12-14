# Which blood cell clusters survive a change in resolution?

A single-cell RNA-seq analysis of [10x Genomics PBMC3k](https://scanpy.readthedocs.io/en/stable/generated/scanpy.datasets.pbmc3k.html) in Scanpy. The question is how far a cluster map can support a cell identity claim.

![UMAP and marker enrichment by cluster](results/atlas.svg)

**2,638 of 2,700 cells passed the primary filters.** Leiden produced eight groups at resolution 0.55 and nine at 1.0. Their adjusted Rand index was 0.676 (one means identical partitions up to relabelling). Raising resolution can also merge groups because each partition is fitted independently.

## Follow a cluster

In the [membership table](results/membership.csv), rows are the first partition and columns the second. Cluster 1 kept 343 of 349 cells together. In contrast, all 21 cells in cluster 4 joined a group containing 149 cells from cluster 3 and six from cluster 1. Its high antigen-presentation signal is interesting, but its boundary is sensitive to resolution.

| Cluster | Cells | Evidence | Tentative interpretation |
|---|---:|---|---|
| 0 | 336 | CCL5, NKG7 and T-cell panel | Cytotoxic T-like |
| 1 | 349 | CD79A, CD79B, CD74 | B-like |
| 2 | 1,107 | T-cell panel, low cytotoxic signal | T-like, subtype unresolved |
| 3 | 495 | LYZ, S100A8, S100A9 | Monocyte-like |
| 4 | 21 | HLA class II genes, CD74, dendritic panel | Antigen-presenting, uncertain |
| 5 | 160 | GNLY, NKG7, PRF1 | NK-like |
| 6 | 158 | FCGR3A, LST1 | FCGR3A-positive myeloid |
| 7 | 12 | PF4, PPBP | Platelet-like, check carryover |

## Reproduce

Use Python 3.12 in an isolated environment. From the project root run:

```bash
python -m pip install -r requirements.txt
python atlas.py
python -m unittest -v
```

The first run fetches the Scanpy PBMC3k H5AD and verifies the file hash. Initial compilation can take a few minutes. Fixed seeds reduce variation, but library versions and hardware can affect cluster numbering. Match markers and memberships when comparing runs.

1. Count detected genes and mitochondrial reads per cell. Keep 200–2,499 detected genes and below 5% mitochondrial counts. A 3% cutoff retains 2,257 cells and a 10% cutoff retains 2,689. This comparison measures retention only.
2. Keep genes detected in at least three retained cells. Normalise each cell to 10,000 counts, apply log1p and select 1,800 highly variable genes for PCA.
3. Build a graph with 12 neighbours using 25 principal components. Fit both Leiden partitions on the same graph. UMAP displays the graph and does not supply coordinates to clustering.
4. Calculate each cell's mean log expression over available genes in each panel. Express cluster averages in standard deviations from the all-cell mean. Compare with the top six genes by cluster-versus-rest Wilcoxon ranking across all filtered genes.

[QC](results/qc.csv) · [Panel scores](results/panels.csv) · [Marker rankings](results/markers.csv) · [Source code](atlas.py)

This is one sample. Cells are not independent donors. Marker ranking is descriptive because the same expression matrix defined the groups. No doublet or ambient RNA correction was applied. Before using the tentative labels in a comparison, check additional donors, reference annotations and contamination, especially for the two smallest clusters.
