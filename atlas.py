"""Explore PBMC3k with two clustering resolutions and a marker audit."""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "2")
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

PANELS = {"T cells": ["CD3D", "CD3E", "TRAC"], "B cells": ["CD79A", "MS4A1", "CD79B"],
          "Cytotoxic": ["GNLY", "NKG7", "PRF1"], "Myeloid": ["LYZ", "LST1", "TYROBP"],
          "Platelet": ["PPBP", "PF4"], "Dendritic": ["FCER1A", "CST3", "CD1C"]}
OUT = Path("results")


def load():
    path = Path("data/pbmc.h5ad")
    path.parent.mkdir(exist_ok=True)
    if not path.exists():
        with urlopen("https://falexwolf.de/data/pbmc3k_raw.h5ad", timeout=120) as response:
            path.write_bytes(response.read())
    if sha256(path.read_bytes()).hexdigest() != "89a96f1beaa2dd83a687666d3f19a4513ac27a2a2d12581fcd77afed7ea653a1":
        raise ValueError("Unexpected PBMC3k data")
    a = sc.read_h5ad(path)
    a.var_names_make_unique()
    return a


def keep(obs, mt=5):
    return obs.n_genes_by_counts.between(200, 2499) & (obs.pct_counts_mt < mt)


def profile(a):
    values = {}
    for panel, genes in PANELS.items():
        found = [g for g in genes if g in a.var_names]
        if not found:
            raise ValueError(panel)
        values[panel] = np.asarray(a[:, found].X.mean(axis=1)).ravel()
    scores = pd.DataFrame(values, index=a.obs_names)
    means = scores.groupby(a.obs["cluster"], observed=True).mean()
    return (means - scores.mean()) / scores.std()


def run():
    OUT.mkdir(exist_ok=True)
    a = load()
    a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None)
    qc = pd.DataFrame([dict(mt_limit=m, starting=a.n_obs, retained=int(keep(a.obs, m).sum()))
                       for m in [3, 5, 10]])
    qc.to_csv(OUT / "qc.csv", index=False)
    a = a[keep(a.obs)].copy()
    sc.pp.filter_genes(a, min_cells=3)
    sc.pp.normalize_total(a, target_sum=10000)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=1800, flavor="seurat")
    sc.pp.pca(a, n_comps=30, mask_var="highly_variable", random_state=17)
    sc.pp.neighbors(a, n_neighbors=12, n_pcs=25, random_state=17)
    for key, resolution in [("cluster", .55), ("fine", 1.0)]:
        sc.tl.leiden(a, resolution=resolution, key_added=key, random_state=17,
                     flavor="igraph", n_iterations=2, directed=False)
    sc.tl.umap(a, random_state=17)
    table = pd.crosstab(a.obs.cluster, a.obs.fine)
    table.to_csv(OUT / "membership.csv")
    agreement = adjusted_rand_score(a.obs.cluster, a.obs.fine)
    print(qc, table, agreement, sep="\n")
    z = profile(a)
    z.to_csv(OUT / "panels.csv", float_format="%.4f")
    sc.tl.rank_genes_groups(a, "cluster", method="wilcoxon", n_genes=6, use_raw=False)
    genes = pd.DataFrame(a.uns["rank_genes_groups"]["names"]).T
    genes.columns = [f"marker_{i+1}" for i in range(genes.shape[1])]
    genes.insert(0, "cells", table.sum(axis=1))
    genes.to_csv(OUT / "markers.csv", index_label="cluster")
    print(genes, z)
    draw(a, z, agreement)


def draw(a, z, agreement):
    plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "pbmc", "text.color": "#19344b"})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 5.7))
    fig.subplots_adjust(top=.78, bottom=.2, left=.04, right=.95, wspace=.24)
    fig.text(.04, .91, "Peripheral blood cells  /  PBMC3k", fontsize=20, weight="bold")
    fig.text(.04, .84, f"{a.n_obs:,} cells after QC     •     {len(z)} clusters     •     Adjusted Rand index across resolutions  {agreement:.2f}")
    for i, label in enumerate(z.index):
        xy = a.obsm["X_umap"][a.obs.cluster == label]
        ax.scatter(*xy.T, s=4, color=plt.cm.tab10(i % 10), alpha=.7, rasterized=True)
        ax.text(*np.median(xy, axis=0), str(label), ha="center", weight="bold",
                bbox=dict(boxstyle="circle", fc="white", ec="none", alpha=.9))
    ax.axis("off")
    im = bx.imshow(z, cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
    bx.set_xticks(range(len(z.columns)), z.columns, rotation=30, ha="right")
    bx.set_yticks(range(len(z)), z.index)
    bx.set_ylabel("Cluster")
    fig.colorbar(im, ax=bx, label="Panel mean (cell SDs)", shrink=.9)
    fig.text(.04, .09, "UMAP of the neighbour graph", weight="bold")
    fig.text(.04, .035, "Panel scores are clipped at ±2 for display. Numbers link clusters across both panels.", fontsize=9)
    fig.savefig(OUT / "atlas.svg", metadata={"Date": None})
    fig.savefig(OUT / "atlas.png", dpi=100)


if __name__ == "__main__":
    run()
