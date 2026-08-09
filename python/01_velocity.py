"""Infer RNA velocity with scVelo from prepared count matrices.

Parameters: a shared-count filter of 20, 3,000 Seurat-flavor variable genes,
30 PCs/neighbors, stochastic velocity, single-worker velocity graph, and
velocity pseudotime.

This module performs velocity inference from prepared spliced and unspliced
count matrices.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc
import scipy.io
import scvelo as scv


REPO_ROOT = Path(os.environ.get("MMO_REPO_ROOT", Path(__file__).resolve().parents[1]))
DATA_ROOT = Path(os.environ.get("MMO_DATA_DIR", REPO_ROOT / "data"))
RESULTS_ROOT = Path(os.environ.get("MMO_RESULTS_DIR", REPO_ROOT / "results"))
INPUT_DIR = DATA_ROOT / "processed" / "velocity"
OUTPUT_DIR = RESULTS_ROOT / "velocity"
OUTPUT_FILE = OUTPUT_DIR / "focused_velocity.h5ad"


def build_adata() -> ad.AnnData:
    obs = pd.read_csv(INPUT_DIR / "scvelo_obs.csv", index_col=0)
    var = pd.read_csv(INPUT_DIR / "scvelo_var.csv", index_col=0)
    spliced = scipy.io.mmread(INPUT_DIR / "scvelo_spliced.mtx").tocsr().transpose()
    unspliced = scipy.io.mmread(INPUT_DIR / "scvelo_unspliced.mtx").tocsr().transpose()

    expected = (obs.shape[0], var.shape[0])
    if spliced.shape != expected or unspliced.shape != expected:
        raise ValueError(
            f"Velocity matrices do not match obs/var: expected {expected}, "
            f"spliced={spliced.shape}, unspliced={unspliced.shape}."
        )

    adata = ad.AnnData(X=spliced + unspliced, obs=obs, var=var)
    adata.layers["spliced"] = spliced
    adata.layers["unspliced"] = unspliced
    return adata


def infer_velocity(adata: ad.AnnData) -> ad.AnnData:
    scv.pp.filter_genes(adata, min_shared_counts=20)
    scv.pp.normalize_per_cell(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=3000,
        subset=True,
        flavor="seurat",
    )
    scv.pp.moments(adata, n_pcs=30, n_neighbors=30)
    scv.tl.velocity(adata, mode="stochastic")
    scv.tl.velocity_graph(adata, n_jobs=1)
    scv.tl.velocity_pseudotime(adata)
    adata.uns["mmo_velocity_parameters"] = {
        "min_shared_counts": 20,
        "n_top_genes": 3000,
        "highly_variable_flavor": "seurat",
        "n_pcs": 30,
        "n_neighbors": 30,
        "velocity_mode": "stochastic",
        "velocity_graph_n_jobs": 1,
    }
    return adata


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    adata = infer_velocity(build_adata())
    adata.write_h5ad(OUTPUT_FILE)

    summary = {
        "cells": int(adata.n_obs),
        "genes": int(adata.n_vars),
        "output": str(OUTPUT_FILE),
    }
    (OUTPUT_DIR / "scvelo_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
