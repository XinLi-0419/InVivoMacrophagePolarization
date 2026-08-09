#!/usr/bin/env python

"""GRNBoost2 inference, motif pruning, regulon construction, and AUCell."""

from __future__ import annotations

import os
import pickle
from pathlib import Path

import pandas as pd
import scipy.io
from ctxcore.rnkdb import FeatherRankingDatabase as RankingDatabase
from arboreto.algo import grnboost2
from dask.diagnostics import ProgressBar
from pyscenic.aucell import aucell
from pyscenic.prune import df2regulons, prune2df
from pyscenic.utils import modules_from_adjacencies


REPO_ROOT = Path(os.environ.get("MMO_REPO_ROOT", Path(__file__).resolve().parents[1]))
DATA_ROOT = Path(os.environ.get("MMO_DATA_DIR", REPO_ROOT / "data"))
RESULTS_ROOT = Path(os.environ.get("MMO_RESULTS_DIR", REPO_ROOT / "results"))
INPUT_DIR = RESULTS_ROOT / "scenic" / "input"
OUTPUT_DIR = RESULTS_ROOT / "scenic" / "inference"
REFERENCE_DIR = DATA_ROOT / "scenic" / "reference"
MOTIF_ANNOTATIONS = REFERENCE_DIR / "motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl"
DATABASES = {
    "10k_10k": REFERENCE_DIR
    / "mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather",
    "500_100": REFERENCE_DIR
    / "mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather",
}


def require_file(path: Path) -> Path:
    if not path.is_file():
        raise FileNotFoundError(path)
    return path


def checkpoint(message: str) -> None:
    print(message, flush=True)
    with (OUTPUT_DIR / "status.log").open("a", encoding="utf-8") as handle:
        handle.write(message + "\n")


def load_expression() -> pd.DataFrame:
    genes = pd.read_csv(require_file(INPUT_DIR / "genes_used.csv"))["gene"].astype(str).tolist()
    cells = pd.read_csv(require_file(INPUT_DIR / "inference_cells.csv"))["cell"].astype(str).tolist()
    matrix = scipy.io.mmread(require_file(INPUT_DIR / "rna_counts_inference.mtx")).tocsr()
    expected = (len(genes), len(cells))
    if matrix.shape != expected:
        raise ValueError(f"Count matrix {matrix.shape} does not match labels {expected}.")
    return pd.DataFrame(matrix.transpose().toarray(), index=cells, columns=genes)


def serialize_regulons(regulons, prefix: str) -> None:
    with (OUTPUT_DIR / f"{prefix}_regulons.pkl").open("wb") as handle:
        pickle.dump(regulons, handle)

    rows = []
    for regulon in regulons:
        targets = sorted(
            regulon.gene2weight.items(), key=lambda item: (-item[1], item[0])
        )
        for target_rank, (target, weight) in enumerate(targets, start=1):
            rows.append({
                "regulon": regulon.name,
                "tf": regulon.transcription_factor,
                "n_targets": len(targets),
                "target": target,
                "target_weight": weight,
                "target_rank": target_rank,
            })
    pd.DataFrame(rows).to_csv(OUTPUT_DIR / f"{prefix}_regulon_targets.csv", index=False)

def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    require_file(MOTIF_ANNOTATIONS)
    for database in DATABASES.values():
        require_file(database)

    expression = load_expression()
    checkpoint(f"EXPRESSION cells={expression.shape[0]} genes={expression.shape[1]}")

    adjacency_file = OUTPUT_DIR / "adjacencies.csv"
    tf_names = pd.read_csv(require_file(INPUT_DIR / "tfs_used.csv"))["tf"].astype(str).tolist()
    checkpoint(f"GRNBOOST2_START tfs={len(tf_names)} seed=1234")
    adjacencies = grnboost2(
        expression_data=expression,
        tf_names=tf_names,
        seed=1234,
        verbose=True,
    )
    adjacencies.to_csv(adjacency_file, index=False)
    checkpoint("GRNBOOST2_DONE")
    required_columns = {"TF", "target", "importance"}
    if not required_columns.issubset(adjacencies.columns):
        raise ValueError(f"Adjacency table must contain {sorted(required_columns)}.")
    checkpoint(
        f"ADJACENCIES edges={adjacencies.shape[0]} "
        f"tfs={adjacencies['TF'].nunique()} targets={adjacencies['target'].nunique()}"
    )

    modules_file = OUTPUT_DIR / "modules.pkl"
    modules = list(modules_from_adjacencies(adjacencies, expression))
    with modules_file.open("wb") as handle:
        pickle.dump(modules, handle)
    checkpoint(f"MODULES n={len(modules)}")

    summary_rows = []
    for label, database_path in DATABASES.items():
        database = RankingDatabase(fname=str(database_path), name=database_path.stem)
        motifs_file = OUTPUT_DIR / f"{label}_motifs.csv"
        regulons_file = OUTPUT_DIR / f"{label}_regulons.pkl"
        auc_file = OUTPUT_DIR / f"{label}_auc.tsv"
        checkpoint(f"PRUNE_START database={label}")
        with ProgressBar():
            motifs = prune2df([database], modules, str(MOTIF_ANNOTATIONS))
        motifs.to_csv(motifs_file)
        checkpoint(f"PRUNE_DONE database={label} rows={motifs.shape[0]}")

        regulons = df2regulons(motifs)
        serialize_regulons(regulons, label)
        checkpoint(f"REGULONS database={label} n={len(regulons)}")

        renamed = [
            regulon.rename(regulon.name.replace("(+)", f" ({len(regulon)}g)"))
            for regulon in regulons
        ]
        auc_matrix = aucell(expression, renamed)
        auc_matrix.to_csv(auc_file, sep="\t")
        checkpoint(
            f"AUC_DONE database={label} cells={auc_matrix.shape[0]} "
            f"regulons={auc_matrix.shape[1]}"
        )
        summary_rows.append(
            {
                "database": label,
                "cells": expression.shape[0],
                "genes": expression.shape[1],
                "adjacency_edges": adjacencies.shape[0],
                "modules": len(modules),
                "motif_rows": motifs.shape[0],
                "regulons": len(regulons),
            }
        )

    pd.DataFrame(summary_rows).to_csv(OUTPUT_DIR / "inference_summary.csv", index=False)
    checkpoint("COMPLETE")


if __name__ == "__main__":
    main()
