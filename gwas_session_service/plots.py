from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .stats import benjamini_hochberg


def load_pca_eigenvec(eigenvec_path: Path) -> pd.DataFrame:
    first_line = eigenvec_path.read_text(encoding="utf-8").splitlines()[0]
    if first_line.startswith("FID\tIID\tPC1"):
        return pd.read_csv(eigenvec_path, sep="\t")
    return pd.read_csv(eigenvec_path, sep=r"\s+")


def plot_pca(eigenvec_path: Path, output_path: Path) -> None:
    pca = load_pca_eigenvec(eigenvec_path)
    fig, ax = plt.subplots(figsize=(10, 7))
    ax.scatter(pca["PC1"], pca["PC2"], s=18, alpha=0.8)
    ax.set_xlabel("PC1")
    ax.set_ylabel("PC2")
    ax.set_title("PCA of quality-controlled samples")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def load_association_table(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep=r"\s+")
    if "TEST" in table.columns:
        additive = table.loc[table["TEST"] == "ADD"].copy()
        if not additive.empty:
            table = additive
    table = table.dropna(subset=["P", "CHR", "BP"])
    return table.loc[table["P"] > 0].copy()


def _chr_sort(value: object) -> tuple:
    text = str(value)
    mapping = {"X": 23, "Y": 24, "XY": 25, "MT": 26, "M": 26}
    if text.isdigit():
        return (0, int(text))
    return (1, mapping.get(text.upper(), 99), text)


def prepare_manhattan_dataframe(table: pd.DataFrame) -> pd.DataFrame:
    working = table.copy()
    working["CHR_STR"] = working["CHR"].astype(str)
    ordered = sorted(working["CHR_STR"].unique(), key=_chr_sort)
    cumulative_bp = 0
    frames = []
    tick_positions = []
    for chromosome in ordered:
        chunk = working.loc[working["CHR_STR"] == chromosome].sort_values("BP").copy()
        chunk["BP_CUM"] = chunk["BP"] + cumulative_bp
        frames.append(chunk)
        tick_positions.append((chunk["BP_CUM"].median(), chromosome))
        cumulative_bp = int(chunk["BP_CUM"].max())
    merged = pd.concat(frames, ignore_index=True)
    merged.attrs["tick_positions"] = tick_positions
    return merged


def plot_manhattan(association_path: Path, output_path: Path) -> pd.DataFrame:
    table = load_association_table(association_path)
    plotting = prepare_manhattan_dataframe(table)
    plotting["LOG10P"] = -np.log10(plotting["P"])
    fig, ax = plt.subplots(figsize=(14, 6))
    for _, chunk in plotting.groupby("CHR_STR", sort=False):
        ax.scatter(chunk["BP_CUM"], chunk["LOG10P"], s=8, alpha=0.8)
    ax.axhline(-math.log10(5e-8), linestyle="--", linewidth=1)
    ax.set_xlabel("Chromosome")
    ax.set_ylabel(r"$-log_{10}(p)$")
    ax.set_title("GWAS Manhattan plot")
    ticks = plotting.attrs["tick_positions"]
    ax.set_xticks([p for p, _ in ticks])
    ax.set_xticklabels([c for _, c in ticks])
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)
    return table


def plot_qq(association_table: pd.DataFrame, output_path: Path) -> None:
    observed = np.sort(association_table["P"].to_numpy(dtype=float))
    expected = (np.arange(1, len(observed) + 1) - 0.5) / len(observed)
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(-np.log10(expected), -np.log10(observed), s=10, alpha=0.8)
    max_v = float(max(-np.log10(expected).max(), -np.log10(observed).max()))
    ax.plot([0, max_v], [0, max_v], linewidth=1)
    ax.set_xlabel("Expected -log10(p)")
    ax.set_ylabel("Observed -log10(p)")
    ax.set_title("GWAS QQ plot")
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def write_result_tables(association_table: pd.DataFrame, all_path: Path, significant_path: Path) -> dict[str, int]:
    table = association_table.copy()
    table["FDR_BH"] = benjamini_hochberg(table["P"].to_numpy(dtype=float))
    table = table.sort_values("P", ascending=True)
    significant = table.loc[table["FDR_BH"] < 0.05].copy()
    table.to_csv(all_path, sep="\t", index=False)
    significant.to_csv(significant_path, sep="\t", index=False)
    return {
        "tested_variants": int(len(table)),
        "significant_variants_fdr_0_05": int(len(significant)),
    }


def write_summary_json(payload: dict, output_path: Path) -> None:
    output_path.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
