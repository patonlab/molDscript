"""Regenerate the ArBr500 moLDscript CKA figure from the four method directories.

Run `python generate_cka_figure.py` from the data bundle to write
`arbr500_cka.svg` and `arbr500_cka.png`. Add `--individual` to also
export each panel. Requires numpy, pandas, and matplotlib.
"""

import argparse
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


METHODS = {"midi": "MIDI", "svp": "Def2-SVP", "tzvp": "Def2-TZVP", "mace_polar": "MLIP"}
KEYS = {
    "atom": ["filename", "atom_index"],
    "bond": ["filename", "atom1_idx", "atom2_idx"],
    "molecule": ["filename"],
}
ATOM_FEATURES = ["hirshfeld_charge", "fplus", "fminus", "frad"]
SUBTITLES = {
    "atom": r"Hirshfeld Charge, $f^{+}$, $f^{-}$, $f^{rad}$",
    "bond": "Bond Lengths",
    "molecule": "Dipole, EA, IE vs. MLIP",
}


def read_features(data_dir, method, level):
    """Return descriptor columns indexed by molecule, atom, or undirected bond."""
    path = data_dir / method / f"{level}_level.csv"
    frame = pd.read_csv(path)
    keys = KEYS[level]
    if frame[keys].isna().any().any():
        raise ValueError(f"{path} contains a missing row identifier")
    if level == "bond":
        ends = ["atom1_idx", "atom2_idx"]
        frame[ends] = np.sort(frame[ends].to_numpy(), axis=1)
        frame = frame.drop_duplicates(keys, keep="first")
    frame = frame.set_index(keys, verify_integrity=True)
    if level == "atom":
        if method == "mace_polar":
            frame = frame.rename(columns={"charges_neutral": "hirshfeld_charge"})
        return frame[ATOM_FEATURES]
    if level == "bond":
        return frame[["bond_length"]]
    # Retain the numeric molecule descriptors so each pair can select its overlap.
    return frame.select_dtypes(include="number").dropna(axis="columns", how="all")


def linear_cka(left, right):
    """Compute feature-space linear CKA on pairwise aligned, z-scored data."""
    shared = left.columns.intersection(right.columns)
    left, right = left[shared].align(right[shared], join="inner", axis=0)
    x, y = left.to_numpy(dtype=float), right.to_numpy(dtype=float)
    complete = np.isfinite(x).all(axis=1) & np.isfinite(y).all(axis=1)
    x, y = x[complete], y[complete]
    if len(x) < 3:
        raise ValueError("CKA requires at least three aligned, complete observations")

    def standardize(values):
        values = values[:, np.ptp(values, axis=0) > 0]
        if values.shape[1] == 0:
            raise ValueError("CKA requires a shared descriptor with nonzero variance")
        return (values - values.mean(axis=0)) / values.std(axis=0, ddof=1)

    x, y = standardize(x), standardize(y)
    return np.linalg.norm(x.T @ y) ** 2 / (np.linalg.norm(x.T @ x) * np.linalg.norm(y.T @ y))


def cka_matrix(data_dir, level):
    tables = {method: read_features(data_dir, method, level) for method in METHODS}
    matrix = np.full((len(METHODS), len(METHODS)), np.nan)
    for row, (method, left) in enumerate(tables.items()):
        for col, (other, right) in enumerate(tables.items()):
            if col > row:
                break
            try:
                matrix[row, col] = linear_cka(left, right)
            except ValueError as exc:
                raise ValueError(f"{level}, {method} vs {other}: {exc}") from exc
    return matrix


def save_figure(matrices, stem):
    """Draw one or more triangular panels with a common linear CKA scale."""
    n = len(matrices)
    panel, gap, bar = 2.70, 0.42, 0.22  # inches
    left, right, top, bottom = 1.51, 1.06, 0.78, 1.40
    width = left + n * (panel + gap) + bar + right
    height = bottom + panel + top
    fig = plt.figure(figsize=(width, height), facecolor="white")
    labels = list(METHODS.values())
    ticks = np.arange(len(labels)) + 0.5
    for i, (level, matrix) in enumerate(matrices.items()):
        x = left + i * (panel + gap)
        ax = fig.add_axes([x / width, bottom / height, panel / width, panel / height])
        mesh = ax.pcolormesh(np.ma.masked_invalid(matrix), cmap="cividis", vmin=0, vmax=1)
        ax.invert_yaxis()
        ax.set_xticks(ticks, labels, rotation=68, fontsize=16)
        ax.set_yticks(ticks, labels, fontsize=16)
        ax.tick_params(length=0, pad=4, labelleft=(i == 0))
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_title(f"{level.title()}-Level", y=1.13, pad=0, fontsize=16)
        ax.text(0.5, 1.008, SUBTITLES[level], transform=ax.transAxes, ha="center",
                va="bottom", fontsize=15, fontstyle="italic")
        for row, col in zip(*np.tril_indices_from(matrix)):
            value = matrix[row, col]
            ax.text(ticks[col], ticks[row], f"{value:.2f}", ha="center", va="center",
                    fontsize=16, color="white" if value < 0.5 else "black")

    x = left + n * (panel + gap)
    cax = fig.add_axes([x / width, bottom / height, bar / width, panel / height])
    colorbar = fig.colorbar(mesh, cax=cax, ticks=np.linspace(0, 1, 6), format="%.1f")
    colorbar.outline.set_visible(False)
    cax.tick_params(labelsize=15)
    colorbar.set_label("Linear CKA", fontsize=16, fontstyle="italic")

    frame = Rectangle((0.035 / width, 0.035 / height), 1 - 0.07 / width, 1 - 0.07 / height,
                      transform=fig.transFigure, fill=False, edgecolor="0.78",
                      linewidth=1.4, linestyle=":", capstyle="round")
    fig.add_artist(frame)
    for suffix in (".svg", ".png"):
        path = stem.with_suffix(suffix)
        fig.savefig(path, dpi=240, facecolor="white")
        print(path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent,
                        help="directory containing midi, svp, tzvp and mace_polar (default: beside script)")
    parser.add_argument("--output-dir", type=Path, help="output directory (default: data directory)")
    parser.add_argument("--individual", action="store_true", help="also save each panel as SVG and PNG")
    args = parser.parse_args()
    output = args.output_dir or args.data_dir
    matrices = {level: cka_matrix(args.data_dir, level) for level in KEYS}
    output.mkdir(parents=True, exist_ok=True)
    save_figure(matrices, output / "arbr500_cka")
    if args.individual:
        for level, matrix in matrices.items():
            save_figure({level: matrix}, output / f"arbr500_cka_{level}")


if __name__ == "__main__":
    main()
