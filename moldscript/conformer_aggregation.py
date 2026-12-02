"""Shared utilities for conformer-level descriptor reducers.

The reducers receive one row per conformer plus an energy table.  MLIP inputs
can provide an explicit ``component_id`` in EXTXYZ metadata; older quantum
chemistry inputs usually encode the relationship in names such as
``molecule_conf_1``.  This module supports both without making the reducers
depend on filename capitalization.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd


HARTREE_TO_KCAL_MOL = 627.5094740631
GAS_CONSTANT_KCAL_MOL_K = 0.00198720425864083

_CONFORMER_SUFFIX = re.compile(
    r"(?i)^(?P<component>.+?)[_-](?:conf|conformer)[_-]?[0-9]+(?:[_-].*)?$"
)


def component_id_from_filename(filename):
    """Return the component stem from a conventional conformer filename."""

    filename = str(filename)
    match = _CONFORMER_SUFFIX.match(filename)
    return match.group("component") if match else filename


def add_component_ids(molecule_df):
    """Add a private, complete component-ID column to a molecule table."""

    if "filename" not in molecule_df.columns:
        raise ValueError("molecule_level.csv must contain a 'filename' column")
    if molecule_df["filename"].duplicated().any():
        duplicates = molecule_df.loc[
            molecule_df["filename"].duplicated(keep=False), "filename"
        ].astype(str).unique()
        raise ValueError(
            "molecule_level.csv contains duplicate filenames: "
            + ", ".join(duplicates[:5])
        )

    result = molecule_df.copy()
    fallback = result["filename"].map(component_id_from_filename)
    if "component_id" in result.columns:
        explicit = result["component_id"].astype("string").str.strip()
        valid = explicit.notna() & explicit.ne("")
        result["_component_id"] = fallback.astype(str)
        result.loc[valid, "_component_id"] = explicit.loc[valid].astype(str)
    else:
        result["_component_id"] = fallback.astype(str)
    return result


def prepare_molecule_table(prefix, energies):
    """Read molecule descriptors, attach energies, and resolve components."""

    molecule_path = Path(prefix) / "molecule_level.csv"
    molecule_df = add_component_ids(pd.read_csv(molecule_path))
    if energies is None:
        raise ValueError("Conformer aggregation requires an energy table")
    energy_df = pd.DataFrame(energies).copy()
    required = {"filename", "scfenergy"}
    missing = required.difference(energy_df.columns)
    if missing:
        raise ValueError(
            "Energy table is missing required columns: "
            + ", ".join(sorted(missing))
        )
    if energy_df["filename"].duplicated().any():
        raise ValueError("Energy table contains duplicate filenames")

    merged = molecule_df.merge(
        energy_df[["filename", "scfenergy"]],
        on="filename",
        how="left",
        validate="one_to_one",
    )
    missing_energy = merged["scfenergy"].isna()
    if missing_energy.any():
        names = merged.loc[missing_energy, "filename"].astype(str).tolist()
        raise ValueError(
            "Missing conformer energies for: " + ", ".join(names[:5])
        )
    merged["scfenergy"] = pd.to_numeric(merged["scfenergy"], errors="raise")
    if not np.isfinite(merged["scfenergy"].to_numpy(dtype=float)).all():
        raise ValueError("Conformer energies must all be finite")
    return merged


def filename_component_map(molecule_df):
    return dict(
        zip(
            molecule_df["filename"].astype(str),
            molecule_df["_component_id"].astype(str),
        )
    )


def normalized_boltzmann_weights(energies_hartree, temperature):
    """Calculate stable, normalized Boltzmann populations."""

    energies = np.asarray(energies_hartree, dtype=float)
    temperature = float(temperature)
    if energies.ndim != 1 or energies.size == 0:
        raise ValueError("At least one conformer energy is required")
    if not np.isfinite(energies).all():
        raise ValueError("Conformer energies must be finite")
    if not np.isfinite(temperature) or temperature <= 0:
        raise ValueError("Boltzmann temperature must be finite and positive")
    relative_kcal = (energies - energies.min()) * HARTREE_TO_KCAL_MOL
    exponents = -relative_kcal / (GAS_CONSTANT_KCAL_MOL_K * temperature)
    exponents -= exponents.max()
    weights = np.exp(exponents)
    return weights / weights.sum()


def weighted_numeric_value(values, weights):
    """Weighted mean with local renormalization for missing descriptor values."""

    values = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    weights = np.asarray(weights, dtype=float)
    valid = np.isfinite(values) & np.isfinite(weights)
    if not valid.any() or weights[valid].sum() <= 0:
        return np.nan
    local_weights = weights[valid] / weights[valid].sum()
    return float(np.dot(values[valid], local_weights))


def attach_component_metadata(table, filename_to_component, weights=None):
    """Map reducer metadata to an atom- or bond-level table."""

    if "filename" not in table.columns:
        raise ValueError("Descriptor table must contain a 'filename' column")
    result = table.copy()
    result["_component_id"] = result["filename"].astype(str).map(
        filename_to_component
    )
    if result["_component_id"].isna().any():
        missing = result.loc[result["_component_id"].isna(), "filename"].unique()
        raise ValueError(
            "Descriptor rows do not have matching molecule-level entries: "
            + ", ".join(map(str, missing[:5]))
        )
    if weights is not None:
        result["_weight"] = result["filename"].astype(str).map(weights)
        if result["_weight"].isna().any():
            raise ValueError("Descriptor rows are missing Boltzmann weights")
    return result


def read_optional_table(prefix, name):
    path = Path(prefix) / name
    return pd.read_csv(path) if path.exists() else None


def ordered_columns(frame, leading):
    return [column for column in leading if column in frame.columns] + [
        column for column in frame.columns if column not in leading
    ]
