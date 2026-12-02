"""Boltzmann-weighted conformer aggregation."""

from pathlib import Path

import numpy as np
import pandas as pd

from moldscript.conformer_aggregation import (
    HARTREE_TO_KCAL_MOL,
    attach_component_metadata,
    filename_component_map,
    normalized_boltzmann_weights,
    ordered_columns,
    prepare_molecule_table,
    read_optional_table,
    weighted_numeric_value,
)
from moldscript.utils import emit


_MOLECULE_ID_NUMERIC = {
    "conformer_rank",
    "target_atom_index_0based",
    "target_atom_index_1based",
    "target_partner_index_0based",
    "target_partner_index_1based",
}
_ATOM_ID_NUMERIC = {
    "atom_index",
    "atomnos",
    "x_angstrom",
    "y_angstrom",
    "z_angstrom",
    "is_moldscript_target",
    "is_target_partner",
    "substructure_map_number",
}
_BOND_ID_NUMERIC = {"atom1_idx", "atom2_idx"}


class boltz:
    """Create Boltzmann-weighted molecule, atom, and bond tables."""

    def __init__(self, temp=298.15, prefix="", energies=None):
        self.temp = float(temp)
        self.prefix = str(prefix)
        self.energies = energies
        self.weight_dict = {}
        self.filename_to_component = {}
        self.molecule_df = None
        self.mol_boltz()
        self.atom_boltz()
        self.bond_boltz()

    def mol_boltz(self):
        output_path = Path(self.prefix) / "ensemble_molecule_level.csv"
        molecule_df = prepare_molecule_table(self.prefix, self.energies)
        self.molecule_df = molecule_df
        self.filename_to_component = filename_component_map(molecule_df)
        emit(
            "Averaging molecule-level descriptors over conformers into "
            f"{output_path}",
            style="cyan",
        )

        output_rows = []
        weight_rows = []
        for component_id, group in molecule_df.groupby(
            "_component_id", sort=True, dropna=False
        ):
            group = group.sort_values("filename").reset_index(drop=True)
            energies = group["scfenergy"].to_numpy(dtype=float)
            weights = normalized_boltzmann_weights(energies, self.temp)
            lowest_position = int(np.argmin(energies))
            entropy = -float(np.sum(weights[weights > 0] * np.log(weights[weights > 0])))

            for row_index, row in group.iterrows():
                filename = str(row["filename"])
                weight = float(weights[row_index])
                self.weight_dict[filename] = weight
                weight_rows.append(
                    {
                        "component_id": component_id,
                        "filename": filename,
                        "scfenergy_hartree": float(row["scfenergy"]),
                        "relative_energy_kcal_mol": float(
                            (row["scfenergy"] - energies.min())
                            * HARTREE_TO_KCAL_MOL
                        ),
                        "boltzmann_weight": weight,
                        "temperature_K": self.temp,
                        "is_lowest_energy": int(row_index == lowest_position),
                    }
                )

            output = group.iloc[0].drop(labels=["_component_id"]).to_dict()
            numeric_columns = group.select_dtypes(include=[np.number]).columns
            for column in numeric_columns:
                if column == "scfenergy" or column in _MOLECULE_ID_NUMERIC:
                    continue
                output[column] = weighted_numeric_value(group[column], weights)
            output["filename"] = str(component_id)
            if "component_id" in output:
                output["component_id"] = str(component_id)
            if "conformer_id" in output:
                output["conformer_id"] = pd.NA
            if "conformer_rank" in output:
                output["conformer_rank"] = pd.NA
            output.pop("scfenergy", None)
            output.update(
                {
                    "aggregation_method": "boltzmann",
                    "aggregation_temperature_K": self.temp,
                    "conformer_count": int(len(group)),
                    "effective_conformer_count": float(np.exp(entropy)),
                    "lowest_energy_conformer": str(
                        group.iloc[lowest_position]["filename"]
                    ),
                    "lowest_energy_hartree": float(energies.min()),
                    "boltzmann_weighted_energy_hartree": float(
                        np.dot(energies, weights)
                    ),
                }
            )
            output_rows.append(output)

        output_df = pd.DataFrame(output_rows)
        output_df = output_df[
            ordered_columns(output_df, ["filename", "smiles", "component_id"])
        ]
        output_df.to_csv(output_path, index=False)
        pd.DataFrame(weight_rows).to_csv(
            Path(self.prefix) / "boltzmann_weights.csv", index=False
        )

    def _weighted_detail_table(
        self, input_name, output_name, identity_columns, leading_columns
    ):
        table = read_optional_table(self.prefix, input_name)
        if table is None:
            emit(
                f"{input_name} not found in {self.prefix}; skipping aggregation.",
                style="yellow",
            )
            return
        output_path = Path(self.prefix) / output_name
        emit(f"Averaging descriptors over conformers into {output_path}", style="cyan")
        table = attach_component_metadata(
            table, self.filename_to_component, self.weight_dict
        )
        rows = []
        group_columns = ["_component_id", *identity_columns]
        for keys, group in table.groupby(group_columns, sort=True, dropna=False):
            if not isinstance(keys, tuple):
                keys = (keys,)
            component_id = str(keys[0])
            output = group.sort_values("filename").iloc[0].to_dict()
            weights = group["_weight"].to_numpy(dtype=float)
            numeric_columns = group.select_dtypes(include=[np.number]).columns
            excluded = set(identity_columns) | {"_weight"}
            excluded |= (
                _ATOM_ID_NUMERIC if "atom_index" in identity_columns else _BOND_ID_NUMERIC
            )
            for column in numeric_columns:
                if column in excluded:
                    continue
                output[column] = weighted_numeric_value(group[column], weights)
            output.pop("_component_id", None)
            output.pop("_weight", None)
            output["filename"] = component_id
            if "component_id" in output:
                output["component_id"] = component_id
            output["aggregation_method"] = "boltzmann"
            output["aggregation_temperature_K"] = self.temp
            output["represented_conformer_count"] = int(
                group["filename"].nunique()
            )
            rows.append(output)
        result = pd.DataFrame(rows)
        result = result[ordered_columns(result, leading_columns)]
        result.to_csv(output_path, index=False)

    def atom_boltz(self):
        self._weighted_detail_table(
            "atom_level.csv",
            "ensemble_atom_level.csv",
            ["atom_index"],
            ["filename", "atom_index", "atom_type"],
        )

    def bond_boltz(self):
        self._weighted_detail_table(
            "bond_level.csv",
            "ensemble_bond_level.csv",
            ["atom1_idx", "atom2_idx"],
            ["filename", "atom1_idx", "atom1", "atom2_idx", "atom2"],
        )
