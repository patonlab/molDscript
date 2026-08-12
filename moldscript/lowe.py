"""Lowest-energy conformer selection."""

from pathlib import Path

import numpy as np
import pandas as pd

from moldscript.conformer_aggregation import (
    attach_component_metadata,
    filename_component_map,
    ordered_columns,
    prepare_molecule_table,
    read_optional_table,
)
from moldscript.utils import emit


class lowe:
    """Create molecule, atom, and bond tables for the lowest conformer."""

    def __init__(self, temp=298.15, spc=False, prefix="", energies=None):
        self.prefix = str(prefix)
        self.energies = energies
        self.low_confs = []
        self.selected_by_component = {}
        self.filename_to_component = {}
        self.mol_lowe()
        self.atom_lowe()
        self.bond_lowe()

    def mol_lowe(self):
        output_path = Path(self.prefix) / "lowest_energy_molecule_level.csv"
        molecule_df = prepare_molecule_table(self.prefix, self.energies)
        self.filename_to_component = filename_component_map(molecule_df)
        emit(
            "Including only lowest-energy conformer molecule data into "
            f"{output_path}",
            style="cyan",
        )

        output_rows = []
        selection_rows = []
        for component_id, group in molecule_df.groupby(
            "_component_id", sort=True, dropna=False
        ):
            group = group.sort_values(["scfenergy", "filename"]).reset_index(drop=True)
            selected = group.iloc[0].copy()
            selected_filename = str(selected["filename"])
            selected_energy = float(selected["scfenergy"])
            tie_count = int(
                np.isclose(
                    group["scfenergy"].to_numpy(dtype=float),
                    selected_energy,
                    rtol=0.0,
                    atol=1.0e-12,
                ).sum()
            )
            self.low_confs.append(selected_filename)
            self.selected_by_component[str(component_id)] = selected_filename

            output = selected.drop(labels=["_component_id"]).to_dict()
            output["filename"] = str(component_id)
            if "component_id" in output:
                output["component_id"] = str(component_id)
            output.pop("scfenergy", None)
            output.update(
                {
                    "aggregation_method": "lowest_energy",
                    "selected_conformer_id": selected_filename,
                    "selected_energy_hartree": selected_energy,
                    "conformer_count": int(len(group)),
                    "energy_tie_count": tie_count,
                }
            )
            output_rows.append(output)
            selection_rows.append(
                {
                    "component_id": str(component_id),
                    "selected_filename": selected_filename,
                    "selected_energy_hartree": selected_energy,
                    "conformer_count": int(len(group)),
                    "energy_tie_count": tie_count,
                }
            )

        output_df = pd.DataFrame(output_rows)
        output_df = output_df[
            ordered_columns(output_df, ["filename", "smiles", "component_id"])
        ]
        output_df.to_csv(output_path, index=False)
        pd.DataFrame(selection_rows).to_csv(
            Path(self.prefix) / "lowest_energy_conformers.csv", index=False
        )

    def _select_detail_table(self, input_name, output_name, leading_columns):
        table = read_optional_table(self.prefix, input_name)
        if table is None:
            emit(
                f"{input_name} not found in {self.prefix}; skipping selection.",
                style="yellow",
            )
            return
        output_path = Path(self.prefix) / output_name
        emit(f"Selecting lowest-energy descriptors into {output_path}", style="cyan")
        table = attach_component_metadata(table, self.filename_to_component)
        selected = table[table["filename"].astype(str).isin(self.low_confs)].copy()
        selected["selected_conformer_id"] = selected["filename"].astype(str)
        selected["filename"] = selected["_component_id"].astype(str)
        if "component_id" in selected.columns:
            selected["component_id"] = selected["_component_id"].astype(str)
        selected["aggregation_method"] = "lowest_energy"
        selected.drop(columns=["_component_id"], inplace=True)
        selected = selected[ordered_columns(selected, leading_columns)]
        selected.to_csv(output_path, index=False)

    def atom_lowe(self):
        self._select_detail_table(
            "atom_level.csv",
            "lowest_energy_atom_level.csv",
            ["filename", "atom_index", "atom_type"],
        )

    def bond_lowe(self):
        self._select_detail_table(
            "bond_level.csv",
            "lowest_energy_bond_level.csv",
            ["filename", "atom1_idx", "atom1", "atom2_idx", "atom2"],
        )
