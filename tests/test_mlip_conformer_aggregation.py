import datetime
import os

import numpy as np
import pandas as pd

from moldscript.boltz import boltz
from moldscript.conformer_aggregation import (
    component_id_from_filename,
    normalized_boltzmann_weights,
)
from moldscript.lowe import lowe
from moldscript.get_df import get_df


def _write_mlip_tables(root):
    filenames = ["MOL_A_CONF_01", "MOL_A_CONF_02", "MOL_B_CONF_01"]
    components = ["MOL_A", "MOL_A", "MOL_B"]
    pd.DataFrame(
        {
            "filename": filenames,
            "component_id": components,
            "conformer_id": filenames,
            "conformer_rank": [1, 2, 1],
            "smiles": ["CO", "CO", "N"],
            "vertical_ie": [1.0, 3.0, 7.0],
            "molecular_volume_angstrom3": [100.0, 120.0, 80.0],
            "sasa_angstrom2": [200.0, 240.0, 150.0],
        }
    ).to_csv(root / "molecule_level.csv", index=False)
    pd.DataFrame(
        {
            "filename": filenames,
            "atom_index": [2, 2, 1],
            "atom_type": ["O", "O", "N"],
            "x_angstrom": [0.0, 10.0, 0.0],
            "q_mace_polar_neutral": [0.0, 1.0, -0.5],
            "substructure_map_number": [1, 1, 1],
        }
    ).to_csv(root / "atom_level.csv", index=False)
    pd.DataFrame(
        {
            "filename": filenames,
            "atom1_idx": [2, 2, 1],
            "atom1": ["O", "O", "N"],
            "atom2_idx": [1, 1, 2],
            "atom2": ["C", "C", "H"],
            "bond_length": [1.0, 2.0, 1.1],
        }
    ).to_csv(root / "bond_level.csv", index=False)
    return pd.DataFrame(
        {
            "filename": filenames,
            "scfenergy": [-10.0, -9.999, -4.0],
        }
    )


def test_uppercase_mlip_ids_are_aggregated_with_boltzmann_weights(tmp_path):
    energies = _write_mlip_tables(tmp_path)
    boltz(temp=298.15, prefix=tmp_path, energies=energies)

    molecule = pd.read_csv(tmp_path / "ensemble_molecule_level.csv")
    atom = pd.read_csv(tmp_path / "ensemble_atom_level.csv")
    bond = pd.read_csv(tmp_path / "ensemble_bond_level.csv")
    weights = pd.read_csv(tmp_path / "boltzmann_weights.csv")

    assert molecule["filename"].tolist() == ["MOL_A", "MOL_B"]
    assert atom["filename"].tolist() == ["MOL_A", "MOL_B"]
    assert bond["filename"].tolist() == ["MOL_A", "MOL_B"]
    assert weights.groupby("component_id")["boltzmann_weight"].sum().eq(1.0).all()

    expected_weights = normalized_boltzmann_weights([-10.0, -9.999], 298.15)
    expected_ie = float(np.dot([1.0, 3.0], expected_weights))
    expected_volume = float(np.dot([100.0, 120.0], expected_weights))
    expected_sasa = float(np.dot([200.0, 240.0], expected_weights))
    expected_charge = float(np.dot([0.0, 1.0], expected_weights))
    expected_bond = float(np.dot([1.0, 2.0], expected_weights))
    assert np.isclose(
        molecule.loc[molecule["filename"] == "MOL_A", "vertical_ie"].iloc[0],
        expected_ie,
    )
    assert np.isclose(
        molecule.loc[
            molecule["filename"] == "MOL_A", "molecular_volume_angstrom3"
        ].iloc[0],
        expected_volume,
    )
    assert np.isclose(
        molecule.loc[molecule["filename"] == "MOL_A", "sasa_angstrom2"].iloc[0],
        expected_sasa,
    )
    assert np.isclose(
        atom.loc[atom["filename"] == "MOL_A", "q_mace_polar_neutral"].iloc[0],
        expected_charge,
    )
    assert np.isclose(
        bond.loc[bond["filename"] == "MOL_A", "bond_length"].iloc[0],
        expected_bond,
    )
    # Cartesian coordinates identify the selected atom; they are not averaged.
    assert atom.loc[atom["filename"] == "MOL_A", "x_angstrom"].iloc[0] == 0.0


def test_uppercase_mlip_ids_select_lowest_energy_conformer(tmp_path):
    energies = _write_mlip_tables(tmp_path)
    lowe(prefix=tmp_path, energies=energies)

    molecule = pd.read_csv(tmp_path / "lowest_energy_molecule_level.csv")
    atom = pd.read_csv(tmp_path / "lowest_energy_atom_level.csv")
    bond = pd.read_csv(tmp_path / "lowest_energy_bond_level.csv")
    selections = pd.read_csv(tmp_path / "lowest_energy_conformers.csv")

    assert molecule["filename"].tolist() == ["MOL_A", "MOL_B"]
    assert atom["filename"].tolist() == ["MOL_A", "MOL_B"]
    assert bond["filename"].tolist() == ["MOL_A", "MOL_B"]
    selected_a = selections.loc[
        selections["component_id"] == "MOL_A", "selected_filename"
    ].iloc[0]
    assert selected_a == "MOL_A_CONF_01"
    assert molecule.loc[
        molecule["filename"] == "MOL_A", "vertical_ie"
    ].iloc[0] == 1.0
    assert molecule.loc[
        molecule["filename"] == "MOL_A", "molecular_volume_angstrom3"
    ].iloc[0] == 100.0
    assert molecule.loc[
        molecule["filename"] == "MOL_A", "sasa_angstrom2"
    ].iloc[0] == 200.0
    assert atom.loc[
        atom["filename"] == "MOL_A", "q_mace_polar_neutral"
    ].iloc[0] == 0.0
    assert bond.loc[
        bond["filename"] == "MOL_A", "bond_length"
    ].iloc[0] == 1.0


def test_component_name_fallback_is_case_insensitive():
    assert component_id_from_filename("MOL_A_CONF_01") == "MOL_A"
    assert component_id_from_filename("mol_a_conf_2") == "mol_a"
    assert component_id_from_filename("mol_a_conformer-3-opt") == "mol_a"
    assert component_id_from_filename("already_component") == "already_component"


def test_get_df_preserves_full_precision_energies_for_aggregation(tmp_path):
    precise_energy = -10.000049
    data = {
        "CPU_time": [],
        "MOL_A_CONF_01": {
            "mol": {"scfenergy": precise_energy, "descriptor": 1.234567},
            "atom": {"atomnos": [1]},
            "bond": {},
            "CPU_time": datetime.timedelta(0),
        },
    }

    tables = get_df(
        data,
        prefix=str(tmp_path) + os.sep,
        no_atom=True,
        no_bond=True,
    )

    assert tables.energies.loc[0, "scfenergy"] == precise_energy
    written = pd.read_csv(tmp_path / "molecule_level.csv")
    assert written.loc[0, "descriptor"] == 1.2346
