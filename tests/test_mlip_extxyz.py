from pathlib import Path
import math
import os
import sys
from copy import deepcopy

import pandas as pd
import pytest

from moldscript.MLIP import mlip
from moldscript.get_df import get_df
from moldscript import moldscript as moldscript_workflow
from moldscript.sterics import sterics


SCHEMA = (
    "species:S:1:pos:R:3:is_moldscript_target:I:1:is_target_partner:I:1:"
    "q_mace_polar:R:1:mace_density_coefficients:R:4:"
    "mace_atomic_dipole_magnitude:R:1:mace_forces_eV_per_A:R:3"
)


def _write_state(root, state, coordinate_shift=0.0):
    state_dir = root / state
    state_dir.mkdir(parents=True, exist_ok=True)
    charge = {"neutral": 0, "reduced": -1, "oxidized": 1}[state]
    spin = 1 if state == "neutral" else 2
    energy = {"neutral": -10.0, "reduced": -9.0, "oxidized": -8.0}[state]
    charges = {
        "neutral": (-0.8, 0.4, 0.4),
        "reduced": (-0.9, -0.05, -0.05),
        "oxidized": (-0.7, 0.85, 0.85),
    }[state]
    positions = (
        (0.0 + coordinate_shift, 0.0, 0.0),
        (0.96, 0.0, 0.0),
        (-0.24, 0.93, 0.0),
    )
    symbols = ("O", "H", "H")
    target_flags = (1, 0, 0)
    partner_flags = (0, 1, 0)

    polar_header = (
        " mace_polar_polarizability_iso_angstrom3=20.0 "
        "mace_polar_polarizability_iso_a0_3=134.967757 "
        "mace_polar_polarizability_field_V_per_A=0.0005"
        if state == "neutral"
        else ""
    )
    header = (
        f"Properties={SCHEMA} conformer_id=water_CONF_01 component_id=water "
        f"source_file=water_CONF_01.xyz source_xyz_sha256=fixture "
        f"target_atom_index_0based=0 target_partner_index_0based=1 "
        f"mace_polar_state={state} mace_polar_charge={charge} "
        f"mace_polar_spin={spin} mace_polar_energy_eV={energy} "
        "mace_polar_dipole_x=0.1 mace_polar_dipole_y=0.2 "
        f"mace_polar_dipole_z=0.3{polar_header}"
    )
    lines = ["3", header]
    for atom_index, symbol in enumerate(symbols):
        x, y, z = positions[atom_index]
        q = charges[atom_index]
        density = (q, q + 0.1, q + 0.2, q + 0.3)
        atomic_dipole_magnitude = math.sqrt(
            density[3] ** 2 + density[1] ** 2 + density[2] ** 2
        )
        force = (0.01 * atom_index, 0.02 * atom_index, 0.03 * atom_index)
        values = (
            symbol,
            x,
            y,
            z,
            target_flags[atom_index],
            partner_flags[atom_index],
            q,
            *density,
            atomic_dipole_magnitude,
            *force,
        )
        lines.append(" ".join(str(value) for value in values))
    (state_dir / "water_CONF_01.extxyz").write_text("\n".join(lines) + "\n")


def _build_fixture(root):
    for state in ("neutral", "reduced", "oxidized"):
        _write_state(root, state)


def test_mlip_expands_vectors_pairs_states_and_selects_mapped_atom(tmp_path):
    _build_fixture(tmp_path)
    parser = mlip(
        tmp_path / "neutral",
        tmp_path / "reduced",
        tmp_path / "oxidized",
        substructure="[O:1]-[H]",
        create_dat=False,
    )
    entry = parser.file_data["water_CONF_01"]

    density_columns = sorted(
        name for name in entry["atom"] if name.startswith("mace_density_coefficient")
    )
    force_columns = sorted(
        name for name in entry["atom"] if name.startswith("mace_forces_eV_per_A")
    )
    assert len(density_columns) == 12
    assert len(force_columns) == 9
    assert entry["substructure"] == (1,)
    assert entry["substructure_match"] == (1, 2)
    assert entry["substructure_bonds"] == ((1, 2),)
    assert entry["atom"]["substructure_map_number"].tolist() == [1, 0, 0]
    assert entry["atom"]["q_mace_polar_neutral"].sum() == pytest.approx(0.0)
    assert entry["atom"]["q_mace_polar_reduced"].sum() == pytest.approx(-1.0)
    assert entry["atom"]["q_mace_polar_oxidized"].sum() == pytest.approx(1.0)
    assert entry["atom"]["fplus"].sum() == pytest.approx(1.0)
    assert entry["atom"]["fminus"].sum() == pytest.approx(1.0)
    assert entry["atom"]["mace_atomic_dipole_magnitude_neutral"][0] > 0
    assert entry["mol"]["dipole"] == pytest.approx((0.1**2 + 0.2**2 + 0.3**2) ** 0.5)
    assert entry["mol"]["dipole_magnitude"] == entry["mol"]["dipole"]
    assert entry["mol"]["ionization_potential"] == pytest.approx(2.0)
    assert entry["mol"]["electron_affinity"] == pytest.approx(-1.0)
    assert entry["mol"]["chemical_potential"] == pytest.approx(-0.5)
    assert entry["mol"]["hardness"] == pytest.approx(3.0)
    assert entry["mol"]["softness"] == pytest.approx(1.0 / 3.0)
    assert entry["mol"]["polarizability_angstrom3"] == pytest.approx(20.0)
    assert entry["mol"]["polarizability"] == pytest.approx(134.967757)


def test_mlip_get_df_writes_only_target_atom_and_smarts_bond(tmp_path):
    fixture_root = tmp_path / "input"
    _build_fixture(fixture_root)
    parser = mlip(
        fixture_root / "neutral",
        fixture_root / "reduced",
        fixture_root / "oxidized",
        substructure="[O:1]-[H]",
        create_dat=False,
    )

    prefix = str(tmp_path / "curated_")
    get_df(
        parser.file_data,
        substructure="[O:1]-[H]",
        prefix=prefix,
        bond_filter=True,
    )

    atom_df = pd.read_csv(Path(f"{prefix}atom_level.csv"))
    bond_df = pd.read_csv(Path(f"{prefix}bond_level.csv"))
    assert atom_df[["atom_index", "atom_type"]].to_dict("records") == [
        {"atom_index": 1, "atom_type": "O"}
    ]
    assert bond_df[["atom1_idx", "atom2_idx"]].to_dict("records") == [
        {"atom1_idx": 2, "atom2_idx": 1}
    ]
    assert len([name for name in atom_df if name.startswith("mace_density")]) == 12


def test_molecular_volume_and_sasa_work_directly_from_mlip_geometry(tmp_path):
    _build_fixture(tmp_path)
    parsed = mlip(
        tmp_path / "neutral",
        tmp_path / "reduced",
        tmp_path / "oxidized",
        create_dat=False,
    ).file_data
    translated = deepcopy(parsed)
    for axis, offset in zip(
        ("x_angstrom", "y_angstrom", "z_angstrom"), (7.25, -3.5, 12.0)
    ):
        translated["water_CONF_01"]["atom"][axis] = (
            translated["water_CONF_01"]["atom"][axis] + offset
        )

    original = sterics(
        {}, parsed, molecular=True, create_dat=False
    ).dd["water_CONF_01"]["mol"]
    moved = sterics(
        {}, translated, molecular=True, create_dat=False
    ).dd["water_CONF_01"]["mol"]

    assert original["molecular_volume_angstrom3"] > 0
    assert original["sasa_angstrom2"] > 0
    assert moved["molecular_volume_angstrom3"] == pytest.approx(
        original["molecular_volume_angstrom3"], abs=1e-9
    )
    assert moved["sasa_angstrom2"] == pytest.approx(
        original["sasa_angstrom2"], abs=1e-9
    )


def test_atom_centred_buried_volume_works_directly_from_mlip_geometry(tmp_path):
    _build_fixture(tmp_path)
    parsed = mlip(
        tmp_path / "neutral",
        tmp_path / "reduced",
        tmp_path / "oxidized",
        substructure="[O:1]-[H]",
        create_dat=False,
    ).file_data

    result = sterics(
        {}, parsed, volume=True, radii=3.0, create_dat=False
    ).dd["water_CONF_01"]["sterics"]

    assert result["atom_index"] == [1]
    assert len(result["buried_volume_r_3.0"]) == 1
    assert 0.0 <= result["buried_volume_r_3.0"][0] <= 100.0


def test_cli_molecular_sterics_writes_mlip_volume_and_sasa(tmp_path, monkeypatch):
    input_root = tmp_path / "input"
    _build_fixture(input_root)
    output = tmp_path / "output"
    output.mkdir()
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "moldscript",
            "--mlip_neutral",
            str(input_root / "neutral"),
            "--mlip_reduced",
            str(input_root / "reduced"),
            "--mlip_oxidized",
            str(input_root / "oxidized"),
            "--molecular_sterics",
            "--no_bond_filter",
            "--output",
            str(output) + os.sep,
        ],
    )

    moldscript_workflow.main()

    molecule = pd.read_csv(output / "molecule_level.csv")
    assert molecule.loc[0, "molecular_volume_angstrom3"] > 0
    assert molecule.loc[0, "sasa_angstrom2"] > 0
    assert molecule.loc[0, "polarizability"] == pytest.approx(134.9678)
    assert molecule.loc[0, "chemical_potential"] == pytest.approx(-0.5)


def test_molecular_sterics_falls_back_when_graph_inference_fails(
    tmp_path, monkeypatch
):
    input_root = tmp_path / "input"
    _build_fixture(input_root)
    parsed = mlip(
        input_root / "neutral",
        input_root / "reduced",
        input_root / "oxidized",
        create_dat=False,
    ).file_data

    def fail_graph_inference(*args, **kwargs):
        raise SystemExit("synthetic valence-assignment failure")

    monkeypatch.setattr("moldscript.sterics.xyz2mol.xyz2mol", fail_graph_inference)
    molecule = sterics({}, parsed, molecular=True, create_dat=False).dd[
        "water_CONF_01"
    ]["mol"]

    assert molecule["molecular_volume_angstrom3"] > 0
    assert molecule["sasa_angstrom2"] > 0


def test_mlip_rejects_geometry_changes_across_vertical_states(tmp_path):
    _write_state(tmp_path, "neutral")
    _write_state(tmp_path, "reduced", coordinate_shift=0.01)
    _write_state(tmp_path, "oxidized")

    with pytest.raises(ValueError, match="Geometry mismatch across vertical states"):
        mlip(
            tmp_path / "neutral",
            tmp_path / "reduced",
            tmp_path / "oxidized",
            create_dat=False,
        )


def test_mlip_rejects_missing_state_partner(tmp_path):
    _write_state(tmp_path, "neutral")
    (tmp_path / "reduced").mkdir()
    _write_state(tmp_path, "oxidized")

    with pytest.raises(ValueError, match="Incomplete MLIP state set"):
        mlip(
            tmp_path / "neutral",
            tmp_path / "reduced",
            tmp_path / "oxidized",
            create_dat=False,
        )
