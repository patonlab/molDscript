######################################################.
#        This file stores the mlip class             #
######################################################.

import datetime
import shlex
import time
from pathlib import Path

import numpy as np
from rdkit import Chem

from moldscript.argument_parser import load_variables
from moldscript.utils import eV_to_hartree
import moldscript.xyz2mol as xyz2mol


STATE_ORDER = ("neutral", "reduced", "oxidized")
TARGET_FLAG_PROPERTIES = ("is_moldscript_target", "is_target_partner")
PROVENANCE_FIELDS = (
    "case",
    "component_type",
    "component_label",
    "component_id",
    "conformer_id",
    "conformer_rank",
    "target_atom_label",
    "target_atom_index_0based",
    "target_atom_index_1based",
    "target_atom_symbol",
    "target_partner_index_0based",
    "target_partner_index_1based",
    "target_partner_symbol",
    "target_bond_label",
    "source_file",
    "source_xyz_sha256",
    "mace_polar_model",
    "mace_polar_charge",
    "mace_polar_spin",
    "mace_polar_geometry_type",
    "mace_polar_charge_convention",
    "mace_polar_runner_version",
)


class mlip:
    """
    Parse MACE-Polar EXTXYZ files into a dictionary compatible with get_df.

    Expected folder layout:
      - neutral/*.extxyz
      - reduced/*.extxyz (optional)
      - oxidized/*.extxyz (optional)

    Vector-valued atomic arrays are expanded into stable scalar columns. For
    example, ``mace_density_coefficients:R:4`` becomes
    ``mace_density_coefficient_000`` through ``_003`` before each state suffix
    is added.

    When ``substructure`` is supplied, a molecular graph is inferred directly
    from the fixed EXTXYZ geometry and the SMARTS match is checked against any
    embedded ``is_moldscript_target`` and ``is_target_partner`` flags. SMARTS
    atom map ``:1`` selects the atom-level row; bonds in the SMARTS select the
    bond-level rows. An unmapped SMARTS retains all atoms in its unique match.
    """

    def __init__(
        self,
        neutral,
        reduced="",
        oxidized="",
        data_dict=None,
        atom_charge_property="q_mace_polar",
        file_glob="*.extxyz",
        substructure="",
        output="",
        create_dat=True,
    ):
        start_time_overall = time.time()
        self.args = load_variables({"output": output}, "MLIP", create_dat=create_dat)
        self.neutral = Path(neutral)
        self.reduced = Path(reduced) if reduced else None
        self.oxidized = Path(oxidized) if oxidized else None
        self.file_glob = file_glob
        self.atom_charge_property = atom_charge_property
        self.substructure = substructure
        self.substructure_query = self._compile_substructure(substructure)
        self.ptable = Chem.GetPeriodicTable()

        self._progress_total = self._count_input_files()
        self._progress_done = 0
        self._progress_step = 0

        self.args.log.write("-- MLIP Parameter Collection starting")

        if data_dict is None or data_dict == {}:
            self.data_dict = {"CPU_time": []}
        else:
            self.data_dict = data_dict
            self.data_dict.setdefault("CPU_time", [])

        # key -> {"neutral": record, "reduced": record, "oxidized": record}
        self.state_records = {}

        self._parse_state_dir(self.neutral, "neutral")
        if self.reduced is not None:
            self._parse_state_dir(self.reduced, "reduced")
        if self.oxidized is not None:
            self._parse_state_dir(self.oxidized, "oxidized")

        self._validate_state_records()
        self.file_data = self._build_data_dict()
        elapsed_time = round(time.time() - start_time_overall, 2)
        self.args.log.write(f"-- MLIP Parameter Collection complete in {elapsed_time} seconds")
        self.args.log.finalize()

    def _requested_states(self):
        states = ["neutral"]
        if self.reduced is not None:
            states.append("reduced")
        if self.oxidized is not None:
            states.append("oxidized")
        return tuple(states)

    def _count_input_files(self):
        total = len(list(self.neutral.glob(self.file_glob)))
        if self.reduced is not None:
            total += len(list(self.reduced.glob(self.file_glob)))
        if self.oxidized is not None:
            total += len(list(self.oxidized.glob(self.file_glob)))
        return total

    def _report_progress(self):
        if self._progress_total == 0:
            return
        percent = int((self._progress_done / self._progress_total) * 100)
        step = percent // 5
        if step > self._progress_step:
            for marker in range(self._progress_step + 1, step + 1):
                self.args.log.write(
                    f"Progress: {marker * 5}% ({self._progress_done}/{self._progress_total})"
                )
            self._progress_step = step

    def _parse_state_dir(self, state_dir, state):
        if not state_dir.is_dir():
            raise FileNotFoundError(f"MLIP {state} directory does not exist: {state_dir}")

        files = sorted(state_dir.glob(self.file_glob))
        for file_path in files:
            record = self._read_extxyz(file_path)
            self.args.log.write_only(f"o  Parsing MLIP data from {file_path.name}")
            declared_state = record["header"].get("mace_polar_state", "")
            state_aliases = {
                "neutral": {"neutral"},
                "reduced": {"reduced", "anion_Nplus1"},
                "oxidized": {"oxidized", "cation_Nminus1"},
            }
            if declared_state and declared_state not in state_aliases[state]:
                raise ValueError(
                    f"State mismatch for {file_path}: directory is {state!r}, "
                    f"header declares {declared_state!r}"
                )
            key = self._canonical_key(record["header"], file_path)
            state_bucket = self.state_records.setdefault(key, {})
            if state in state_bucket:
                raise ValueError(f"Duplicate {state} MLIP record for {key}: {file_path}")
            state_bucket[state] = record
            self._progress_done += 1
            self._report_progress()
        if not files:
            self.args.log.write(f"!  No MLIP files found in {state_dir}")

    def _validate_state_records(self):
        if not self.state_records:
            return

        expected_states = set(self._requested_states())
        for key, states in sorted(self.state_records.items()):
            observed_states = set(states)
            if observed_states != expected_states:
                missing = sorted(expected_states - observed_states)
                unexpected = sorted(observed_states - expected_states)
                raise ValueError(
                    f"Incomplete MLIP state set for {key}: missing={missing}, "
                    f"unexpected={unexpected}"
                )

            base = states["neutral"]
            self._validate_target_flags(key, base)
            for state in self._requested_states():
                record = states[state]
                if record["natoms"] != base["natoms"]:
                    raise ValueError(f"Atom-count mismatch across states for {key}")
                if record["symbols"] != base["symbols"]:
                    raise ValueError(f"Atom-order or element mismatch across states for {key}")
                if record["property_schema"] != base["property_schema"]:
                    raise ValueError(f"EXTXYZ Properties schema mismatch across states for {key}")
                if not np.allclose(
                    np.asarray(record["coords"], dtype=float),
                    np.asarray(base["coords"], dtype=float),
                    rtol=0.0,
                    atol=1.0e-10,
                ):
                    raise ValueError(f"Geometry mismatch across vertical states for {key}")

                for identity_field in ("conformer_id", "component_id", "source_xyz_sha256"):
                    base_value = base["header"].get(identity_field, "")
                    value = record["header"].get(identity_field, "")
                    if base_value and value and base_value != value:
                        raise ValueError(
                            f"Header identity mismatch for {key}: {identity_field} differs"
                        )

                for prop_name, values in record["atom_props"].items():
                    array = np.asarray(values)
                    if len(array) != base["natoms"]:
                        raise ValueError(
                            f"Atomic property {prop_name!r} has the wrong length for {key}"
                        )
                    if np.issubdtype(array.dtype, np.number) and not np.all(np.isfinite(array)):
                        raise ValueError(
                            f"Atomic property {prop_name!r} contains non-finite values for {key}"
                        )

                charges = record["atom_props"].get(self.atom_charge_property)
                if charges is None:
                    raise ValueError(
                        f"Required atomic charge property {self.atom_charge_property!r} "
                        f"is missing from {record['file_path']}"
                    )

                self._validate_target_flags(key, record)
                for flag_name in TARGET_FLAG_PROPERTIES:
                    base_flag = base["atom_props"].get(flag_name)
                    state_flag = record["atom_props"].get(flag_name)
                    if base_flag is None and state_flag is None:
                        continue
                    if base_flag is None or state_flag is None or not np.array_equal(
                        base_flag, state_flag
                    ):
                        raise ValueError(f"Target audit flag mismatch across states for {key}")

    def _validate_target_flags(self, key, record):
        for flag_name, header_name in (
            ("is_moldscript_target", "target_atom_index_0based"),
            ("is_target_partner", "target_partner_index_0based"),
        ):
            values = record["atom_props"].get(flag_name)
            if values is None:
                continue
            flags = np.asarray(values, dtype=int)
            if not np.all(np.isin(flags, (0, 1))) or int(flags.sum()) != 1:
                raise ValueError(f"{flag_name} must select exactly one atom for {key}")
            header_index = self._optional_int(record["header"].get(header_name))
            flag_index = int(np.flatnonzero(flags)[0])
            if header_index is not None and flag_index != header_index:
                raise ValueError(
                    f"{flag_name} disagrees with {header_name} for {key}: "
                    f"{flag_index} != {header_index}"
                )

    def _build_data_dict(self):
        if not self.state_records:
            self.args.log.write("x  Could not find MLIP files to obtain information")
            return self.data_dict

        for key, states in sorted(self.state_records.items()):
            base_record = states["neutral"]
            symbols = base_record["symbols"]
            coords = np.asarray(base_record["coords"], dtype=float)
            atomnos = np.asarray(
                [self.ptable.GetAtomicNumber(symbol) for symbol in symbols], dtype=int
            )

            entry = {
                "mol": {},
                "atom": {},
                "bond": {},
                "CPU_time": datetime.timedelta(0),
            }

            entry["atom"]["atomnos"] = atomnos
            entry["atom"]["x_angstrom"] = coords[:, 0]
            entry["atom"]["y_angstrom"] = coords[:, 1]
            entry["atom"]["z_angstrom"] = coords[:, 2]
            entry["bond"]["bond_length"] = self._bond_length_matrix(coords)

            for field in PROVENANCE_FIELDS:
                if field in base_record["header"]:
                    entry["mol"][field] = self._header_scalar(base_record["header"][field])

            # Preserve all state energies and dipoles in their native MACE units.
            for state in STATE_ORDER:
                record = states.get(state)
                energy = self._state_energy_ev(record)
                dipole = self._record_dipole(record)
                entry["mol"][f"mace_polar_energy_eV_{state}"] = energy
                entry["mol"][f"mace_polar_dipole_x_{state}"] = dipole[0]
                entry["mol"][f"mace_polar_dipole_y_{state}"] = dipole[1]
                entry["mol"][f"mace_polar_dipole_z_{state}"] = dipole[2]

            e_neutral_ev = self._state_energy_ev(states.get("neutral"))
            e_reduced_ev = self._state_energy_ev(states.get("reduced"))
            e_oxidized_ev = self._state_energy_ev(states.get("oxidized"))

            entry["mol"]["scfenergy"] = (
                e_neutral_ev * eV_to_hartree if np.isfinite(e_neutral_ev) else np.nan
            )

            ip_ev = (
                e_oxidized_ev - e_neutral_ev
                if np.isfinite(e_oxidized_ev) and np.isfinite(e_neutral_ev)
                else np.nan
            )
            attachment_ev = (
                e_reduced_ev - e_neutral_ev
                if np.isfinite(e_reduced_ev) and np.isfinite(e_neutral_ev)
                else np.nan
            )
            # Electron affinity is the energy released on attachment, E(N)-E(N+1),
            # not the raw attachment-state energy difference above.
            ea_ev = -attachment_ev if np.isfinite(attachment_ev) else np.nan

            # Preserve the historical molDscript vertical-state columns in Hartree.
            entry["mol"]["vertical_ie"] = (
                ip_ev * eV_to_hartree if np.isfinite(ip_ev) else np.nan
            )
            entry["mol"]["vertical_ea"] = (
                attachment_ev * eV_to_hartree
                if np.isfinite(attachment_ev)
                else np.nan
            )
            entry["mol"]["vertical_attachment_energy_hartree"] = entry["mol"][
                "vertical_ea"
            ]

            # Canonical conceptual-DFT descriptors use the same eV convention as
            # the xTB/AQME columns in the Alegre ESOL workflow.
            entry["mol"]["ionization_potential"] = ip_ev
            entry["mol"]["ionization_potential_eV"] = ip_ev
            entry["mol"]["electron_affinity"] = ea_ev
            entry["mol"]["electron_affinity_eV"] = ea_ev
            entry["mol"]["ionization_potential_hartree"] = (
                ip_ev * eV_to_hartree if np.isfinite(ip_ev) else np.nan
            )
            entry["mol"]["electron_affinity_hartree"] = (
                ea_ev * eV_to_hartree if np.isfinite(ea_ev) else np.nan
            )

            if np.isfinite(ip_ev) and np.isfinite(ea_ev):
                chemical_potential_ev = -0.5 * (ip_ev + ea_ev)
                hardness_ev = ip_ev - ea_ev
                softness_per_ev = (
                    1.0 / hardness_ev
                    if not np.isclose(hardness_ev, 0.0, rtol=0.0, atol=1.0e-15)
                    else np.nan
                )
            else:
                chemical_potential_ev = np.nan
                hardness_ev = np.nan
                softness_per_ev = np.nan
            entry["mol"]["chemical_potential"] = chemical_potential_ev
            entry["mol"]["chemical_potential_eV"] = chemical_potential_ev
            entry["mol"]["hardness"] = hardness_ev
            entry["mol"]["hardness_eV"] = hardness_ev
            entry["mol"]["softness"] = softness_per_ev
            entry["mol"]["softness_per_eV"] = softness_per_ev
            entry["mol"]["chemical_potential_hartree"] = (
                chemical_potential_ev * eV_to_hartree
                if np.isfinite(chemical_potential_ev)
                else np.nan
            )
            entry["mol"]["hardness_hartree"] = (
                hardness_ev * eV_to_hartree if np.isfinite(hardness_ev) else np.nan
            )
            entry["mol"]["softness_per_hartree"] = (
                softness_per_ev / eV_to_hartree
                if np.isfinite(softness_per_ev)
                else np.nan
            )

            dipole = self._dipole_vector(states)
            entry["mol"]["dipole_x"] = dipole[0]
            entry["mol"]["dipole_y"] = dipole[1]
            entry["mol"]["dipole_z"] = dipole[2]
            entry["mol"]["dipole"] = (
                float(np.linalg.norm(dipole)) if np.all(np.isfinite(dipole)) else np.nan
            )
            entry["mol"]["dipole_magnitude"] = entry["mol"]["dipole"]

            self._add_polarizability(entry["mol"], base_record["header"])

            self._add_atomwise_state_properties(entry["atom"], states, len(atomnos))

            q_neutral = self._state_charges(states.get("neutral"), len(atomnos))
            q_reduced = self._state_charges(states.get("reduced"), len(atomnos))
            q_oxidized = self._state_charges(states.get("oxidized"), len(atomnos))

            # Follow the sign convention already used in fukui.py.
            if np.all(np.isfinite(q_neutral)) and np.all(np.isfinite(q_reduced)):
                fplus = -1.0 * (q_reduced - q_neutral)
            else:
                fplus = np.full(len(atomnos), np.nan)

            if np.all(np.isfinite(q_neutral)) and np.all(np.isfinite(q_oxidized)):
                fminus = -1.0 * (q_neutral - q_oxidized)
            else:
                fminus = np.full(len(atomnos), np.nan)

            entry["atom"]["fplus"] = fplus
            entry["atom"]["fminus"] = fminus
            entry["atom"]["frad"] = 0.5 * (fplus + fminus)
            entry["atom"]["charges_neutral"] = q_neutral

            entry["mol"].setdefault("smiles", "")
            if self.substructure_query is not None:
                mol = self._record_to_mol(base_record)
                entry["mol"]["smiles"] = Chem.MolToSmiles(mol)
                match = self._match_substructure(key, mol, base_record)
                entry["substructure"] = match["atom_indices_1based"]
                entry["substructure_match"] = match["all_atom_indices_1based"]
                entry["substructure_bonds"] = match["bond_indices_1based"]
                entry["atom"]["substructure_map_number"] = match["map_numbers"]

            self.data_dict[key] = entry

        return self.data_dict

    def _add_polarizability(self, mol_dict, header):
        """Expose the finite-field scalar in both paper and AQME/xTB units."""

        angstrom3 = self._number(
            header.get("mace_polar_polarizability_iso_angstrom3")
        )
        a0_3 = self._number(header.get("mace_polar_polarizability_iso_a0_3"))
        bohr_angstrom = 0.529177210903
        if np.isfinite(angstrom3) and not np.isfinite(a0_3):
            a0_3 = angstrom3 / (bohr_angstrom**3)
        elif np.isfinite(a0_3) and not np.isfinite(angstrom3):
            angstrom3 = a0_3 * (bohr_angstrom**3)
        if not np.isfinite(angstrom3) or not np.isfinite(a0_3):
            return
        mol_dict["polarizability"] = float(a0_3)
        mol_dict["polarizability_a0_3"] = float(a0_3)
        mol_dict["polarizability_angstrom3"] = float(angstrom3)
        field = self._number(
            header.get("mace_polar_polarizability_field_V_per_A")
        )
        if np.isfinite(field):
            mol_dict["polarizability_field_V_per_A"] = float(field)

    def _add_atomwise_state_properties(self, atom_dict, states, natoms):
        property_names = sorted(
            {
                property_name
                for record in states.values()
                for property_name in record["atom_props"]
            }
        )
        base = states["neutral"]
        for property_name in property_names:
            if property_name in TARGET_FLAG_PROPERTIES:
                values = base["atom_props"].get(property_name)
                if values is not None:
                    atom_dict[property_name] = np.asarray(values, dtype=int)
                continue

            for state in STATE_ORDER:
                record = states.get(state)
                if record is None or property_name not in record["atom_props"]:
                    values = np.full(natoms, np.nan)
                else:
                    values = np.asarray(record["atom_props"][property_name])
                atom_dict[f"{property_name}_{state}"] = values

    def _compile_substructure(self, smarts):
        if not smarts:
            return None
        query = Chem.MolFromSmarts(smarts)
        if query is None:
            raise ValueError(f"RDKit could not parse SMARTS pattern: {smarts}")
        target_positions = [
            atom.GetIdx() for atom in query.GetAtoms() if atom.GetAtomMapNum() == 1
        ]
        if len(target_positions) > 1:
            raise ValueError("SMARTS atom map :1 may appear at most once")
        return query

    def _record_to_mol(self, record):
        atomnos = [self.ptable.GetAtomicNumber(symbol) for symbol in record["symbols"]]
        charge = self._optional_int(record["header"].get("mace_polar_charge"))
        if charge is None:
            charge = self._optional_int(record["header"].get("charge"))
        if charge is None:
            charge = 0
        try:
            return xyz2mol.xyz2mol(atomnos, record["coords"], charge=charge)[0]
        except (Exception, SystemExit) as exc:
            raise ValueError(
                f"Could not infer a molecular graph from {record['file_path']} for SMARTS matching"
            ) from exc

    def _match_substructure(self, key, mol, record):
        query = self.substructure_query
        matches = list(mol.GetSubstructMatches(query, uniquify=True))
        if not matches:
            raise ValueError(f"SMARTS {self.substructure!r} did not match {key}")

        target_positions = [
            atom.GetIdx() for atom in query.GetAtoms() if atom.GetAtomMapNum() == 1
        ]
        target_position = target_positions[0] if target_positions else None
        target_index = self._flag_or_header_index(
            record, "is_moldscript_target", "target_atom_index_0based"
        )
        partner_index = self._flag_or_header_index(
            record, "is_target_partner", "target_partner_index_0based"
        )

        candidates = matches
        if target_position is not None and target_index is not None:
            candidates = [match for match in candidates if match[target_position] == target_index]

        if target_position is not None and partner_index is not None:
            query_neighbor_positions = [
                neighbor.GetIdx()
                for neighbor in query.GetAtomWithIdx(target_position).GetNeighbors()
            ]
            candidates = [
                match
                for match in candidates
                if any(match[position] == partner_index for position in query_neighbor_positions)
            ]

        if len(candidates) != 1:
            raise ValueError(
                f"SMARTS {self.substructure!r} must identify one audited match for {key}; "
                f"found {len(candidates)} after target-flag validation"
            )

        match = candidates[0]
        if target_position is not None:
            atom_indices = (match[target_position] + 1,)
        else:
            atom_indices = tuple(atom_index + 1 for atom_index in match)

        bond_indices = []
        for bond in query.GetBonds():
            begin = match[bond.GetBeginAtomIdx()] + 1
            end = match[bond.GetEndAtomIdx()] + 1
            bond_indices.append(tuple(sorted((begin, end))))

        map_numbers = np.zeros(record["natoms"], dtype=int)
        for query_atom in query.GetAtoms():
            map_number = query_atom.GetAtomMapNum()
            if map_number:
                map_numbers[match[query_atom.GetIdx()]] = map_number

        return {
            "atom_indices_1based": tuple(atom_indices),
            "all_atom_indices_1based": tuple(atom_index + 1 for atom_index in match),
            "bond_indices_1based": tuple(sorted(set(bond_indices))),
            "map_numbers": map_numbers,
        }

    def _flag_or_header_index(self, record, flag_name, header_name):
        flag_values = record["atom_props"].get(flag_name)
        flag_index = None
        if flag_values is not None:
            indices = np.flatnonzero(np.asarray(flag_values, dtype=int))
            if len(indices) != 1:
                raise ValueError(
                    f"{flag_name} must select exactly one atom in {record['file_path']}"
                )
            flag_index = int(indices[0])

        header_index = self._optional_int(record["header"].get(header_name))
        if flag_index is not None and header_index is not None and flag_index != header_index:
            raise ValueError(
                f"{flag_name} disagrees with {header_name} in {record['file_path']}"
            )
        return flag_index if flag_index is not None else header_index

    def _read_extxyz(self, file_path):
        lines = file_path.read_text(encoding="utf-8").splitlines()
        if len(lines) < 2:
            raise ValueError(f"Invalid EXTXYZ file: {file_path}")

        try:
            natoms = int(lines[0].strip())
        except ValueError as exc:
            raise ValueError(f"Invalid atom count in EXTXYZ file: {file_path}") from exc
        if natoms < 1 or len(lines) < natoms + 2:
            raise ValueError(f"Truncated EXTXYZ file: {file_path}")

        header = self._parse_header_line(lines[1].strip())
        if "Properties" not in header:
            raise ValueError(f"EXTXYZ Properties schema is missing from {file_path}")
        schema = self._parse_properties_schema(header["Properties"])
        expected_columns = sum(ncols for _, _, ncols in schema)

        property_specs = []
        for name, kind, ncols in schema:
            if name in ("species", "pos"):
                continue
            for component_index in range(ncols):
                property_specs.append(
                    (
                        name,
                        kind,
                        component_index,
                        self._flattened_property_name(name, ncols, component_index),
                    )
                )

        symbols = []
        coords = []
        atom_props = {flat_name: [] for _, _, _, flat_name in property_specs}

        for atom_line_number, line in enumerate(lines[2 : 2 + natoms], start=1):
            tokens = line.split()
            if len(tokens) != expected_columns:
                raise ValueError(
                    f"EXTXYZ atom row {atom_line_number} in {file_path} has "
                    f"{len(tokens)} columns; expected {expected_columns}"
                )

            row = {}
            cursor = 0
            for name, kind, ncols in schema:
                values = [
                    self._parse_atom_token(token, kind)
                    for token in tokens[cursor : cursor + ncols]
                ]
                cursor += ncols
                row[name] = values

            if "species" not in row or len(row["species"]) != 1:
                raise ValueError(f"EXTXYZ species:S:1 field is missing from {file_path}")
            if "pos" not in row or len(row["pos"]) != 3:
                raise ValueError(f"EXTXYZ pos:R:3 field is missing from {file_path}")
            symbols.append(str(row["species"][0]))
            coords.append([float(value) for value in row["pos"]])

            for original_name, _, component_index, flat_name in property_specs:
                atom_props[flat_name].append(row[original_name][component_index])

        property_kinds = {
            flat_name: kind for _, kind, _, flat_name in property_specs
        }
        for property_name, values in atom_props.items():
            kind = property_kinds[property_name]
            if kind in ("I", "L"):
                atom_props[property_name] = np.asarray(values, dtype=int)
            elif kind == "R":
                atom_props[property_name] = np.asarray(values, dtype=float)
            else:
                atom_props[property_name] = np.asarray(values, dtype=object)

        return {
            "file_path": str(file_path),
            "natoms": natoms,
            "header": header,
            "symbols": symbols,
            "coords": coords,
            "atom_props": atom_props,
            "property_schema": tuple(schema),
        }

    def _parse_header_line(self, line):
        out = {}
        for token in shlex.split(line):
            if "=" not in token:
                continue
            key, value = token.split("=", 1)
            out[key] = value
        return out

    def _parse_properties_schema(self, properties):
        # e.g. species:S:1:pos:R:3:q_mace_polar:R:1
        parts = properties.split(":")
        if len(parts) % 3 != 0:
            raise ValueError(f"Malformed EXTXYZ Properties schema: {properties}")
        schema = []
        for index in range(0, len(parts), 3):
            name, kind, width_text = parts[index : index + 3]
            if kind not in ("S", "R", "I", "L"):
                raise ValueError(f"Unsupported EXTXYZ property type {kind!r}")
            try:
                width = int(width_text)
            except ValueError as exc:
                raise ValueError(f"Invalid EXTXYZ property width: {width_text}") from exc
            if width < 1:
                raise ValueError(f"EXTXYZ property width must be positive: {properties}")
            schema.append((name, kind, width))
        return schema

    def _flattened_property_name(self, name, ncols, component_index):
        if ncols == 1:
            return name
        if name == "mace_density_coefficients":
            name = "mace_density_coefficient"
        return f"{name}_{component_index:03d}"

    def _parse_atom_token(self, token, kind):
        if kind == "S":
            return token
        if kind == "R":
            return float(token)
        if kind == "I":
            return int(token)
        if kind == "L":
            normalized = token.strip().upper()
            if normalized in ("T", "TRUE", "1"):
                return 1
            if normalized in ("F", "FALSE", "0"):
                return 0
            raise ValueError(f"Invalid EXTXYZ logical value: {token}")
        raise ValueError(f"Unsupported EXTXYZ property type: {kind}")

    def _canonical_key(self, header, file_path):
        conformer_id = header.get("conformer_id", "")
        if conformer_id:
            return conformer_id

        source = header.get("source_file", "")
        if source:
            return Path(source).stem

        stem = file_path.stem
        suffixes = (
            "_neutral_vertical",
            "_anion_Nplus1_vertical",
            "_cation_Nminus1_vertical",
            "_neutral",
            "_anion_Nplus1",
            "_cation_Nminus1",
        )
        for suffix in suffixes:
            if stem.endswith(suffix):
                return stem[: -len(suffix)]
        return stem

    def _state_energy_ev(self, record):
        if record is None:
            return np.nan
        return self._number(record["header"].get("mace_polar_energy_eV"))

    def _state_charges(self, record, natoms):
        if record is None:
            return np.full(natoms, np.nan)
        values = record["atom_props"].get(self.atom_charge_property)
        if values is None:
            return np.full(natoms, np.nan)
        array = np.asarray(values, dtype=float)
        if len(array) != natoms:
            raise ValueError(
                f"Atomic charge property has the wrong length in {record['file_path']}"
            )
        return array

    def _record_dipole(self, record):
        if record is None:
            return np.asarray([np.nan, np.nan, np.nan], dtype=float)
        header = record["header"]
        return np.asarray(
            [
                self._number(header.get("mace_polar_dipole_x")),
                self._number(header.get("mace_polar_dipole_y")),
                self._number(header.get("mace_polar_dipole_z")),
            ],
            dtype=float,
        )

    def _dipole_vector(self, states):
        for state in STATE_ORDER:
            vector = self._record_dipole(states.get(state))
            if np.any(np.isfinite(vector)):
                return vector
        return np.asarray([np.nan, np.nan, np.nan], dtype=float)

    def _bond_length_matrix(self, coords):
        coords = np.asarray(coords, dtype=float)
        natoms = len(coords)
        out = np.zeros((natoms, natoms), dtype=float)
        for atom_index in range(natoms):
            delta = coords - coords[atom_index]
            out[atom_index, :] = np.sqrt(np.sum(delta * delta, axis=1))
        return out

    def _header_scalar(self, value):
        if value is None:
            return ""
        try:
            number = float(value)
        except (TypeError, ValueError):
            return value
        if number.is_integer():
            return int(number)
        return number

    def _number(self, value):
        try:
            return float(value)
        except (TypeError, ValueError):
            return np.nan

    def _optional_int(self, value):
        if value in (None, ""):
            return None
        try:
            return int(value)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Expected an integer EXTXYZ header value, received {value!r}") from exc
