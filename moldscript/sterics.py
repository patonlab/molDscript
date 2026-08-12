######################################################.
#        This file stores the sterimol descriptor class      #
######################################################.


import ast
import os
import time

import cclib
import dbstep.Dbstep as db
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdFreeSASA

from moldscript.argument_parser import load_variables
from moldscript.utils import molecule_keys
import moldscript.xyz2mol as xyz2mol

class sterics:
    """Calculate atom-centred buried volumes and whole-molecule 3D sterics."""

    def __init__(
        self,
        opt_data,
        data_dict,
        volume=False,
        vall=False,
        radii=3,
        output="",
        molecular=False,
        create_dat=True,
    ):
        t1 = time.time()
        self.args = load_variables(
            {"output": output}, "STERICS", create_dat=create_dat
        )
        self.data = opt_data or {}
        self.dd = data_dict
        self.rad = radii
        self.args.log.write("-- Steric Parameter Collection starting")
        if vall is not False or volume is not False:
            if not self.data:
                raise ValueError(
                    "Atom-centred buried volumes require quantum-chemistry structure files."
                )
            if vall is not False:
                self.get_params(vall=vall)
            else:
                self.get_params(volume=volume)
        if molecular:
            self.get_molecular_features()
        elapsed_time = round(time.time() - t1, 2)
        self.args.log.write(f"-- Steric Parameter Collection complete in {elapsed_time} seconds\n")
        self.args.log.finalize()

    def get_molecular_features(self, probe_radius=1.4, grid_spacing=0.2):
        """Add 3D molecular volume (A^3) and SASA (A^2) to ``mol`` data.

        Coordinates can come from either parsed quantum-chemistry files or an
        MLIP EXTXYZ data dictionary.  SASA uses RDKit's FreeSASA implementation
        with periodic-table van der Waals radii and a 1.4 A solvent probe.
        """

        names = molecule_keys(self.dd)
        total = len(names)
        for index, fname in enumerate(names, start=1):
            self.args.log.write_only(
                f"o  Calculating molecular volume and SASA for {fname}"
            )
            mol = self._molecule_for_name(fname)
            volume = float(
                AllChem.ComputeMolVolume(
                    mol,
                    confId=-1,
                    gridSpacing=float(grid_spacing),
                    boxMargin=2.0,
                )
            )
            periodic_table = Chem.GetPeriodicTable()
            atomic_radii = [
                float(periodic_table.GetRvdw(atom.GetAtomicNum()))
                for atom in mol.GetAtoms()
            ]
            sasa_options = rdFreeSASA.SASAOpts()
            sasa_options.probeRadius = float(probe_radius)
            sasa = float(rdFreeSASA.CalcSASA(mol, atomic_radii, opts=sasa_options))
            if not np.isfinite(volume) or volume <= 0.0:
                raise ValueError(f"RDKit returned an invalid molecular volume for {fname}")
            if not np.isfinite(sasa) or sasa <= 0.0:
                raise ValueError(f"RDKit/FreeSASA returned an invalid SASA for {fname}")
            self.dd[fname]["mol"]["molecular_volume_angstrom3"] = volume
            self.dd[fname]["mol"]["sasa_angstrom2"] = sasa
            if total:
                percent = int((index / total) * 100)
                if percent % 5 == 0 or index == total:
                    self.args.log.write_only(
                        f"Progress: {percent}% ({index}/{total})"
                    )

    def _molecule_for_name(self, fname):
        if fname in self.data:
            ccdata = cclib.io.ccread(self.data[fname])
            if ccdata is None or not hasattr(ccdata, "atomcoords"):
                raise ValueError(f"Could not read molecular coordinates for {fname}")
            atomnos = np.asarray(ccdata.atomnos, dtype=int)
            coords = np.asarray(ccdata.atomcoords[-1], dtype=float)
            charge = int(getattr(ccdata, "charge", 0))
        else:
            entry = self.dd[fname]
            atomnos = np.asarray(entry["atom"]["atomnos"], dtype=int)
            coords = np.column_stack(
                (
                    entry["atom"]["x_angstrom"],
                    entry["atom"]["y_angstrom"],
                    entry["atom"]["z_angstrom"],
                )
            ).astype(float)
            charge_value = entry["mol"].get("mace_polar_charge", 0)
            try:
                charge = int(round(float(charge_value)))
            except (TypeError, ValueError):
                charge = 0
        try:
            mol = xyz2mol.xyz2mol(
                [int(value) for value in atomnos], coords, charge=charge
            )[0]
        except (Exception, SystemExit) as exc:
            raise ValueError(
                f"Could not infer a molecular graph for 3D sterics: {fname}"
            ) from exc
        if mol.GetNumConformers() == 0:
            raise ValueError(f"No 3D conformer was constructed for {fname}")
        return mol
    def get_params(self, vall=False, volume=False):
        try:
            self.rad = [float(self.rad)]
        except:
            self.rad = ast.literal_eval(self.rad)
        total = len(self.data)
        last_step = 0
        for i, fname in enumerate(self.data.keys(), start=1):
            file_name = self.data[fname]
            percent = int((i / total) * 100) if total else 100
            step = percent // 5
            if step > last_step:
                for s in range(last_step + 1, step + 1):
                    # progress printed to stdout and written to file
                    self.args.log.write(f"Progress: {s * 5}% ({i}/{total})")
                last_step = step
            # per-file messages go to the module .dat only
            self.args.log.write_only(f'o  Calculating steric parameters for {fname}')
            if vall:
                ccdata = cclib.io.ccread(file_name)
                atoms = range(1,len(ccdata.atomnos)+1)
            else:
                self.args.log.write_only(f"\t - Limiting volume calculation to the following indices: {self.dd[fname]['substructure']}")
                try:
                    atoms = self.dd[fname]['substructure'] 
                except:
                    self.args.log.write_only('\tPlease include a --substructure or specify --vall to get all buried volumes.')
                    break           
            self.dd[fname]['sterics'] = {}              
            for radius in self.rad:
                radius = float(radius)
                self.args.log.write(f'\t - Calculating buried volume for {fname} at radius {radius}.\n\tThis may take a moment...')
                self.get_vbur(radius, atoms, fname, file_name)
            


    def get_vbur(self, radius, indexes, fname, file_name):
        
        bv_list = []
        idx_list = []
        for i in indexes:
            mol = db.dbstep(file_name, atom1=i, b=True, quiet=True, r=radius, grid=0.1, noH=True, scalevdw=1.17, exclude=str(i))
            bv = mol.bur_vol
            bv_list.append(bv)
            idx_list.append(i)
        self.dd[fname]['sterics'][f'buried_volume_r_{radius}'] = bv_list   
        self.dd[fname]['sterics'][f'atom_index'] = idx_list
        #remove the temp files created by dbstep
        f_woe = file_name.rsplit('.', 1)[0] 
        tmp_py = f_woe+ '_steric.py'
        tmp_xyz = f_woe + '_transform.xyz'
        for temporary in (tmp_py, tmp_xyz):
            if os.path.exists(temporary):
                os.remove(temporary)

    def get_filename(self, fullname):
        flist = list(self.dd.keys())
        try:
            fullname = fullname.split("/")[-1]
        except:
            pass
        tempname = fullname
        try:
            findex = flist.index(tempname)
            keyname = flist[findex]
            return keyname
        except ValueError:
            pass
        for i in range(fullname.count("_")):
            try:
                findex = flist.index(tempname)
                keyname = flist[findex]
                return keyname
            except:
                tempname = tempname.rsplit("_", 1)[0]
        self.args.log.write_only(
            f"Error processing file {fullname}. Ensure consistent naming as described in the docs."
        )

            
