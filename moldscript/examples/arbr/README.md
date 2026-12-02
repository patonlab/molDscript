# ArBr500 descriptor comparison

![Atom-, bond-, and molecule-level linear CKA for MIDI, Def2-SVP, Def2-TZVP, and MLIP](arbr500_cka.svg)

**Linear centered kernel alignment (CKA) of moLDscript descriptors for 500 aryl bromides.** The atom panel compares Hirshfeld charges (neutral atomic charges for the MLIP) and three Fukui indices. The bond panel compares bond lengths. The molecule panel uses the descriptors shared by each pair of methods. DFT–MLIP pairs share dipole magnitude, vertical electron affinity (EA), and vertical ionization energy (IE). DFT–DFT pairs share ten descriptors. Bond scores range from 0.9981 to 0.9997 off the diagonal and round to 1.00 in the figure.

## Regenerate the figure

Run these commands in the directory containing this README and the four data folders (`midi`, `svp`, `tzvp`, and `mace_polar`).

```sh
python -m pip install numpy pandas matplotlib
python generate_cka_figure.py
```

The script reads the atom, bond, and molecule CSVs from each folder and writes `arbr500_cka.svg` and `arbr500_cka.png`. Add `--individual` to also export the three panels separately.

For each method pair, the script matches rows by filename and, where applicable, atom index or unordered bond endpoints. It keeps complete observations, drops constant descriptors, and standardizes each remaining column within each method before computing linear CKA.
