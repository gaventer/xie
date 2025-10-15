# xie

Cross-interaction (Coulomb) energy between atom groups or molecules from a LAMMPS **data** file using **Chemfiles**.

- Select groups by **atom indices** (1-based ranges/lists) or by **molecule IDs**.
- Save/load selections via **TOML** (no `mode`; auto-detected).
- Units: **SI kJ/mol** (default), **real** (kcal/mol), **metal** (eV).
- Optional orthorhombic **minimum-image** convention.

## Install (editable dev)

```bash
python -m pip install --upgrade pip build wheel setuptools-scm
pip install -e .
```

## Usage

### CLI quickstart

```bash
# atoms by index
xie system.data -A "1-24" -B "25-48" -u si -e 1.0 -m

# molecules by ID (from the LAMMPS data 'mol' column)
xie system.data -M "1" -N "2" -u real

# read selection from TOML
xie system.data -t examples/sel_atoms.toml

# write TOML from a CLI selection
xie system.data -A "1-24" -B "25-48" -w sel.toml

# version
xie -V
```

## Options

```
Positional:
  input                         Path to LAMMPS data file

Selection (choose one mode):
  -A, --group-a "RANGE"         Atoms in group A (1-based ranges/lists)
  -B, --group-b "RANGE"         Atoms in group B
  -M, --mol-a "RANGE"           Molecule IDs for group A (1-based)
  -N, --mol-b "RANGE"           Molecule IDs for group B
  -t, --toml FILE               Read selection (and optional options) from TOML
  -w, --write-toml FILE         Write TOML from the CLI selection

Options:
  -u, --units {si,real,metal}   Energy units (default: si=kJ/mol)
  -e, --epsilon FLOAT           Relative dielectric ε_r (default: 1.0)
  -m, --minimum-image           Apply orthorhombic MIC if box present
  -V, --version                 Show xie version
```

> Ranges/lists support syntax like `1-24,30` and stepping via **fileseq** (e.g., `1-40x2`).

## TOML selection schema (no `mode`)

**Atoms:**
```toml
[selection]
group_a = "1-24,30"
group_b = "25-48"
units = "si"          # optional; CLI overrides
epsilon = 1.0         # optional
minimum_image = true  # optional
```

**Molecules:**
```toml
[selection]
mol_a = "1-3"
mol_b = "4,6"
units = "real"
epsilon = 1.0
minimum_image = false
```

## Unit systems (r in Å, q in e)

- **si**:    \(k_e = 1389.354576\)  kJ·Å·mol⁻¹·e⁻²  
- **real**:  \(k_e = 332.06371\)    kcal·Å·mol⁻¹·e⁻²  
- **metal**: \(k_e = 14.399645\)    eV·Å·e⁻²  

> This is a **direct cross-sum** (no Ewald/PME). Orthorhombic MIC is applied only if `-m` is given and a box exists.

## Versioning & releases

Version comes from **Git tags** via `setuptools-scm`.

```bash
# first release (local)
git tag -a v1.0.0 -m "xie 1.0.0 — initial public release"
python -m build
pip install dist/xie-1.0.0-*.whl
xie -V

# push code (no tags), then publish the tag when ready
git push -u origin main
git push origin v1.0.0
```

