#!/usr/bin/env python3
"""
xie — Cross-interaction (Coulomb) energy between atom groups or molecules
from a LAMMPS *data* file using Chemfiles.

Features
--------
- Select groups by atom indices (1-based ranges/lists) or by molecule IDs.
- Read/write selections via TOML (no 'mode' key; auto-detected by keys).
- Units: SI kJ/mol (default), LAMMPS real (kcal/mol), or metal (eV).
- Optional orthorhombic minimum-image wrapping if a box is present.

Quick examples
--------------
Atoms (CLI):
    xie system.data -A "1-24" -B "25-48" -u si -e 1.0 -m
Molecules (CLI):
    xie system.data -M "1" -N "2" -u real
From TOML:
    xie system.data -t examples/sel_atoms.toml
Write TOML from CLI:
    xie system.data -A "1-24" -B "25-48" -w sel.toml
Version:
    xie -V

Dependencies
------------
pip install chemfiles fileseq
# (Python < 3.11) for TOML reading:
pip install tomli
"""

from __future__ import annotations

import argparse
import math
from typing import List, Sequence, Tuple, Dict, Any

import chemfiles as chfl
from fileseq import FrameSet

# --- Version from package metadata (installed) or from local Git (dev) ---
from importlib.metadata import version as _pkg_version, PackageNotFoundError
def _resolve_version() -> str:
    try:
        return _pkg_version("xie")  # installed dist metadata
    except PackageNotFoundError:
        pass
    try:
        from setuptools_scm import get_version  # only when running from source
        return get_version(root=".", relative_to=__file__)
    except Exception:
        return "0+local"
__version__ = _resolve_version()

# TOML reader: stdlib 'tomllib' on 3.11+, else fall back to 'tomli'
try:
    import tomllib  # type: ignore[attr-defined]
except Exception:  # pragma: no cover
    tomllib = None  # will gate use below


# --------------------------- helpers: parsing & physics ---------------------------

def parse_index_list(spec: str) -> List[int]:
    """Parse 1-based atom indices/ranges like '1-5,8,10-12' → 0-based sorted list."""
    return sorted({i - 1 for i in FrameSet(spec)})


def parse_molid_list(spec: str) -> List[int]:
    """Parse 1-based molecule IDs/ranges like '1-3,7' → sorted unique IDs (still 1-based)."""
    return sorted({int(i) for i in FrameSet(spec)})


def minimum_image_delta(dx: float, box_len: float) -> float:
    if box_len > 0.0:
        dx -= round(dx / box_len) * box_len
    return dx


def coulomb_energy(
    positions: Sequence[Sequence[float]],
    charges: Sequence[float],
    group_a: Sequence[int],
    group_b: Sequence[int],
    ke: float,
    epsilon_r: float,
    box_lengths: Tuple[float, float, float] | None = None,
    use_minimum_image: bool = False,
) -> float:
    """Direct cross-sum: E = Σ_{i∈A} Σ_{j∈B} ke * qi*qj / (εr * rij)."""
    e_tot = 0.0
    Lx = Ly = Lz = 0.0
    if use_minimum_image and box_lengths is not None:
        Lx, Ly, Lz = box_lengths

    for i in group_a:
        xi, yi, zi = positions[i]
        qi = charges[i]
        for j in group_b:
            if i == j:
                continue
            xj, yj, zj = positions[j]
            qj = charges[j]

            dx = xi - xj
            dy = yi - yj
            dz = zi - zj

            if use_minimum_image and box_lengths is not None:
                dx = minimum_image_delta(dx, Lx)
                dy = minimum_image_delta(dy, Ly)
                dz = minimum_image_delta(dz, Lz)

            r2 = dx * dx + dy * dy + dz * dz
            if r2 == 0.0:
                continue
            e_tot += ke * qi * qj / (epsilon_r * math.sqrt(r2))
    return e_tot


def atoms_from_molecules(frame: chfl.Frame, mol_ids: Sequence[int]) -> List[int]:
    """Collect atom indices for the given 1-based molecule IDs via Chemfiles (resid == id)."""
    indices = set()
    for mid in mol_ids:
        sel = chfl.Selection(f"resid == {mid}")
        matches = sel.evaluate(frame)  # list[int]
        indices.update(matches)
    return sorted(indices)


# --------------------------- TOML I/O ---------------------------

def load_selection_toml(path: str) -> Dict[str, Any]:
    """
    Read selection/options from TOML and infer mode.
    Returns dict with keys: mode ('atoms'|'molecules'), a_str, b_str, and optional units/epsilon/minimum_image.
    """
    if tomllib is None:
        raise SystemExit("Reading TOML requires Python 3.11+ or installing 'tomli' (pip install tomli).")
    with open(path, "rb") as f:
        data = tomllib.load(f)
    sel = data.get("selection", {})
    # Extract possible keys
    group_a = str(sel.get("group_a", "")).strip()
    group_b = str(sel.get("group_b", "")).strip()
    mol_a   = str(sel.get("mol_a",   "")).strip()
    mol_b   = str(sel.get("mol_b",   "")).strip()

    has_atoms = bool(group_a and group_b)
    has_mols  = bool(mol_a and mol_b)
    if has_atoms and has_mols:
        raise SystemExit("TOML error: specify either group_a/group_b (atoms) OR mol_a/mol_b (molecules), not both.")
    if not (has_atoms or has_mols):
        raise SystemExit("TOML error: missing selection. Provide group_a/group_b or mol_a/mol_b in [selection].")

    out: Dict[str, Any] = {}
    if has_atoms:
        out["mode"] = "atoms"
        out["a_str"] = group_a
        out["b_str"] = group_b
    else:
        out["mode"] = "molecules"
        out["a_str"] = mol_a
        out["b_str"] = mol_b

    # Optional options
    if "units" in sel:
        out["units"] = str(sel["units"]).strip().lower()
    if "epsilon" in sel:
        out["epsilon"] = float(sel["epsilon"])
    if "minimum_image" in sel:
        out["minimum_image"] = bool(sel["minimum_image"])
    return out


def write_selection_toml(path: str, mode: str, a: str, b: str, units: str, epsilon: float, mic: bool) -> None:
    """Write TOML without 'mode'; we infer by which keys we emit."""
    lines = ["[selection]"]
    if mode == "atoms":
        lines.append(f'group_a = "{a}"')
        lines.append(f'group_b = "{b}"')
    else:
        lines.append(f'mol_a = "{a}"')
        lines.append(f'mol_b = "{b}"')
    lines.append(f'units = "{units}"')
    lines.append(f"epsilon = {epsilon}")
    lines.append(f"minimum_image = {'true' if mic else 'false'}")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


# --------------------------- main CLI ---------------------------

def main():
    parser = argparse.ArgumentParser(
        prog="xie",
        description="Cross-group Coulomb interaction from a LAMMPS data file (Chemfiles)",
    )
    parser.add_argument("input", help="Path to LAMMPS data file")

    # CLI selections (mutually exclusive)
    parser.add_argument("-A", "--group-a", help='Atoms in group A (1-based ranges/lists), e.g. "1-24,30"')
    parser.add_argument("-B", "--group-b", help='Atoms in group B (1-based ranges/lists), e.g. "25-48"')
    parser.add_argument("-M", "--mol-a",   help='Molecule IDs for group A (1-based ranges/lists), e.g. "1-3"')
    parser.add_argument("-N", "--mol-b",   help='Molecule IDs for group B (1-based ranges/lists), e.g. "4,6"')

    # TOML read/write
    parser.add_argument("-t", "--toml", help="Read selection (and optional options) from TOML file")
    parser.add_argument("-w", "--write-toml", help="Write TOML file from the CLI selection provided")

    # Options
    parser.add_argument("-u", "--units", choices=["si", "real", "metal"], default="si",
                        help="Energy units: si=kJ/mol (default), real=kcal/mol, metal=eV")
    parser.add_argument("-e", "--epsilon", type=float, default=1.0, help="Relative dielectric ε_r (default 1.0)")
    parser.add_argument("-m", "--minimum-image", action="store_true",
                        help="Apply orthorhombic minimum-image if box present")
    parser.add_argument("-V", "--version", action="version", version=f"xie {__version__}")

    args = parser.parse_args()

    # Coulomb constants with r in Å and q in e
    KE = {"si": 1389.354576, "real": 332.06371, "metal": 14.399645}
    UNITS = {"si": "kJ/mol", "real": "kcal/mol", "metal": "eV"}
    ke = KE[args.units]

    # ---------- Resolve selection source ----------
    if args.toml:
        sel = load_selection_toml(args.toml)
        selection_mode = sel["mode"]
        sel_a_str = sel["a_str"]
        sel_b_str = sel["b_str"]
        if "epsilon" in sel and args.epsilon == 1.0:
            args.epsilon = float(sel["epsilon"])
        if "minimum_image" in sel and not args.minimum_image:
            args.minimum_image = bool(sel["minimum_image"])
        if "units" in sel and args.units == "si":
            u = sel["units"].lower()
            if u in KE:
                args.units = u
                ke = KE[u]
    else:
        use_atoms = args.group_a is not None and args.group_b is not None
        use_mols  = args.mol_a   is not None and args.mol_b   is not None
        if not (use_atoms ^ use_mols):
            raise SystemExit(
                "Specify EITHER (-A/--group-a AND -B/--group-b) OR (-M/--mol-a AND -N/--mol-b), "
                "or provide -t/--toml."
            )
        selection_mode = "atoms" if use_atoms else "molecules"
        sel_a_str = args.group_a if use_atoms else args.mol_a
        sel_b_str = args.group_b if use_atoms else args.mol_b

        if args.write_toml:
            write_selection_toml(
                args.write_toml, selection_mode, sel_a_str, sel_b_str,
                args.units, args.epsilon, args.minimum_image
            )

    # ---------- Load frame & compute ----------
    with chfl.Trajectory(args.input, "r", "LAMMPS Data") as traj:
        frame = traj.read()
        positions = frame.positions  # Å
        charges = [float(frame.atom(i).charge) for i in range(len(frame))]

        if selection_mode == "atoms":
            group_a = parse_index_list(sel_a_str)
            group_b = parse_index_list(sel_b_str)
        else:
            mol_a = parse_molid_list(sel_a_str)
            mol_b = parse_molid_list(sel_b_str)
            group_a = atoms_from_molecules(frame, mol_a)
            group_b = atoms_from_molecules(frame, mol_b)
            if not group_a or not group_b:
                raise SystemExit(
                    "No atoms found for one of the molecule selections. "
                    "Ensure the data file includes molecule IDs (e.g., atom_style full/charge with 'mol' column)."
                )

        # Print per-atom xyz and q
        for i in range(len(frame)):
            x, y, z = positions[i]
            q = charges[i]
            print(f"{i+1:6d}  x={x:.6f}  y={y:.6f}  z={z:.6f}  q={q:.6f}")

        # Box lengths for minimum-image (orthorhombic)
        box_lengths = None
        if args.minimum_image:
            try:
                Lx, Ly, Lz = frame.cell.lengths()
                if all(L > 0.0 for L in (Lx, Ly, Lz)):
                    box_lengths = (float(Lx), float(Ly), float(Lz))
            except Exception:
                pass

        energy = coulomb_energy(
            positions=positions,
            charges=charges,
            group_a=group_a,
            group_b=group_b,
            ke=ke,
            epsilon_r=args.epsilon,
            box_lengths=box_lengths,
            use_minimum_image=bool(box_lengths and args.minimum_image),
        )

        print("\n--- Electrostatic interaction energy ---")
        print(f"Group A: {len(group_a)} atoms  |  Group B: {len(group_b)} atoms")
        mode = "molecules" if selection_mode == "molecules" else "atom indices"
        print(
            f"E_elec(A,B) = {energy:.6f} {UNITS[args.units]}  "
            f"(epsilon_r={args.epsilon}, MIC={'on' if box_lengths and args.minimum_image else 'off'}, mode={mode})"
        )


if __name__ == "__main__":
    main()

