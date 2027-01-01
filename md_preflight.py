"""
md_preflight.py - Preflight validator for OpenMM & MDAnalysis simulation inputs.

Checks PDB/topology files for:
1. Atomic clashes (d < 0.8 A) that cause OpenMM CUDA/OpenCL NaN crashes.
2. Missing or degenerate Periodic Boundary Box (CRYST1) dimensions.
3. Radius of gyration (Rg) and center of geometry.
"""

import math
from typing import Dict, List, Tuple


class Atom:
    __slots__ = ("serial", "name", "res_name", "chain", "res_seq", "x", "y", "z", "element")

    def __init__(self, serial: int, name: str, res_name: str, chain: str, res_seq: int, x: float, y: float, z: float, element: str):
        self.serial = serial
        self.name = name
        self.res_name = res_name
        self.chain = chain
        self.res_seq = res_seq
        self.x = x
        self.y = y
        self.z = z
        self.element = element


def parse_pdb(lines: List[str]) -> Tuple[List[Atom], Dict[str, float]]:
    atoms: List[Atom] = []
    box = {"a": 0.0, "b": 0.0, "c": 0.0, "alpha": 90.0, "beta": 90.0, "gamma": 90.0}

    for line in lines:
        if line.startswith("CRYST1"):
            try:
                box["a"] = float(line[6:15].strip())
                box["b"] = float(line[15:24].strip())
                box["c"] = float(line[24:33].strip())
                box["alpha"] = float(line[33:40].strip())
                box["beta"] = float(line[40:47].strip())
                box["gamma"] = float(line[47:54].strip())
            except ValueError:
                pass
        elif line.startswith(("ATOM  ", "HETATM")):
            try:
                serial = int(line[6:11].strip())
                name = line[12:16].strip()
                res_name = line[17:20].strip()
                chain = line[21:22].strip()
                res_seq = int(line[22:26].strip())
                x = float(line[30:38].strip())
                y = float(line[38:46].strip())
                z = float(line[46:54].strip())
                element = line[76:78].strip() if len(line) >= 78 else name[0]
                atoms.append(Atom(serial, name, res_name, chain, res_seq, x, y, z, element))
            except (ValueError, IndexError):
                continue

    return atoms, box


def detect_clashes(atoms: List[Atom], min_distance: float = 0.8) -> List[Tuple[Atom, Atom, float]]:
    """Detects pairs of atoms closer than min_distance Angstroms (spatial binning for speed)."""
    clashes = []
    cell_size = min_distance
    grid: Dict[Tuple[int, int, int], List[Atom]] = {}

    for atom in atoms:
        idx = (int(atom.x // cell_size), int(atom.y // cell_size), int(atom.z // cell_size))
        grid.setdefault(idx, []).append(atom)

    # Check neighboring grid cells
    for (gx, gy, gz), cell_atoms in grid.items():
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    neighbor_key = (gx + dx, gy + dy, gz + dz)
                    if neighbor_key not in grid:
                        continue
                    neighbor_atoms = grid[neighbor_key]
                    for a1 in cell_atoms:
                        for a2 in neighbor_atoms:
                            if a1.serial >= a2.serial:
                                continue
                            dist_sq = (a1.x - a2.x) ** 2 + (a1.y - a2.y) ** 2 + (a1.z - a2.z) ** 2
                            if dist_sq < min_distance ** 2:
                                clashes.append((a1, a2, math.sqrt(dist_sq)))
    return clashes


def radius_of_gyration(atoms: List[Atom]) -> float:
    if not atoms:
        return 0.0
    n = len(atoms)
    cx = sum(a.x for a in atoms) / n
    cy = sum(a.y for a in atoms) / n
    cz = sum(a.z for a in atoms) / n
    rg_sq = sum((a.x - cx) ** 2 + (a.y - cy) ** 2 + (a.z - cz) ** 2 for a in atoms) / n
    return math.sqrt(rg_sq)


def validate_structure(pdb_lines: List[str]) -> Dict[str, object]:
    atoms, box = parse_pdb(pdb_lines)
    if not atoms:
        return {"valid": False, "error": "No valid ATOM or HETATM records found"}

    clashes = detect_clashes(atoms, min_distance=0.8)
    rg = radius_of_gyration(atoms)
    has_pbc = box["a"] > 0 and box["b"] > 0 and box["c"] > 0

    return {
        "valid": len(clashes) == 0,
        "atom_count": len(atoms),
        "clash_count": len(clashes),
        "clashes": [(f"{c[0].name}#{c[0].serial}", f"{c[1].name}#{c[1].serial}", round(c[2], 3)) for c in clashes[:5]],
        "radius_of_gyration_angstrom": round(rg, 3),
        "pbc_box": box if has_pbc else None,
        "has_pbc": has_pbc
    }
