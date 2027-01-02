"""Benchmarks for MDAnalysis.lib.distances."""

import MDAnalysis as mda
import numpy as np

try:
    from MDAnalysis.lib import distances
except ImportError:
    pass


# Ideal backbone geometry in Å and degrees from
# R. A. Engh and R. Huber. Accurate bond and angle parameters for X-ray
# protein structure refinement. Acta Crystallographica Section A 47 (1991),
# 392--400, doi:10.1107/S0108767391001071
BOND_N_CA = 1.458
BOND_CA_C = 1.525
BOND_C_N = 1.329
ANGLE_CA_C_N = 116.2
ANGLE_C_N_CA = 121.7
ANGLE_N_CA_C = 111.2
PHI = -57.0
PSI = -47.0
OMEGA = 180.0


def _place(a, b, c, bond, angle, dihedral):
    """Place a fourth atom from three atoms and internal coordinates."""
    angle = np.deg2rad(angle)
    dihedral = np.deg2rad(dihedral)
    bc = c - b
    bc = bc / np.linalg.norm(bc)
    normal = np.cross(b - a, bc)
    normal = normal / np.linalg.norm(normal)
    frame = np.array([bc, np.cross(normal, bc), normal]).T
    local = np.array(
        [
            -bond * np.cos(angle),
            bond * np.sin(angle) * np.cos(dihedral),
            bond * np.sin(angle) * np.sin(dihedral),
        ]
    )
    return c + frame @ local


def backbone(n_residues, rng):
    """Return N, CA, C coordinates of an ideal alpha helix.

    The chain is built from the ideal bond lengths and angles above with
    phi = -57°, psi = -47° and omega = 180°, and a 0.1 Å random
    displacement per atom so that it is not perfectly periodic.  It is
    ideal geometry, not a structure from a simulation.
    """
    atoms = [
        np.zeros(3),
        np.array([BOND_N_CA, 0.0, 0.0]),
        np.zeros(3),
    ]
    atoms[2] = _place(
        np.array([0.0, -1.0, 0.0]),
        atoms[0],
        atoms[1],
        BOND_CA_C,
        ANGLE_N_CA_C,
        PHI,
    )
    for _ in range(1, n_residues):
        n_prev, ca_prev, c_prev = atoms[-3], atoms[-2], atoms[-1]
        n_next = _place(n_prev, ca_prev, c_prev, BOND_C_N, ANGLE_CA_C_N, PSI)
        ca_next = _place(
            ca_prev, c_prev, n_next, BOND_N_CA, ANGLE_C_N_CA, OMEGA
        )
        c_next = _place(c_prev, n_next, ca_next, BOND_CA_C, ANGLE_N_CA_C, PHI)
        atoms.extend([n_next, ca_next, c_next])
    coordinates = np.array(atoms, dtype=np.float32)
    return coordinates + rng.normal(scale=0.1, size=coordinates.shape)


def dihedral_coordinates(coordinates, kind):
    """Return the A, B, C, D arrays of one backbone dihedral."""
    n = coordinates[0::3]
    ca = coordinates[1::3]
    c = coordinates[2::3]
    if kind == "phi":
        return c[:-1], n[1:], ca[1:], c[1:]
    if kind == "psi":
        return n[:-1], ca[:-1], c[:-1], n[1:]
    return ca[:-1], c[:-1], n[1:], ca[1:]


class CalcDihedralsBench(object):
    """Benchmarks for MDAnalysis.lib.distances.calc_dihedrals.

    All three backbone dihedrals are benchmarked, with and without a unit
    cell, so that the periodic treatment is visible.  Backends that are
    not available in the build under test are skipped.
    """

    unit = "ms"
    params = (
        ["serial", "OpenMP", "distopia"],
        ["phi", "psi", "omega"],
        ["no_unit_cell", "orthorhombic", "triclinic"],
        [False, True],
    )
    param_names = ["backend", "dihedral", "unit_cell", "pbc"]

    #: Number of residues: 1000 is about 150 nm of chain.
    n_residues = 1000
    #: Cell edge in Å, short enough that the chain crosses the boundary.
    cell_edge = 100.0

    def setup(self, backend, dihedral, unit_cell, pbc):
        if backend == "OpenMP" and not getattr(
            distances, "USED_OPENMP", False
        ):
            raise NotImplementedError(
                "MDAnalysis was built without OpenMP support"
            )
        if backend == "distopia" and not getattr(
            distances, "HAS_DISTOPIA", False
        ):
            raise NotImplementedError("distopia is not installed")
        if unit_cell == "no_unit_cell" and pbc:
            raise NotImplementedError("no unit cell to apply boundaries to")

        rng = np.random.default_rng(17809)
        coordinates = backbone(self.n_residues, rng)
        universe = mda.Universe.empty(len(coordinates), trajectory=True)
        universe.atoms.positions = coordinates
        if unit_cell != "no_unit_cell":
            if unit_cell == "orthorhombic":
                angles = (90.0, 90.0, 90.0)
            else:
                # Rhombic dodecahedron.
                angles = (60.0, 60.0, 60.0)
            universe.atoms.rotateby(31.0, [1.0, 0.0, 0.0])
            universe.atoms.rotateby(17.0, [0.0, 1.0, 0.0])
            universe.atoms.translate(
                np.full(3, self.cell_edge / 2 + 3.0, dtype=np.float32)
            )
            universe.dimensions = np.array(
                [self.cell_edge, self.cell_edge, self.cell_edge, *angles],
                dtype=np.float32,
            )
            universe.atoms.wrap(inplace=True)

        a, b, c, d = dihedral_coordinates(universe.atoms.positions, dihedral)
        self.coords = (a, b, c, d)
        self.box = universe.dimensions if pbc else None

    def time_calc_dihedrals(self, backend, dihedral, unit_cell, pbc):
        """Benchmark calc_dihedrals() for one backbone dihedral."""
        a, b, c, d = self.coords
        distances.calc_dihedrals(a, b, c, d, box=self.box, backend=backend)
