"""
Benchmarks for MDAnalysis.lib.distances

Low-level functions are benchmarked here so that the analysis benchmarks
in ``benchmarks/analysis/`` stay focused on the analysis classes that call
them; this mirrors the layout of the library itself.

The dihedral benchmark uses a continuous alpha helix, built with a small
random displacement per atom, and wraps the coordinates into an
orthorhombic and a triclinic unit cell.  Running it with and without a
``box`` shows the cost of the periodic boundary treatment, which is what
``calc_dihedrals()`` pays on top of the plain geometry.
"""

import MDAnalysis as mda
import numpy as np

try:
    from MDAnalysis.lib import distances
except ImportError:
    pass


def helix_coordinates(n_residues, rng, rise=1.5, radius=2.3, twist=100.0):
    """Return the coordinates of an ideal alpha helix.

    Parameters
    ----------
    n_residues : int
        Number of residues; one atom is placed per residue.
    rng : numpy.random.Generator
        Source of the small random displacements that make the helix
        continuous rather than perfectly regular.
    rise : float
        Distance along the helix axis between consecutive residues (1.5 Å
        for an alpha helix).
    radius : float
        Distance of each atom from the helix axis (2.3 Å for an alpha
        helix).
    twist : float
        Rotation about the helix axis between consecutive residues (100°
        for an alpha helix, i.e. 3.6 residues per turn).

    Returns
    -------
    numpy.ndarray
        ``(n_residues, 3)`` array of coordinates.
    """
    index = np.arange(n_residues, dtype=np.float32)
    angle = np.deg2rad(twist) * index
    coordinates = np.empty((n_residues, 3), dtype=np.float32)
    coordinates[:, 0] = radius * np.cos(angle)
    coordinates[:, 1] = radius * np.sin(angle)
    coordinates[:, 2] = rise * index
    coordinates += rng.normal(scale=0.1, size=coordinates.shape)
    return coordinates


def helix_universe(n_residues, rng, box=None, rotation=None):
    """Return a Universe holding a single alpha helix.

    When ``box`` is given the coordinates are rotated away from the
    symmetry axes of the cell, shifted off the cell centre, and wrapped
    into the unit cell with :meth:`AtomGroup.wrap`.
    """
    coordinates = helix_coordinates(n_residues, rng)
    universe = mda.Universe.empty(n_residues, trajectory=True)
    universe.atoms.positions = coordinates
    if box is not None:
        if rotation is not None:
            universe.atoms.positions = coordinates @ rotation.T
        # Put the centre of the helix slightly off the centre of the cell.
        universe.atoms.translate(
            np.asarray(box[:3], dtype=np.float32) / 2 + 3.0
        )
        universe.dimensions = box
        universe.atoms.wrap(inplace=True)
    return universe


def rotation_matrix():
    """Return a rotation that is not aligned with the cell axes."""
    theta = np.deg2rad(31.0)
    phi = np.deg2rad(17.0)
    about_x = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, np.cos(theta), -np.sin(theta)],
            [0.0, np.sin(theta), np.cos(theta)],
        ]
    )
    about_y = np.array(
        [
            [np.cos(phi), 0.0, np.sin(phi)],
            [0.0, 1.0, 0.0],
            [-np.sin(phi), 0.0, np.cos(phi)],
        ]
    )
    return about_y @ about_x


class CalcDihedralsBench(object):
    """Benchmarks for MDAnalysis.lib.distances.calc_dihedrals

    The analysis classes in ``benchmarks/analysis/dihedrals.py`` call
    ``calc_dihedrals()`` with the default backend, so this benchmarks the
    function itself and lets the available backends be compared.  Backends
    that are not available in the build under test are skipped.
    """

    unit = "ms"
    params = (
        ["serial", "OpenMP", "distopia"],
        ["no_unit_cell", "orthorhombic", "triclinic"],
        [1000, 10000],
        [False, True],
    )
    param_names = ["backend", "unit_cell", "n_residues", "pbc"]

    #: Edge length of the cells the helix is wrapped into, in Å.  It is
    #: much shorter than the helix, so the chain crosses the cell boundary
    #: many times and the periodic treatment is actually exercised.
    cell_edge = 100.0

    def setup(self, backend, unit_cell, n_residues, pbc):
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
            raise NotImplementedError(
                "there is no unit cell to apply periodic boundaries to"
            )

        rng = np.random.default_rng(17809)
        if unit_cell == "no_unit_cell":
            universe = helix_universe(n_residues, rng)
        else:
            if unit_cell == "orthorhombic":
                box = np.array(
                    [
                        self.cell_edge,
                        self.cell_edge,
                        self.cell_edge,
                        90.0,
                        90.0,
                        90.0,
                    ],
                    dtype=np.float32,
                )
            else:
                # Rhombic dodecahedron: all angles 60°.
                box = np.array(
                    [
                        self.cell_edge,
                        self.cell_edge,
                        self.cell_edge,
                        60.0,
                        60.0,
                        60.0,
                    ],
                    dtype=np.float32,
                )
            universe = helix_universe(
                n_residues, rng, box=box, rotation=rotation_matrix()
            )

        positions = universe.atoms.positions
        self.coords_a = positions[:-3]
        self.coords_b = positions[1:-2]
        self.coords_c = positions[2:-1]
        self.coords_d = positions[3:]
        self.box = universe.dimensions if pbc else None

    def time_calc_dihedrals(self, backend, unit_cell, n_residues, pbc):
        """Benchmark calc_dihedrals() for one backend and unit cell."""
        distances.calc_dihedrals(
            self.coords_a,
            self.coords_b,
            self.coords_c,
            self.coords_d,
            box=self.box,
            backend=backend,
        )
