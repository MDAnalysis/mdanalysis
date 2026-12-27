"""
Benchmarks for MDAnalysis.analysis.dihedrals

The dihedral analysis tools are run over a trajectory so that the
timings cover the per-frame cost of the analysis, which is what
users of Ramachandran, Janin and Dihedral pay.
"""

import MDAnalysis as mda
import numpy as np

try:
    from MDAnalysisTests.datafiles import PSF, DCD
except ImportError:
    pass

try:
    from MDAnalysis.analysis import dihedrals
except ImportError:
    pass

try:
    from MDAnalysis.lib import distances as mda_distances
except ImportError:
    pass


class RamachandranBench(object):
    """Benchmarks for MDAnalysis.analysis.dihedrals.Ramachandran"""

    unit = "ms"
    params = ([10, 50, 98], [True, False])
    param_names = ["n_frames", "check_protein"]

    def setup(self, n_frames, check_protein):
        self.u = mda.Universe(PSF, DCD)
        self.rama = dihedrals.Ramachandran(self.u, check_protein=check_protein)

    def time_ramachandran_run(self, n_frames, check_protein):
        """Benchmark Ramachandran.run() over n_frames of a trajectory."""
        self.rama.run(stop=n_frames)


class JaninBench(object):
    """Benchmarks for MDAnalysis.analysis.dihedrals.Janin"""

    unit = "ms"
    params = [10, 50, 98]
    param_names = ["n_frames"]

    def setup(self, n_frames):
        self.u = mda.Universe(PSF, DCD)
        self.janin = dihedrals.Janin(self.u)

    def time_janin_run(self, n_frames):
        """Benchmark Janin.run() over n_frames of a trajectory."""
        self.janin.run(stop=n_frames)


class DihedralBench(object):
    """Benchmarks for MDAnalysis.analysis.dihedrals.Dihedral"""

    unit = "ms"
    params = ([100, 200, 400], [10, 50])
    param_names = ["n_dihedrals", "n_frames"]

    def setup(self, n_dihedrals, n_frames):
        self.u = mda.Universe(PSF, DCD)
        atomgroups = []
        for residue in self.u.residues:
            for selection in (
                residue.phi_selection(),
                residue.psi_selection(),
            ):
                if selection is not None:
                    atomgroups.append(selection)
        self.dihedral = dihedrals.Dihedral(atomgroups[:n_dihedrals])

    def time_dihedral_run(self, n_dihedrals, n_frames):
        """Benchmark Dihedral.run() over n_frames of a trajectory."""
        self.dihedral.run(stop=n_frames)


class CalcDihedralsBench(object):
    """Benchmarks for MDAnalysis.lib.distances.calc_dihedrals

    The analysis classes above call calc_dihedrals() with the default
    backend, so this benchmarks the function itself and lets the
    available backends be compared. Backends that are not available in
    the build under test are skipped.
    """

    unit = "ms"
    params = (["serial", "OpenMP", "distopia"], [1000, 10000, 100000])
    param_names = ["backend", "n_dihedrals"]

    def setup(self, backend, n_dihedrals):
        if backend == "OpenMP" and not getattr(
            mda_distances, "USED_OPENMP", False
        ):
            raise NotImplementedError(
                "MDAnalysis was built without OpenMP support"
            )
        if backend == "distopia" and not getattr(
            mda_distances, "HAS_DISTOPIA", False
        ):
            raise NotImplementedError("distopia is not installed")

        np.random.seed(17809)
        shape = (n_dihedrals, 3)
        self.coords_a = np.random.random_sample(shape).astype(np.float32)
        self.coords_b = np.random.random_sample(shape).astype(np.float32)
        self.coords_c = np.random.random_sample(shape).astype(np.float32)
        self.coords_d = np.random.random_sample(shape).astype(np.float32)

    def time_calc_dihedrals(self, backend, n_dihedrals):
        """Benchmark calc_dihedrals() for one backend."""
        mda_distances.calc_dihedrals(
            self.coords_a,
            self.coords_b,
            self.coords_c,
            self.coords_d,
            backend=backend,
        )
