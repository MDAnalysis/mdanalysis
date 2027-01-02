"""
Benchmarks for MDAnalysis.analysis.dihedrals

The dihedral analysis tools are run over a trajectory so that the
timings cover the per-frame cost of the analysis, which is what
users of Ramachandran, Janin and Dihedral pay.

calc_dihedrals() takes a ``backend`` argument ("serial", "OpenMP" or
"distopia"), but Ramachandran, Janin and Dihedral call it without one, so
the analysis classes only ever run the default serial backend.
"""

import MDAnalysis as mda

try:
    from MDAnalysisTests.datafiles import PSF, DCD
except ImportError:
    pass

try:
    from MDAnalysis.analysis import dihedrals
except ImportError:
    pass


class RamachandranBench(object):
    """Benchmarks for MDAnalysis.analysis.dihedrals.Ramachandran"""

    unit = "ms"
    params = [10, 98]
    param_names = ["n_frames"]

    def setup(self, n_frames):
        self.u = mda.Universe(PSF, DCD)
        self.rama = dihedrals.Ramachandran(self.u, check_protein=True)

    def time_ramachandran_run(self, n_frames):
        """Benchmark Ramachandran.run() over n_frames of a trajectory."""
        self.rama.run(stop=n_frames)


class JaninBench(object):
    """Benchmarks for MDAnalysis.analysis.dihedrals.Janin"""

    unit = "ms"
    params = [10, 98]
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
    params = ([100, 200, 400], [10, 98])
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
