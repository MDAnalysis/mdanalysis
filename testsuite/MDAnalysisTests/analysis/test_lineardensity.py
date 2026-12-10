# -*- Mode: python; tab-width: 4; indent-tabs-mode:nil; coding:utf-8 -*-
# vim: tabstop=4 expandtab shiftwidth=4 softtabstop=4 fileencoding=utf-8
#
# MDAnalysis --- https://www.mdanalysis.org
# Copyright (c) 2006-2017 The MDAnalysis Development Team and contributors
# (see the file AUTHORS for the full list of names)
#
# Released under the Lesser GNU Public Licence, v2.1 or any higher version
#
# Please cite your use of MDAnalysis in published work:
#
# R. J. Gowers, M. Linke, J. Barnoud, T. J. E. Reddy, M. N. Melo, S. L. Seyler,
# D. L. Dotson, J. Domanski, S. Buchoux, I. M. Kenney, and O. Beckstein.
# MDAnalysis: A Python package for the rapid analysis of molecular dynamics
# simulations. In S. Benthall and S. Rostrup editors, Proceedings of the 15th
# Python in Science Conference, pages 102-109, Austin, TX, 2016. SciPy.
# doi: 10.25080/majora-629e541a-00e
#
# N. Michaud-Agrawal, E. J. Denning, T. B. Woolf, and O. Beckstein.
# MDAnalysis: A Toolkit for the Analysis of Molecular Dynamics Simulations.
# J. Comput. Chem. 32 (2011), 2319--2327, doi:10.1002/jcc.21787
#
import MDAnalysis as mda
import numpy as np
import pytest
import warnings

from MDAnalysisTests.datafiles import waterPSF, waterDCD
from MDAnalysis.analysis.lineardensity import LinearDensity
from MDAnalysis.coordinates.memory import MemoryReader
from MDAnalysis.units import constants
from numpy.testing import assert_allclose
from MDAnalysis.core._get_readers import get_reader_for
from MDAnalysisTests.util import no_deprecated_call


def test_invalid_grouping(client_LinearDensity):
    """Invalid groupings raise AttributeError"""
    universe = mda.Universe(waterPSF, waterDCD)
    sel_string = "all"
    selection = universe.select_atoms(sel_string)
    with pytest.raises(AttributeError):
        # centroid is attribute of AtomGroup, but not valid here
        ld = LinearDensity(selection, grouping="centroid", binsize=5)
        ld.run(**client_LinearDensity)


# test data for grouping='atoms'
expected_masses_atoms = np.array(
    [
        15.9994,
        1.008,
        1.008,
        15.9994,
        1.008,
        1.008,
        15.9994,
        1.008,
        1.008,
        15.9994,
        1.008,
        1.008,
        15.9994,
        1.008,
        1.008,
    ]
)
expected_charges_atoms = np.array(
    [
        -0.834,
        0.417,
        0.417,
        -0.834,
        0.417,
        0.417,
        -0.834,
        0.417,
        0.417,
        -0.834,
        0.417,
        0.417,
        -0.834,
        0.417,
        0.417,
    ]
)
expected_xmass_atoms = np.array(
    [0.0, 0.0, 0.0, 0.00723323, 0.00473288, 0.0, 0.0, 0.0, 0.0, 0.0]
)
expected_xcharge_atoms = np.array(
    [0.0, 0.0, 0.0, 2.21582311e-05, -2.21582311e-05, 0.0, 0.0, 0.0, 0.0, 0.0]
)

# test data for grouping='residues'
expected_masses_residues = np.array(
    [18.0154, 18.0154, 18.0154, 18.0154, 18.0154]
)
expected_charges_residues = np.array([0, 0, 0, 0, 0])
expected_xmass_residues = np.array(
    [0.0, 0.0, 0.0, 0.00717967, 0.00478644, 0.0, 0.0, 0.0, 0.0, 0.0]
)
expected_xcharge_residues = np.array(
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
)

# test data for grouping='segments'
expected_masses_segments = np.array([90.0770])
expected_charges_segments = np.array([0])
expected_xmass_segments = np.array(
    [0.0, 0.0, 0.0, 0.01196611, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
)
expected_xcharge_segments = np.array(
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
)

# test data for grouping='fragments'
expected_masses_fragments = np.array(
    [18.0154, 18.0154, 18.0154, 18.0154, 18.0154]
)
expected_charges_fragments = np.array([0, 0, 0, 0, 0])
expected_xmass_fragments = np.array(
    [0.0, 0.0, 0.0, 0.00717967, 0.00478644, 0.0, 0.0, 0.0, 0.0, 0.0]
)
expected_xcharge_fragments = np.array(
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
)


@pytest.mark.parametrize(
    "grouping, expected_masses, expected_charges, expected_xmass, expected_xcharge",
    [
        (
            "atoms",
            expected_masses_atoms,
            expected_charges_atoms,
            expected_xmass_atoms,
            expected_xcharge_atoms,
        ),
        (
            "residues",
            expected_masses_residues,
            expected_charges_residues,
            expected_xmass_residues,
            expected_xcharge_residues,
        ),
        (
            "segments",
            expected_masses_segments,
            expected_charges_segments,
            expected_xmass_segments,
            expected_xcharge_segments,
        ),
        (
            "fragments",
            expected_masses_fragments,
            expected_charges_fragments,
            expected_xmass_fragments,
            expected_xcharge_fragments,
        ),
    ],
)
def test_lineardensity(
    grouping,
    expected_masses,
    expected_charges,
    expected_xmass,
    expected_xcharge,
    client_LinearDensity,
):
    universe = mda.Universe(waterPSF, waterDCD)
    sel_string = "all"
    selection = universe.select_atoms(sel_string)
    ld = LinearDensity(selection, grouping, binsize=5).run(
        **client_LinearDensity
    )
    assert_allclose(ld.masses, expected_masses)
    assert_allclose(ld.charges, expected_charges)
    # rtol changed here due to floating point imprecision
    assert_allclose(ld.results.x.mass_density, expected_xmass, rtol=1e-06)
    assert_allclose(ld.results.x.charge_density, expected_xcharge)


def _density_norm(slice_volume):
    """Return LinearDensity unit conversion factor in mol^-1 cm^3."""
    return constants["N_Avogadro"] * 1e-24 * slice_volume


def _make_uncharged_universe():
    """Build a 2-frame uncharged system in a 4x4x4 A^3 cubic box.

    Two bonded dimers (residues/fragments) move between known bins:
      - Dimer 0 (atoms 0, 1; m = 2 + 2 = 4 u):
        frame 0 at (0.5, 0.5, 0.5) [bin 0],
        frame 1 at (2.5, 2.5, 2.5) [bin 2].
      - Dimer 1 (atoms 2, 3; m = 4 + 4 = 8 u):
        both frames at (1.5, 1.5, 1.5) [bin 1].
      - Single segment COM (total m = 12 u):
        frame 0 at 14/12 [bin 1], frame 1 at 22/12 [bin 1].
    """
    u = mda.Universe.empty(
        n_atoms=4,
        n_residues=2,
        n_segments=1,
        atom_resindex=np.array([0, 0, 1, 1]),
        residue_segindex=np.array([0, 0]),
    )
    u.add_TopologyAttr("masses", np.array([2.0, 2.0, 4.0, 4.0]))
    u.add_TopologyAttr("charges", np.zeros(4))
    u.add_TopologyAttr("bonds", [(0, 1), (2, 3)])

    coords = np.array(
        [
            [
                [0.5, 0.5, 0.5],
                [0.5, 0.5, 0.5],
                [1.5, 1.5, 1.5],
                [1.5, 1.5, 1.5],
            ],
            [
                [2.5, 2.5, 2.5],
                [2.5, 2.5, 2.5],
                [1.5, 1.5, 1.5],
                [1.5, 1.5, 1.5],
            ],
        ]
    )
    u.trajectory = MemoryReader(
        coords, order="fac", dimensions=np.array([4.0, 4.0, 4.0, 90, 90, 90])
    )
    return u


@pytest.mark.parametrize(
    "grouping, expected_masses, bin_mass_mean, bin_mass_std",
    [
        (
            "atoms",
            np.array([2.0, 2.0, 4.0, 4.0]),
            np.array([2.0, 8.0, 2.0, 0.0]),
            np.array([2.0, 0.0, 2.0, 0.0]),
        ),
        (
            "residues",
            np.array([4.0, 8.0]),
            np.array([2.0, 8.0, 2.0, 0.0]),
            np.array([2.0, 0.0, 2.0, 0.0]),
        ),
        (
            "fragments",
            np.array([4.0, 8.0]),
            np.array([2.0, 8.0, 2.0, 0.0]),
            np.array([2.0, 0.0, 2.0, 0.0]),
        ),
        (
            "segments",
            np.array([12.0]),
            np.array([0.0, 12.0, 0.0, 0.0]),
            np.array([0.0, 0.0, 0.0, 0.0]),
        ),
    ],
)
def test_uncharged_particles(
    grouping,
    expected_masses,
    bin_mass_mean,
    bin_mass_std,
    client_LinearDensity,
):
    """Test LinearDensity on an uncharged system against exact expectations."""
    u = _make_uncharged_universe()
    ld = LinearDensity(u.select_atoms("all"), grouping, binsize=1.0).run(
        **client_LinearDensity
    )

    slice_volume = 16.0
    norm = _density_norm(slice_volume)
    assert_allclose(ld.masses, expected_masses)
    assert_allclose(ld.charges, np.zeros_like(expected_masses))

    for axis in ("x", "y", "z"):
        res = ld.results[axis]
        assert_allclose(res.slice_volume, slice_volume)
        assert_allclose(res.hist_bin_edges, np.arange(0, 5))
        assert_allclose(res.mass_density, bin_mass_mean / norm)
        assert_allclose(res.mass_density_stddev, bin_mass_std / norm)
        assert_allclose(res.charge_density, np.zeros(4))
        assert_allclose(res.charge_density_stddev, np.zeros(4))


def _make_charged_dimer_universe():
    """Build a 2-frame charged dimer system in a 6x6x6 A^3 cubic box.

    Topology (8 atoms, 4 residues, 3 fragments, 2 segments):
      - Residue 0 / Fragment 0 (atoms 0, 1): m = [1, 3], q = [+2.0, -0.5]
        Total m = 4.0, q = +1.5. Asymmetric masses ensure COM != COG.
        Frame 0: (0.5, 0.25, 0.25) and (4.5, 0.25, 0.25) -> COM x = 3.5.
        Frame 1: (7.5, 1.5, 1.5) and (11.5, 1.5, 1.5) -> tests PBC wrapping.
      - Residue 1 / Fragment 1 (atoms 2, 3): m = [2, 2], q = [-1.0, +3.0]
        Total m = 4.0, q = +2.0.
        Both frames: (1.25, 1.5, 1.5) and (3.25, 1.5, 1.5) -> COM x = 2.25.
      - Residue 2 (atoms 4, 5): m = [1, 1], q = [-2.0, -1.0], total m=2, q=-3.
        Both frames at (2.5, 2.5, 2.5).
      - Residue 3 (atoms 6, 7): m = [1, 1], q = [+0.5, +0.5], total m=2, q=+1.
        Frame 0 at (4.5, 4.5, 4.5); Frame 1 at (5.75, 5.75, 5.75).
      - Bonds (0,1), (2,3), (4,5), (5,6), (6,7) join residues 2 & 3 into
        Fragment 2 (m = 4.0, q = -2.0).
      - Segment 0 = residues 0, 1 (m = 8.0, q = +3.5).
      - Segment 1 = residues 2, 3 (m = 4.0, q = -2.0).
    """
    u = mda.Universe.empty(
        n_atoms=8,
        n_residues=4,
        n_segments=2,
        atom_resindex=np.array([0, 0, 1, 1, 2, 2, 3, 3]),
        residue_segindex=np.array([0, 0, 1, 1]),
    )
    u.add_TopologyAttr(
        "masses", np.array([1.0, 3.0, 2.0, 2.0, 1.0, 1.0, 1.0, 1.0])
    )
    u.add_TopologyAttr(
        "charges", np.array([2.0, -0.5, -1.0, 3.0, -2.0, -1.0, 0.5, 0.5])
    )
    u.add_TopologyAttr("bonds", [(0, 1), (2, 3), (4, 5), (5, 6), (6, 7)])

    coords = np.array(
        [
            [
                [0.5, 0.25, 0.25],
                [4.5, 0.25, 0.25],
                [1.25, 1.5, 1.5],
                [3.25, 1.5, 1.5],
                [2.5, 2.5, 2.5],
                [2.5, 2.5, 2.5],
                [4.5, 4.5, 4.5],
                [4.5, 4.5, 4.5],
            ],
            [
                [7.5, 1.5, 1.5],
                [11.5, 1.5, 1.5],
                [1.25, 1.5, 1.5],
                [3.25, 1.5, 1.5],
                [2.5, 2.5, 2.5],
                [2.5, 2.5, 2.5],
                [5.75, 5.75, 5.75],
                [5.75, 5.75, 5.75],
            ],
        ]
    )
    u.trajectory = MemoryReader(
        coords, order="fac", dimensions=np.array([6.0, 6.0, 6.0, 90, 90, 90])
    )
    return u


@pytest.mark.parametrize(
    "grouping, exp_masses, exp_charges, "
    "xm_mean, xm_std, xq_mean, xq_std, "
    "ym_mean, ym_std, yq_mean, yq_std",
    [
        (
            "atoms",
            np.array([1.0, 3.0, 2.0, 2.0, 1.0, 1.0, 1.0, 1.0]),
            np.array([2.0, -0.5, -1.0, 3.0, -2.0, -1.0, 0.5, 0.5]),
            np.array([0.5, 2.5, 2.0, 2.0, 2.5, 2.5]),
            np.array([0.5, 0.5, 0.0, 0.0, 2.5, 2.5]),
            np.array([1.0, 0.0, -3.0, 3.0, 0.25, 0.25]),
            np.array([1.0, 1.0, 0.0, 0.0, 0.25, 0.25]),
            np.array([2.0, 6.0, 2.0, 0.0, 1.0, 1.0]),
            np.array([2.0, 2.0, 0.0, 0.0, 1.0, 1.0]),
            np.array([0.75, 2.75, -3.0, 0.0, 0.5, 0.5]),
            np.array([0.75, 0.75, 0.0, 0.0, 0.5, 0.5]),
        ),
        (
            "residues",
            np.array([4.0, 4.0, 2.0, 2.0]),
            np.array([1.5, 2.0, -3.0, 1.0]),
            np.array([0.0, 0.0, 6.0, 2.0, 3.0, 1.0]),
            np.array([0.0, 0.0, 0.0, 2.0, 1.0, 1.0]),
            np.array([0.0, 0.0, -1.0, 0.75, 1.25, 0.5]),
            np.array([0.0, 0.0, 0.0, 0.75, 0.25, 0.5]),
            np.array([2.0, 6.0, 2.0, 0.0, 1.0, 1.0]),
            np.array([2.0, 2.0, 0.0, 0.0, 1.0, 1.0]),
            np.array([0.75, 2.75, -3.0, 0.0, 0.5, 0.5]),
            np.array([0.75, 0.75, 0.0, 0.0, 0.5, 0.5]),
        ),
        (
            "fragments",
            np.array([4.0, 4.0, 4.0]),
            np.array([1.5, 2.0, -2.0]),
            np.array([0.0, 0.0, 4.0, 4.0, 4.0, 0.0]),
            np.array([0.0, 0.0, 0.0, 4.0, 4.0, 0.0]),
            np.array([0.0, 0.0, 2.0, -0.25, -0.25, 0.0]),
            np.array([0.0, 0.0, 0.0, 0.25, 0.25, 0.0]),
            np.array([2.0, 6.0, 0.0, 2.0, 2.0, 0.0]),
            np.array([2.0, 2.0, 0.0, 2.0, 2.0, 0.0]),
            np.array([0.75, 2.75, 0.0, -1.0, -1.0, 0.0]),
            np.array([0.75, 0.75, 0.0, 1.0, 1.0, 0.0]),
        ),
        (
            "segments",
            np.array([8.0, 4.0]),
            np.array([3.5, -2.0]),
            np.array([4.0, 0.0, 4.0, 2.0, 2.0, 0.0]),
            np.array([4.0, 0.0, 4.0, 2.0, 2.0, 0.0]),
            np.array([1.75, 0.0, 1.75, -1.0, -1.0, 0.0]),
            np.array([1.75, 0.0, 1.75, 1.0, 1.0, 0.0]),
            np.array([4.0, 4.0, 0.0, 2.0, 2.0, 0.0]),
            np.array([4.0, 4.0, 0.0, 2.0, 2.0, 0.0]),
            np.array([1.75, 1.75, 0.0, -1.0, -1.0, 0.0]),
            np.array([1.75, 1.75, 0.0, 1.0, 1.0, 0.0]),
        ),
    ],
)
def test_charged_dimers(
    grouping,
    exp_masses,
    exp_charges,
    xm_mean,
    xm_std,
    xq_mean,
    xq_std,
    ym_mean,
    ym_std,
    yq_mean,
    yq_std,
    client_LinearDensity,
):
    """Test all groupings on charged dimers with asymmetric masses and PBC."""
    u = _make_charged_dimer_universe()
    ld = LinearDensity(u.select_atoms("all"), grouping, binsize=1.0).run(
        **client_LinearDensity
    )

    slice_volume = 36.0
    norm = _density_norm(slice_volume)
    assert_allclose(ld.masses, exp_masses)
    assert_allclose(ld.charges, exp_charges)

    assert_allclose(ld.results.x.slice_volume, slice_volume)
    assert_allclose(ld.results.x.hist_bin_edges, np.arange(0, 7))
    assert_allclose(ld.results.x.mass_density, xm_mean / norm)
    assert_allclose(ld.results.x.mass_density_stddev, xm_std / norm)
    assert_allclose(ld.results.x.charge_density, xq_mean / norm)
    assert_allclose(ld.results.x.charge_density_stddev, xq_std / norm)

    # y and z coordinates are identical in _make_charged_dimer_universe
    for axis in ("y", "z"):
        res = ld.results[axis]
        assert_allclose(res.mass_density, ym_mean / norm)
        assert_allclose(res.mass_density_stddev, ym_std / norm)
        assert_allclose(res.charge_density, yq_mean / norm)
        assert_allclose(res.charge_density_stddev, yq_std / norm)


@pytest.mark.parametrize("particle_charge", [0.0, 2.0])
def test_uniform_random_particles(particle_charge, client_LinearDensity):
    """Compare uniform random particles in a cubic box to analytical theory."""
    rng = np.random.default_rng(42)
    n_atoms = 100
    n_frames = 500
    box_len = 1.0
    binsize = 0.25
    nbins = int(box_len // binsize)
    slice_volume = (box_len**3) / nbins

    u = mda.Universe.empty(
        n_atoms=n_atoms,
        n_residues=n_atoms,
        n_segments=n_atoms,
        atom_resindex=np.arange(n_atoms),
        residue_segindex=np.arange(n_atoms),
    )
    u.add_TopologyAttr("masses", np.ones(n_atoms))
    u.add_TopologyAttr("charges", np.full(n_atoms, particle_charge))

    coords = rng.uniform(0.0, box_len, size=(n_frames, n_atoms, 3))
    u.trajectory = MemoryReader(
        coords,
        order="fac",
        dimensions=np.array([box_len, box_len, box_len, 90, 90, 90]),
    )

    ld = LinearDensity(
        u.select_atoms("all"), grouping="atoms", binsize=binsize
    ).run(**client_LinearDensity)

    box_norm = _density_norm(box_len**3)
    slice_norm = _density_norm(slice_volume)
    expected_mass = np.full(nbins, n_atoms / box_norm)
    expected_charge = np.full(nbins, (n_atoms * particle_charge) / box_norm)

    # Per-frame counts in each bin follow Binomial(n_atoms, 1 / nbins)
    p = 1.0 / nbins
    bin_count_std = np.sqrt(n_atoms * p * (1.0 - p))
    expected_mass_std = np.full(nbins, bin_count_std / slice_norm)
    expected_charge_std = np.full(
        nbins, abs(particle_charge) * bin_count_std / slice_norm
    )

    for axis in ("x", "y", "z"):
        res = ld.results[axis]
        assert_allclose(res.mass_density, expected_mass, rtol=0.02)
        assert_allclose(res.mass_density_stddev, expected_mass_std, rtol=0.08)
        assert_allclose(res.charge_density, expected_charge, rtol=0.02)
        assert_allclose(
            res.charge_density_stddev, expected_charge_std, rtol=0.08
        )


@pytest.fixture(scope="module")
def testing_Universe():
    """Generate a universe for testing whether LinearDensity works with
    updating atom groups. Also used for parallel analysis test."""
    n_atoms = 3
    u = mda.Universe.empty(
        n_atoms=n_atoms,
        n_residues=n_atoms,
        n_segments=n_atoms,
        atom_resindex=np.arange(n_atoms),
        residue_segindex=np.arange(n_atoms),
    )

    for attr in ["charges", "masses"]:
        u.add_TopologyAttr(attr, values=np.ones(n_atoms))

    coords = np.array(
        [
            [[1.0, 1.0, 1.0], [1.0, 2.0, 1.0], [2.0, 1.0, 1.0]],
            [[1.0, 1.0, 2.0], [1.0, 2.0, 1.0], [2.0, 1.0, 1.0]],
            [[1.0, 1.0, 3.0], [1.0, 2.0, 1.0], [2.0, 1.0, 1.0]],
            [[1.0, 1.0, 4.0], [1.0, 2.0, 1.0], [2.0, 1.0, 1.0]],
            [[1.0, 1.0, 5.0], [1.0, 2.0, 1.0], [2.0, 1.0, 1.0]],
        ]
    )

    u.trajectory = get_reader_for(coords)(coords, order="fac", n_atoms=n_atoms)

    for ts in u.trajectory:
        ts.dimensions = np.array([2, 2, 6, 90, 90, 90])

    return u


def test_updating_atomgroup(testing_Universe, client_LinearDensity):
    expected_z_pos = np.array([0.0, 0.91329641, 0.08302695, 0.0, 0.0, 0.0])
    u = testing_Universe
    selection = u.select_atoms("prop z < 3", updating=True)
    ld = LinearDensity(selection, binsize=1).run(**client_LinearDensity)
    assert_allclose(ld.results.z.mass_density, expected_z_pos)
    # Test whether histogram bins are saved correctly.
    expected_bin_edges = np.arange(0, 7)
    assert_allclose(ld.results.x.hist_bin_edges, expected_bin_edges)


testdict = {
    "pos": "mass_density",
    "pos_std": "mass_density_stddev",
    "char": "charge_density",
    "char_std": "charge_density_stddev",
}


# TODO: Remove in 3.0.0
def test_old_name_deprecations():
    universe = mda.Universe(waterPSF, waterDCD)
    sel_string = "all"
    selection = universe.select_atoms(sel_string)
    ld = LinearDensity(selection, binsize=5).run()
    with pytest.warns(DeprecationWarning):
        assert_allclose(ld.results.x.pos, ld.results.x.mass_density)
        assert_allclose(ld.results.x.pos_std, ld.results.x.mass_density_stddev)
        assert_allclose(ld.results.x.char, ld.results.x.charge_density)
        assert_allclose(
            ld.results.x.char_std, ld.results.x.charge_density_stddev
        )
        for key in testdict.keys():
            assert_allclose(
                ld.results["x"][key], ld.results["x"][testdict[key]]
            )

    # Check that no DeprecationWarning is raised with new attributes
    with no_deprecated_call():
        ld.results.x.mass_density
        ld.results.x.mass_density_stddev
        ld.results.x.charge_density
        ld.results.x.charge_density_stddev


# TODO: deprecated, remove in 3.0.0
# the parallelization here is not related to the parallelization through
# the AnalysisBase, so it is tested only in serial
def test_parallel_analysis(testing_Universe):
    """tests _add_other_result() method. Runs LinearDensity for all atoms of
    a universe and for two subsets, then adds the results of the two subsets
    and checks the results are the same."""
    u = testing_Universe
    selection1 = u.select_atoms("prop x < 1.1")
    selection2 = u.select_atoms("prop x >= 1.1")
    selection_whole = u.select_atoms("all")
    ld1 = LinearDensity(selection1, binsize=1).run()
    ld2 = LinearDensity(selection2, binsize=1).run()
    ld_whole = LinearDensity(selection_whole, binsize=1).run()
    with pytest.warns(
        DeprecationWarning, match="`_add_other_results` is deprecated!"
    ):
        ld1._add_other_results(ld2)
    assert_allclose(
        ld1.results.z.mass_density, ld_whole.results.z.mass_density
    )
    assert_allclose(
        ld1.results.x.mass_density, ld_whole.results.x.mass_density
    )


def test_class_is_parallelizable():
    assert (
        mda.analysis.lineardensity.LinearDensity._analysis_algorithm_is_parallelizable
        == True
    )


def test_supported_backends():
    assert (
        mda.analysis.lineardensity.LinearDensity.get_supported_backends()
        == (
            "serial",
            "multiprocessing",
            "dask",
        )
    )
