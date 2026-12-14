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
import pytest

import MDAnalysis as mda
from MDAnalysis.analysis.rdf import InterRDF
from MDAnalysisTests.util import distopia_conditional_backend

from MDAnalysisTests.datafiles import two_water_gro

import numpy as np
from numpy.testing import assert_allclose

NFRAMES = 5


@pytest.fixture()
def u():
    u = mda.Universe(two_water_gro, in_memory=True)
    u.add_TopologyAttr("chainIDs", u.atoms.resids)
    return u


@pytest.fixture()
def sels(u):
    # modify the coordinates to produce specific test results
    # (NOTE: requires in-memory coordinates to make them permanent)
    for at, (x, y) in zip(u.atoms, zip([1] * 3 + [2] * 3, [2, 1, 3] * 2)):
        at.position = x, y, 0.0
    # Create a fake trajectory with the same frame for testing parallel backends
    trajectory_data = np.tile(u.atoms.positions, (NFRAMES, 1, 1))
    dimensions_data = np.tile(u.dimensions, (NFRAMES, 1))
    u.load_new(trajectory_data, format="MEMORY", dimensions=dimensions_data)
    s1 = u.select_atoms("name OW")
    s2 = u.select_atoms("name HW1 HW2")
    return s1, s2


def test_nbins(u, client_InterRDF):
    s1 = u.atoms[:3]
    s2 = u.atoms[3:]
    rdf = InterRDF(s1, s2, nbins=412).run(**client_InterRDF)

    assert len(rdf.results.bins) == 412


def test_range(u, client_InterRDF):
    s1 = u.atoms[:3]
    s2 = u.atoms[3:]
    rmin, rmax = 1.0, 13.0
    rdf = InterRDF(s1, s2, range=(rmin, rmax)).run(**client_InterRDF)

    assert rdf.results.edges[0] == rmin
    assert rdf.results.edges[-1] == rmax


def test_count_sum(sels, client_InterRDF):
    # OW vs HW
    # should see 8 comparisons in count
    s1, s2 = sels
    rdf = InterRDF(s1, s2).run(**client_InterRDF)
    assert rdf.results.count.sum() == 8 * NFRAMES


def test_count(sels, client_InterRDF):
    # should see two distances with 4 counts each
    s1, s2 = sels
    rdf = InterRDF(s1, s2).run(**client_InterRDF)
    assert len(rdf.results.count[rdf.results.count == 4 * NFRAMES]) == 2


def test_double_run(sels):
    # running rdf twice should give the same result
    # Note: this only make sense for serial backend as results aggregator can not handle
    # rdf flag if rdf.results object is not restarted when parallel backend is used
    s1, s2 = sels
    rdf = InterRDF(s1, s2).run()
    rdf.run()
    assert len(rdf.results.count[rdf.results.count == 4 * NFRAMES]) == 2


def test_exclusion(sels, client_InterRDF):
    # should see two distances with 4 counts each
    s1, s2 = sels
    rdf = InterRDF(s1, s2, exclusion_block=(1, 2)).run(**client_InterRDF)
    assert rdf.results.count.sum() == 4 * NFRAMES


@pytest.mark.parametrize(
    "attr, count", [("residue", 8), ("segment", 0), ("chain", 8)]
)
def test_ignore_same_residues(sels, attr, count, client_InterRDF):
    # should see two distances with 4 counts each
    s1, s2 = sels
    rdf = InterRDF(s2, s2, exclude_same=attr).run(**client_InterRDF)
    assert rdf.rdf[0] == 0
    assert rdf.results.count.sum() == count * NFRAMES


def test_ignore_same_residues_fails(sels, client_InterRDF):
    s1, s2 = sels
    with pytest.raises(
        ValueError, match="The exclude_same argument to InterRDF must be"
    ):
        InterRDF(s2, s2, exclude_same="unsupported").run(**client_InterRDF)

    with pytest.raises(
        ValueError,
        match="The exclude_same argument to InterRDF cannot be used with",
    ):
        InterRDF(s2, s2, exclude_same="residue", exclusion_block=tuple()).run(
            **client_InterRDF
        )


@pytest.mark.parametrize("attr", ("rdf", "bins", "edges", "count"))
def test_rdf_attr_warning(sels, attr, client_InterRDF):
    s1, s2 = sels
    rdf = InterRDF(s1, s2).run(**client_InterRDF)
    wmsg = f"The `{attr}` attribute was deprecated in MDAnalysis 2.0.0"
    with pytest.warns(DeprecationWarning, match=wmsg):
        getattr(rdf, attr) is rdf.results[attr]


@pytest.mark.parametrize(
    "norm, value", [("density", 0.9784115), ("rdf", 244602.88385), ("none", 4)]
)
def test_norm(sels, norm, value, client_InterRDF):
    s1, s2 = sels
    rdf = InterRDF(s1, s2, norm=norm).run(**client_InterRDF)
    assert_allclose(max(rdf.results.rdf), value)


@pytest.mark.parametrize(
    "norm, norm_required", [("Density", "density"), (None, "none")]
)
def test_norm_values(sels, norm, norm_required, client_InterRDF):
    s1, s2 = sels
    rdf = InterRDF(s1, s2, norm=norm).run(**client_InterRDF)
    assert rdf.norm == norm_required


def test_unknown_norm(sels):
    s1, s2 = sels
    with pytest.raises(ValueError, match="invalid norm"):
        InterRDF(s1, s2, sels, norm="foo")


@pytest.mark.parametrize("backend", distopia_conditional_backend())
def test_backend(sels, backend):
    s1, s2 = sels
    rdf = InterRDF(s1, s2, norm="none", backend=backend).run()
    assert_allclose(max(rdf.results.rdf), 4)


@pytest.mark.parametrize("norm", ("rdf", "density"))
def test_exposed_density(sels, norm, client_InterRDF):
    s1, s2 = sels
    expected_volume = 1_000_000.0
    rdf = InterRDF(s1, s2, norm=norm).run(**client_InterRDF)

    assert hasattr(rdf.results, "box_volume")
    assert hasattr(rdf.results, "normalization_density")
    assert hasattr(rdf.results, "density_1")
    assert hasattr(rdf.results, "density_2")

    assert_allclose(rdf.results.box_volume, expected_volume)
    assert_allclose(rdf.results.density_1, len(s1) / expected_volume)
    assert_allclose(rdf.results.density_2, len(s2) / expected_volume)
    assert_allclose(
        rdf.results.normalization_density,
        (len(s1) * len(s2)) / expected_volume,
    )


def test_exposed_density_norm_none(sels, client_InterRDF):
    s1, s2 = sels
    rdf = InterRDF(s1, s2, norm="none").run(**client_InterRDF)
    assert not hasattr(rdf.results, "box_volume")
    assert not hasattr(rdf.results, "normalization_density")
    assert not hasattr(rdf.results, "density_1")
    assert not hasattr(rdf.results, "density_2")


def test_density_zero_box(u, client_InterRDF):
    trajectory_data = np.tile(u.atoms.positions, (NFRAMES, 1, 1))
    dimensions_data = np.zeros((NFRAMES, 6))
    u.load_new(trajectory_data, format="MEMORY", dimensions=dimensions_data)
    s1 = u.select_atoms("name OW")
    s2 = u.select_atoms("name HW1 HW2")
    rdf = InterRDF(s1, s2, norm="density").run(**client_InterRDF)
    assert hasattr(rdf.results, "box_volume")
    assert hasattr(rdf.results, "normalization_density")
    assert hasattr(rdf.results, "density_1")
    assert hasattr(rdf.results, "density_2")
    assert rdf.results.box_volume is None
    assert rdf.results.normalization_density is None
    assert rdf.results.density_1 is None
    assert rdf.results.density_2 is None


def test_density_empty_g2(u, client_InterRDF):
    # With no atoms in g2 there are no pairs at all and nB is zero, so the
    # density normalization N / nB would divide by zero. An empty selection
    # has to come back as zeros instead of raising (issue #5588)
    trajectory_data = np.tile(u.atoms.positions, (NFRAMES, 1, 1))
    dimensions_data = np.tile(u.dimensions, (NFRAMES, 1))
    u.load_new(trajectory_data, format="MEMORY", dimensions=dimensions_data)
    s1 = u.select_atoms("name OW")
    empty = u.select_atoms("resid 99")
    assert len(empty) == 0

    rdf = InterRDF(s1, empty, norm="density").run(**client_InterRDF)

    assert rdf.results.density_2 == 0
    assert np.all(rdf.results.rdf == 0)


def test_density_is_bulk_density_times_rdf(sels, client_InterRDF):
    # the single particle density is n_ab(r) = rho_b g_ab(r) (see the module
    # documentation), so the density output must be the bulk density of g2
    # times the rdf output for the same selections
    s1, s2 = sels
    rdf = InterRDF(s1, s2, norm="rdf").run(**client_InterRDF)
    density = InterRDF(s1, s2, norm="density").run(**client_InterRDF)
    assert_allclose(
        density.results.rdf, density.results.density_2 * rdf.results.rdf
    )


def test_density_independent_of_g1_size(client_InterRDF):
    # n_ab(r) is the density of b around a single a atom, so it must not
    # depend on how many atoms are in g1; for an ideal gas it equals the bulk
    # density of g2 (issue #5588)
    rng = np.random.default_rng(0)
    n_atoms, L, n_frames = 2000, 30.0, 20
    u = mda.Universe.empty(n_atoms, trajectory=True)
    u.load_new(
        rng.uniform(0, L, size=(n_frames, n_atoms, 3)).astype(np.float32),
        format="MEMORY",
        dimensions=[L, L, L, 90, 90, 90],
    )
    g2 = u.atoms[1000:]
    rho_b = len(g2) / L**3
    for n_a in (1, 10, 1000):
        rdf = InterRDF(
            u.atoms[:n_a], g2, nbins=20, range=(3, 12), norm="density"
        )
        rdf.run(**client_InterRDF)
        assert_allclose(rdf.results.rdf.mean(), rho_b, rtol=0.05)


def test_density_with_exclusion_block(client_InterRDF):
    # excluded pairs are removed from the counts, so the number of valid
    # partners per g1 atom is nB - xB, not nB. For an ideal gas the density
    # output must still equal the bulk density of g2 (issue #5588)
    rng = np.random.default_rng(1)
    n_atoms, L, n_frames = 1200, 30.0, 15
    u = mda.Universe.empty(n_atoms, trajectory=True)
    u.load_new(
        rng.uniform(0, L, size=(n_frames, n_atoms, 3)).astype(np.float32),
        format="MEMORY",
        dimensions=[L, L, L, 90, 90, 90],
    )
    g = u.atoms[:600]
    rdf = InterRDF(
        g, g, nbins=20, range=(3, 12), norm="density",
        exclusion_block=(150, 150),
    )
    rdf.run(**client_InterRDF)
    assert_allclose(rdf.results.rdf.mean(), 600 / L**3, rtol=0.05)
