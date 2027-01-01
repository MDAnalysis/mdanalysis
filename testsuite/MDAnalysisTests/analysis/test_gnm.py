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
import os
import pickle
from unittest.mock import patch

import MDAnalysis as mda
import MDAnalysis.analysis.gnm
import numpy as np
import pytest
from numpy.testing import assert_allclose

from MDAnalysisTests.datafiles import DCD, GRO, PSF, XTC


@pytest.fixture()
def universe():
    return mda.Universe(GRO, XTC)


def test_gnm(universe, tmpdir, client_GNMAnalysis):
    output = os.path.join(str(tmpdir), "output.txt")
    gnm = mda.analysis.gnm.GNMAnalysis(universe, ReportVector=output)
    gnm.run(**client_GNMAnalysis)
    assert len(gnm.times) == 10
    assert_allclose(gnm.times, np.arange(0, 1000, 100), atol=1e-3, rtol=0)
    assert_allclose(
        gnm.results.eigenvalues,
        [
            0.05990798,
            0.05414147,
            0.05833497,
            0.0593188,
            0.05291927,
            0.05489145,
            0.05453536,
            0.05312009,
            0.0506362,
            0.05647775,
        ],
        atol=1e-3,
        rtol=0,
    )
    assert_allclose(
        gnm.results.eigenvectors[:, :5],
        [
            [-0.03891741, -0.03628236, -0.03224004, -0.03116338, -0.0286566],
            [-0.03281883, -0.03203428, -0.02746766, -0.02709282, -0.02529213],
            [-0.04149324, -0.03887259, -0.03617827, -0.03190528, -0.03023665],
            [-0.03805065, -0.03513713, -0.03137809, -0.0259244, -0.0202274],
            [-0.03968369, -0.03724548, -0.03478187, -0.03107415, -0.02979708],
            [-0.04111643, -0.03924538, -0.03652138, -0.03288783, -0.03109485],
            [-0.04236263, -0.04042452, -0.03709348, -0.03511865, -0.03332113],
            [-0.04211436, -0.03826949, -0.03478912, -0.03274986, -0.02837158],
            [-0.04173322, -0.03848165, -0.03588678, -0.03430769, -0.03291463],
            [-0.03880502, -0.03623758, -0.03387838, -0.0321424, -0.02882157],
        ],
        atol=1e-3,
        rtol=0,
    )


def test_gnm_run_step(universe, client_GNMAnalysis):
    gnm = mda.analysis.gnm.GNMAnalysis(universe)
    gnm.run(step=3, **client_GNMAnalysis)
    assert len(gnm.times) == 4
    assert_allclose(gnm.times, np.arange(0, 1200, 300), atol=1e-3, rtol=0)
    assert_allclose(
        gnm.results.eigenvalues,
        [0.05990798, 0.0593188, 0.05453536, 0.05647775],
        atol=1e-3,
        rtol=0,
    )


def test_generate_kirchoff(universe):
    gnm = mda.analysis.gnm.GNMAnalysis(universe)
    gen = gnm.generate_kirchoff()
    # fmt: off
    assert_allclose(
        gen[0],
        [
            7,-1,-1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0,-1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0,-1,-1,-1, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,-1, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
        ], atol=1e-3, rtol=0
    )
    # fmt: on


def test_gnm_eigh_fail(universe):
    with patch.object(np.linalg, "eigh") as np_load_mock:
        np_load_mock.side_effect = np.linalg.LinAlgError
        msg = "Eigendecomposition with cutoff 7.0 "
        msg += "failed to converge. "
        msg += "Skip frame at 0.0."

        with pytest.warns(UserWarning, match=msg):
            mda.analysis.gnm.GNMAnalysis(universe).run(stop=1)


def test_closeContactGNMAnalysis(universe, client_GNMAnalysis):
    gnm = mda.analysis.gnm.closeContactGNMAnalysis(universe, weights="size")
    gnm.run(stop=2, **client_GNMAnalysis)
    assert len(gnm.times) == 2
    assert_allclose(gnm.times, (0, 100), atol=1e-3, rtol=0)
    assert_allclose(
        gnm.results.eigenvalues, [0.16054622, 0.15340213], atol=1e-3, rtol=0
    )
    assert_allclose(
        gnm.results.eigenvectors[:, :5],
        [
            [-0.03826714, -0.0406237, -0.03477769, -0.03409314, -0.02944902],
            [-0.03688956, -0.03968828, -0.03232678, -0.03236431, -0.02636136],
        ],
        atol=1e-3,
        rtol=0,
    )
    gen = gnm.generate_kirchoff()
    # fmt: off
    assert_allclose(
        gen[0],
        [
            16.326744128018923, -2.716098853586913, -1.94736842105263, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, -0.05263157894736842, 0.0, 0.0, 0.0, -3.3541953679557905,
            0.0, -1.4210526315789465, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, -1.0423368771244421, -1.3006649542861801,
            -0.30779350562554625, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            -0.927172649945531, -0.7509392614826383, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            -2.263157894736841, -0.24333213169614382
        ], atol=1e-3, rtol=0
    )
    # fmt: on


def test_closeContactGNMAnalysis_weights_None(universe, client_GNMAnalysis):
    gnm = mda.analysis.gnm.closeContactGNMAnalysis(universe, weights=None)
    gnm.run(stop=2, **client_GNMAnalysis)
    assert len(gnm.times) == 2
    assert_allclose(gnm.times, (0, 100), atol=1e-3, rtol=0)
    assert_allclose(
        gnm.results.eigenvalues, [2.56953809, 2.45837054], atol=1e-3, rtol=0
    )
    assert_allclose(
        gnm.results.eigenvectors[:, :5],
        [
            [-0.0384929, -0.04068576, -0.03538056, -0.03442648, -0.02996266],
            [-0.03677321, -0.03959211, -0.03293378, -0.03251484, -0.02704015],
        ],
        atol=1e-3,
        rtol=0,
    )
    gen = gnm.generate_kirchoff()
    # fmt: off
    assert_allclose(
        gen[0],
        [
            303.0, -58.0, -37.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0,0.0, 0.0, 0.0, -67.0, 0.0,
            -27.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, -17.0, -15.0, -6.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, -14.0, -15.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -43.0, -3.0
        ], atol=1e-3, rtol=0
    )
    # fmt: on


def test_closeContactGNMAnalysis_select_CA(universe, client_GNMAnalysis):
    # Issue #4924 fix the bug of CA selection
    gnm = mda.analysis.gnm.closeContactGNMAnalysis(
        universe, "name CA", weights=None
    )
    gnm.run(stop=2, **client_GNMAnalysis)
    assert len(gnm.times) == 2
    assert_allclose(gnm.times, (0, 100), atol=1e-3, rtol=0)
    # without Issue #4924 fix, eigenvalues are [3.20010632e-16, 4.27574601e-16]
    # but use big totolerance to make sure PASS in each platform
    assert_allclose(
        gnm.results.eigenvalues,
        [3.792125e-04, 4.027472e-04],
        atol=1e-5,
        rtol=0,
    )
    gen = gnm.generate_kirchoff()
    # without Issue #4924 fix, gnm only use 0~14 residues for this data
    assert np.abs(gen[15]).sum() > 0
    # fmt: off
    assert_allclose(
        gen[0],
        [
            1.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        ], atol=1e-3, rtol=0
    )
    # fmt: on


def test_gnm_odd_frames_per_worker(universe):
    # explicit test for #5494 wrong shape being returned and a
    # crash if uneven frames split between workers
    gnm = mda.analysis.gnm.GNMAnalysis(universe)
    results = gnm.run(stop=9, backend="multiprocessing", n_workers=2).results
    assert results.eigenvectors.shape == (9, 214)


def test_closeContactGNMAnalysis_subset_resindices():
    u = mda.Universe(PSF, DCD)
    gnm = mda.analysis.gnm.closeContactGNMAnalysis(
        u,
        select="protein and (resid 2:6 or resid 100:104)",
        weights="size",
    )
    gnm.run(stop=2)

    assert_allclose(
        gnm.results.eigenvalues, [1.22008, 1.13494], atol=1e-3, rtol=0
    )
    assert_allclose(
        gnm.results.eigenvectors[:, :5],
        [
            [-0.01602, -0.21825, -0.20038, -0.35785, -0.49105],
            [-0.04436, 0.21537, 0.23954, 0.38129, 0.52508],
        ],
        atol=1e-3,
        rtol=0,
    )


@pytest.mark.parametrize(
    "analysis_class",
    [
        mda.analysis.gnm.GNMAnalysis,
        mda.analysis.gnm.closeContactGNMAnalysis,
    ],
)
def test_gnm_legacy_times(universe, client_GNMAnalysis, analysis_class):
    analysis = analysis_class(universe)
    analysis.run(stop=3, **client_GNMAnalysis)
    results = pickle.loads(pickle.dumps(analysis.results))
    with pytest.warns(DeprecationWarning, match="results.times"):
        assert_allclose(results.times, analysis.times)
    with pytest.warns(DeprecationWarning, match="results.times"):
        assert_allclose(results["times"], analysis.times)
    analysis.run(stop=2, **client_GNMAnalysis)
    assert len(analysis.times) == 2
