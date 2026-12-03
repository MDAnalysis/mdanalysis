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
from unittest.mock import patch

import MDAnalysis as mda
import MDAnalysis.analysis.gnm
import numpy as np
import pytest
from numpy.testing import assert_allclose

from MDAnalysisTests.datafiles import GRO, XTC


@pytest.fixture()
def universe():
    return mda.Universe(GRO, XTC)


def test_gnm(universe, tmpdir, client_GNMAnalysis):
    output = os.path.join(str(tmpdir), "output.txt")
    gnm = mda.analysis.gnm.GNMAnalysis(universe, ReportVector=output)
    gnm.run(**client_GNMAnalysis)
    result = gnm.results
    assert len(result.times) == 10
    assert_allclose(
        gnm.results.times, np.arange(0, 1000, 100), atol=1e-3, rtol=0
    )
    assert_allclose(
        gnm.results.eigenvalues,
        [
            2.0287113e-15,
            4.1471575e-15,
            1.8539533e-15,
            4.3810359e-15,
            3.9607304e-15,
            4.1289113e-15,
            2.5501084e-15,
            4.0498182e-15,
            4.2058769e-15,
            3.9839431e-15,
        ],
        atol=1e-3,
        rtol=0,
    )
    max_comp = np.argmax(
        np.abs(gnm.results.eigenvectors), axis=1, keepdims=True
    )
    max_vals = np.take_along_axis(gnm.results.eigenvectors, max_comp, axis=1)
    assert np.all(max_vals > 0)


def test_gnm_run_step(universe, client_GNMAnalysis):
    gnm = mda.analysis.gnm.GNMAnalysis(universe)
    gnm.run(step=3, **client_GNMAnalysis)
    result = gnm.results
    assert len(result.times) == 4
    assert_allclose(
        gnm.results.times, np.arange(0, 1200, 300), atol=1e-3, rtol=0
    )
    assert_allclose(
        gnm.results.eigenvalues,
        [2.0287113e-15, 4.3810359e-15, 2.5501084e-15, 3.9839431e-15],
        atol=1e-3,
        rtol=0,
    )
    max_comp = np.argmax(
        np.abs(gnm.results.eigenvectors), axis=1, keepdims=True
    )
    max_vals = np.take_along_axis(gnm.results.eigenvectors, max_comp, axis=1)
    assert np.all(max_vals > 0)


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


def test_gnm_SVD_fail(universe):
    with patch.object(np.linalg, "svd") as np_load_mock:
        np_load_mock.side_effect = np.linalg.LinAlgError
        msg = "SVD with cutoff 7.0 failed to converge. "
        msg += "Skip frame at 0.0."
        with pytest.warns(UserWarning, match=msg):
            mda.analysis.gnm.GNMAnalysis(universe).run(stop=1)


def test_closeContactGNMAnalysis(universe, client_GNMAnalysis):
    gnm = mda.analysis.gnm.closeContactGNMAnalysis(universe, weights="size")
    gnm.run(stop=2, **client_GNMAnalysis)
    result = gnm.results
    assert len(result.times) == 2
    assert_allclose(gnm.results.times, (0, 100), atol=1e-3, rtol=0)
    assert_allclose(
        gnm.results.eigenvalues, [0.1502614, 0.1426407], atol=1e-3, rtol=0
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
    result = gnm.results
    assert len(result.times) == 2
    assert_allclose(gnm.results.times, (0, 100), atol=1e-3, rtol=0)
    assert_allclose(
        gnm.results.eigenvalues, [2.4328739, 2.2967251], atol=1e-3, rtol=0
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
    result = gnm.results
    assert len(result.times) == 2
    assert_allclose(gnm.results.times, (0, 100), atol=1e-3, rtol=0)
    # without Issue #4924 fix, eigenvalues are [3.20010632e-16, 4.27574601e-16]
    # but use big totolerance to make sure PASS in each platform
    assert_allclose(
        gnm.results.eigenvalues,
        [3.57984776e-16, 3.53892581e-16],
        atol=1e-3,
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
