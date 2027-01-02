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
import pickle

import pytest
from numpy.testing import assert_allclose, assert_equal

import MDAnalysis as mda
from MDAnalysis.coordinates.GMS import GMSReader
from MDAnalysisTests.coordinates.base import (
    BaseReference,
    MultiframeReaderTest,
)
from MDAnalysisTests.datafiles import (
    COORDINATES_GMS,
    GMS_ASYMOPT,
    GMS_ASYMSURF,
    GMS_SYMOPT,
)


class GMSReference(BaseReference):
    def __init__(self):
        super().__init__()
        self.trajectory = COORDINATES_GMS
        self.topology = COORDINATES_GMS
        self.reader = GMSReader
        self.dimensions = None
        self.volume = 0


class TestGMSReader(MultiframeReaderTest):
    @pytest.fixture
    def ref(self):
        return GMSReference()

    # GAMESS output is read-only.
    def test_get_writer_1(self, reader, tmp_path):
        with pytest.raises(NotImplementedError):
            reader.Writer(tmp_path / "out.gms")

    def test_get_writer_2(self, reader, tmp_path):
        with pytest.raises(NotImplementedError):
            reader.Writer(tmp_path / "out.gms", n_atoms=100)


@pytest.mark.parametrize(
    "filename, n_frames, distance_change",
    [
        pytest.param(GMS_ASYMOPT, 21, -0.0484664, id="C1-optimize-gzip"),
        pytest.param(GMS_SYMOPT, 8, 0.227637, id="D4h-optimize"),
        pytest.param(GMS_ASYMSURF, 10, -0.499996, id="C1-surface"),
    ],
)
def test_gamess_output(filename, n_frames, distance_change):
    """Check the change in distance between atoms 1 and 4 after five steps."""
    u = mda.Universe(filename)
    with u.trajectory as reader:
        assert len(reader) == n_frames
        assert reader.dt == pytest.approx(1.0, abs=1.5e-4)

        pair = u.atoms[[0, 3]].bond
        initial_distance = pair.length()
        for _ in range(5):
            next(reader)
        assert_allclose(
            initial_distance - pair.length(),
            distance_change,
            rtol=0,
            atol=1.5e-5,
        )


@pytest.mark.parametrize("filename", [GMS_ASYMOPT, GMS_SYMOPT, GMS_ASYMSURF])
def test_random_access(filename):
    with GMSReader(filename) as reader:
        first = reader.ts.positions.copy()
        assert next(reader).frame == 1
        third = next(reader).positions.copy()

        assert_equal(reader[0].positions, first)
        assert_equal(reader[2].positions, third)
        reader.rewind()
        assert reader.frame == 0


def test_pickle_after_seek_gzip():
    with GMSReader(GMS_ASYMOPT) as reader:
        reader[2]
        with pickle.loads(pickle.dumps(reader)) as restored:
            assert_equal(next(restored).positions, reader[3].positions)
