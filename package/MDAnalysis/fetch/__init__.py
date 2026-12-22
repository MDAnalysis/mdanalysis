# -*- Mode: python; tab-width: 4; indent-tabs-mode:nil; coding:utf-8 -*-
# vim: tabstop=4 expandtab shiftwidth=4 softtabstop=4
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

"""
Web Retrieval Services --- :mod:`MDAnalysis.fetch`
==================================================

The :mod:`MDAnalysis.fetch` module contains various functions that are able to download
resources from the internet. All functions return a :class:`~pathlib.Path` object.
:class:`~pathlib.Path` objects are able to be passed as argument to initalize an
instance of :class:`~MDAnalysis.core.universe.Universe`.

To use these functions, the optional dependency :mod:`pooch` is required.

Note that :mod:`MDAnalysis.fetch` is not imported by ``import MDAnalysis``,
so it has to be imported explicitly before its functions can be used::

  >>> import MDAnalysis as mda
  >>> import MDAnalysis.fetch

Alternatively, import the desired function directly::

  >>> from MDAnalysis.fetch import from_PDB

"""

__all__ = ["from_PDB"]

from .pdb import from_PDB
