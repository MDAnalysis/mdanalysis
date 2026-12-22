.. Contains the formatted docstrings from the fetch modules located in 'mdanalysis/MDAnalysis/fetch'

**************************
Fetchers modules
**************************

The fetch module contains code that are able to retrieve data from
the internet. All code in this module currently depends on the 
dependency :mod:`pooch` which is required in order to run this
module. 

The :mod:`MDAnalysis.fetch` module is not imported by ``import MDAnalysis``
and has to be imported explicitly before use, for example::

  import MDAnalysis as mda
  import MDAnalysis.fetch

  mda.fetch.from_PDB("1AKE")

.. rubric:: Fetcher functions

.. toctree::
   :maxdepth: 1

   fetchers/init
   fetchers/PDB
