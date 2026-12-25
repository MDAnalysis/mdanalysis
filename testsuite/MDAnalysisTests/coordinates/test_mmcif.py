import glob
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import pytest
from MDAnalysis.coordinates.MMCIF import HAS_GEMMI

from MDAnalysisTests.datafiles import (
    MMCIF_1YJP_CIF,
    MMCIF_1YJP_CIF_GZ,
    MMCIF_7ETN_CIF_GZ,
    MMCIF_CUSTOM_CIF_GZ,
    MMCIF_DIR,
    MMCIF_MULTIMODEL_WARNING_CIF_GZ,
)


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
@pytest.mark.parametrize(
    "mmcif_filename",
    [
        f
        for f in glob.glob(f"{MMCIF_DIR}/*.cif.gz")
        if "invalid" not in f
        and "warning" not in f
        and Path(f).with_suffix("").with_suffix(".pdb.gz").exists()
    ],
)
@pytest.mark.filterwarnings("ignore::UserWarning")
def test_legacy_pdb_vs_mmcif(mmcif_filename):
    u_cif = mda.Universe(mmcif_filename)
    u_pdb = mda.Universe(
        Path(mmcif_filename).with_suffix("").with_suffix(".pdb.gz")
    )
    assert len(u_cif.residues) == len(u_pdb.residues)
    assert len(u_cif.atoms) == len(u_pdb.atoms)


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
@pytest.mark.parametrize(
    "mmcif_filename",
    [
        f
        for f in glob.glob(f"{MMCIF_DIR}/*.cif*")
        if "invalid" not in f and "warning" not in f
    ],
)
@pytest.mark.filterwarnings("ignore::UserWarning")
def test_works_with_explicit_format(mmcif_filename):
    u = mda.Universe(mmcif_filename, format="MMCIF")
    assert u.trajectory.n_atoms > 0


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
@pytest.mark.parametrize(
    "mmcif_filename",
    [
        f
        for f in glob.glob(f"{MMCIF_DIR}/*.cif*")
        if "invalid" not in f and "warning" not in f
    ],
)
@pytest.mark.filterwarnings("ignore::UserWarning")
def test_works_without_explicit_format(mmcif_filename):
    u = mda.Universe(mmcif_filename)
    assert u.trajectory.n_atoms > 0


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
@pytest.mark.parametrize(
    "mmcif_filename,natoms_protein,natoms_total",
    [
        (MMCIF_1YJP_CIF, 59, 66),
        (MMCIF_1YJP_CIF_GZ, 59, 66),
        (MMCIF_7ETN_CIF_GZ, 150, 150),
    ],
)
def test_n_atoms(mmcif_filename, natoms_protein, natoms_total):
    u = mda.Universe(mmcif_filename)
    assert len(u.atoms) == natoms_total
    assert len(u.select_atoms("protein").atoms) == natoms_protein


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
@pytest.mark.parametrize(
    "mmcif_filename,cell",
    [
        (
            MMCIF_1YJP_CIF_GZ,
            np.array([21.937, 4.866, 23.477, 90.00, 107.08, 90.00]),
        ),
        (
            MMCIF_7ETN_CIF_GZ,
            np.array([5.264, 24.967, 20.736, 90.00, 94.85, 90.00]),
        ),
    ],
)
def test_cell(mmcif_filename, cell):
    assert np.allclose(mda.Universe(mmcif_filename).coord._unitcell, cell)


def test_no_gemmi_raises(monkeypatch):
    monkeypatch.setattr(mda.coordinates.MMCIF, "HAS_GEMMI", False)
    with pytest.raises(ImportError, match="please install gemmi"):
        mda.coordinates.MMCIF.MMCIFReader(MMCIF_1YJP_CIF)


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
def test_multimodel_warning_msg():
    with pytest.warns(
        UserWarning,
        match=r"File .+ has .+ models, but only the first one will be read",
    ):
        mda.coordinates.MMCIF.MMCIFReader(MMCIF_MULTIMODEL_WARNING_CIF_GZ)


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
def test_cryst1_record_placeholder():
    with pytest.warns(
        UserWarning,
        match=(
            r"CRYST1 record, this is usually a placeholder. "
            r"Unit cell dimensions will be set to"
        ),
    ):
        assert (
            mda.coordinates.MMCIF.MMCIFReader(
                MMCIF_CUSTOM_CIF_GZ
            ).ts.dimensions
            is None
        )
