import MDAnalysis as mda
import pytest
from pathlib import Path
from io import StringIO
import gzip
from numpy.testing import assert_equal
from MDAnalysis.lib import util
from MDAnalysis.coordinates.MMCIF import HAS_GEMMI

from MDAnalysisTests.datafiles import (
    MMCIF_1BD2_CIF_GZ,
    MMCIF_1BD2_PDB_GZ,
    MMCIF_1BD2_SHORT_CIF_GZ,
    MMCIF_1BD2_SHORT_PDB_GZ,
    MMCIF_1YJP_CIF,
    MMCIF_1YJP_CIF_GZ,
    MMCIF_1YJP_INVALID_CIF_GZ,
    MMCIF_3KPR_CIF_GZ,
    MMCIF_3KPR_PDB_GZ,
    MMCIF_3PWP_CIF_GZ,
    MMCIF_3PWP_PDB_GZ,
    MMCIF_5PTI_CIF_GZ,
    MMCIF_7ETN_CIF_GZ,
    MMCIF_MULTIMODEL_WARNING_CIF_GZ,
)


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
@pytest.mark.parametrize(
    "cif, pdb",
    [
        (MMCIF_1BD2_SHORT_CIF_GZ, MMCIF_1BD2_SHORT_PDB_GZ),
        (MMCIF_1BD2_CIF_GZ, MMCIF_1BD2_PDB_GZ),
        (MMCIF_3PWP_CIF_GZ, MMCIF_3PWP_PDB_GZ),
        (MMCIF_3KPR_CIF_GZ, MMCIF_3KPR_PDB_GZ),
    ],
)
@pytest.mark.filterwarnings("ignore::UserWarning")
def test_legacy_pdb_vs_mmcif(cif, pdb):
    u_cif = mda.Universe(cif)
    u_pdb = mda.Universe(pdb)
    assert len(u_pdb.atoms) == len(u_cif.atoms)
    assert len(u_pdb.select_atoms("segid *")) == len(
        u_cif.select_atoms("segid *")
    )

    assert len(u_pdb.select_atoms("protein")) == len(
        u_cif.select_atoms("protein")
    )

    assert len(u_pdb.select_atoms("name CA and segid D")) == len(
        u_cif.select_atoms("name CA and segid D")
    )
    for segment in "ABCDE":
        for resid in [1, 10, 54, 72]:
            assert len(u_pdb.select_atoms(f"segid {segment}")) == len(
                u_cif.select_atoms(f"segid {segment}")
            )
            assert len(
                u_pdb.select_atoms(f"segid {segment} and resid {resid}")
            ) == len(u_cif.select_atoms(f"segid {segment} and resid {resid}"))
            assert len(
                u_pdb.select_atoms(
                    f"segid {segment} and resid {resid} and name CA"
                )
            ) == len(
                u_cif.select_atoms(
                    f"segid {segment} and resid {resid} and name CA"
                )
            )


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
@pytest.mark.parametrize(
    "mmcif_filename,n_chains",
    [
        (MMCIF_1YJP_CIF, 1),
        (MMCIF_1YJP_CIF_GZ, 1),
        (MMCIF_7ETN_CIF_GZ, 2),
    ],
)
def test_chains(mmcif_filename, n_chains):
    u = mda.Universe(mmcif_filename)
    assert len(u.segments) == n_chains


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
@pytest.mark.parametrize(
    "mmcif_filename,sequence",
    [
        (
            MMCIF_1YJP_CIF,
            ["GLY", "ASN", "ASN", "GLN", "GLN", "ASN", "TYR"],
        ),
        (
            MMCIF_1YJP_CIF_GZ,
            ["GLY", "ASN", "ASN", "GLN", "GLN", "ASN", "TYR"],
        ),
        (MMCIF_7ETN_CIF_GZ, ["PRO", "PHE", "LEU", "ILE"]),
    ],
)
def test_sequence(mmcif_filename, sequence):
    u = mda.Universe(mmcif_filename)
    in_structure = [
        str(res.resname)
        for res in u.select_atoms("protein and chainid A").residues
    ]
    assert in_structure == sequence, ":".join(in_structure)


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
def test_types_from_elements():
    # as in PDBParser, atom types come from the element column, and
    # elements are validated against known symbols
    u = mda.Universe(MMCIF_1YJP_CIF)
    assert_equal(u.atoms.types, u.atoms.elements)
    assert set(u.atoms.elements) == {"C", "N", "O"}


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
def test_unknown_elements():
    # 5PTI is a joint X-ray/neutron structure: 229 deuterium (D) atoms and
    # one unknown (X) atom, neither of which MDAnalysis knows as an element
    with pytest.warns(UserWarning, match="Unknown element") as record:
        u = mda.Universe(MMCIF_5PTI_CIF_GZ)
    assert {str(w.message).split()[2] for w in record} >= {"D", "X"}

    unknown = u.atoms[u.atoms.elements == ""]
    assert len(unknown) == 230
    # types keep the raw element column
    assert set(unknown.types) == {"D", "X"}
    # both unknowns intern to a single "" entry, so lookups find all of them
    elements = u._topology.elements
    assert len(set(elements.name_lookup)) == len(elements.name_lookup)
    assert (elements.nmidx == elements.namedict[""]).sum() == 230


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
def test_altlocs():
    # gemmi stores absent altlocs as "\0", which must not leak into the
    # topology (it ends up in written PDB files otherwise)
    u = mda.Universe(MMCIF_3PWP_CIF_GZ)
    assert not any("\x00" in altloc for altloc in u.atoms.altLocs)
    with_altloc = u.atoms[[altloc != "" for altloc in u.atoms.altLocs]]
    assert len(with_altloc) == 12
    assert set(with_altloc.altLocs) == {"A", "B"}
    assert set(with_altloc.resnames) == {"GLN"}


def test_no_gemmi_raises(monkeypatch):
    monkeypatch.setattr(mda.topology.MMCIFParser, "HAS_GEMMI", False)
    with pytest.raises(ImportError, match="please install gemmi"):
        mda.topology.MMCIFParser.MMCIFParser(MMCIF_1YJP_CIF)


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
def test_wrong_format():
    with pytest.raises(ValueError):
        mda.Universe(MMCIF_1YJP_INVALID_CIF_GZ)


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
def test_unparseable_content():
    # content that fails both CIF and PDB parsing in gemmi must re-raise
    # the original CIF error
    garbage = util.NamedStream(
        StringIO("data_\n_nonsense.field ??? ][\n"), "garbage.cif"
    )
    with pytest.raises(ValueError, match="parse error"):
        mda.Universe(garbage)


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
def test_blockless_content():
    # a comment-only file parses as a CIF document with no data blocks
    empty = util.NamedStream(StringIO("# no data blocks here\n"), "empty.cif")
    with pytest.raises(ValueError, match="No data blocks found"):
        mda.Universe(empty)


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
def test_multimodel_warning_msg():
    with pytest.warns(
        UserWarning,
        match=(
            r"MMCIF model .+ contains .+ different models, but only the "
            r"first one will be used to assign the topology"
        ),
    ):
        mda.topology.MMCIFParser.MMCIFParser(
            MMCIF_MULTIMODEL_WARNING_CIF_GZ
        ).parse()


@pytest.mark.skipif(not HAS_GEMMI, reason="gemmi not installed")
@pytest.mark.parametrize(
    "filename,fmt",
    [
        (MMCIF_1BD2_SHORT_CIF_GZ, None),
        (Path(MMCIF_1BD2_SHORT_CIF_GZ), None),
        (
            StringIO(util.anyopen(MMCIF_1BD2_SHORT_CIF_GZ).read()),
            "CIF",
        ),
        (gzip.open(MMCIF_1BD2_SHORT_CIF_GZ), "CIF"),
        (
            util.NamedStream(
                StringIO(util.anyopen(MMCIF_1BD2_SHORT_CIF_GZ).read()),
                "some_name.cif",
            ),
            "CIF",
        ),
        (MMCIF_1BD2_SHORT_PDB_GZ, None),
        (Path(MMCIF_1BD2_SHORT_PDB_GZ), None),
        (
            StringIO(util.anyopen(MMCIF_1BD2_SHORT_PDB_GZ).read()),
            "CIF",
        ),
        (
            util.anyopen(MMCIF_1BD2_SHORT_PDB_GZ),
            "CIF",
        ),
        (
            util.NamedStream(
                StringIO(util.anyopen(MMCIF_1BD2_SHORT_PDB_GZ).read()),
                "some_name.pdb",
            ),
            "CIF",
        ),
    ],
)
def test_input_methods(filename, fmt):
    mda.Universe(filename, topology_format=fmt)
