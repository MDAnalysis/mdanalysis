import math
import unittest
from md_preflight import Atom, parse_pdb, detect_clashes, radius_of_gyration, validate_structure


class TestMDPreflight(unittest.TestCase):
    def test_radius_of_gyration_symmetric(self):
        # Two atoms at (-1, 0, 0) and (1, 0, 0) -> Center = (0, 0, 0), Rg = sqrt((1 + 1) / 2) = 1.0
        atoms = [
            Atom(1, "CA", "ALA", "A", 1, -1.0, 0.0, 0.0, "C"),
            Atom(2, "CA", "ALA", "A", 2, 1.0, 0.0, 0.0, "C"),
        ]
        rg = radius_of_gyration(atoms)
        self.assertAlmostEqual(rg, 1.0, places=5)

    def test_detect_clashes(self):
        # Two atoms 0.5 Angstroms apart (clash threshold is 0.8 A)
        atoms = [
            Atom(1, "N", "GLY", "A", 1, 0.0, 0.0, 0.0, "N"),
            Atom(2, "H", "GLY", "A", 1, 0.5, 0.0, 0.0, "H"),
            Atom(3, "CA", "GLY", "A", 1, 1.45, 0.0, 0.0, "C"),
        ]
        clashes = detect_clashes(atoms, min_distance=0.8)
        self.assertEqual(len(clashes), 1)
        self.assertEqual(clashes[0][0].serial, 1)
        self.assertEqual(clashes[0][1].serial, 2)
        self.assertAlmostEqual(clashes[0][2], 0.5, places=3)

    def test_parse_and_validate_structure(self):
        pdb_data = [
            "CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1           1",
            "ATOM      1  N   ALA A   1      11.104  13.207  10.000  1.00 20.00           N",
            "ATOM      2  CA  ALA A   1      12.560  13.207  10.000  1.00 20.00           C",
            "END",
        ]
        res = validate_structure(pdb_data)
        self.assertTrue(res["valid"])
        self.assertEqual(res["atom_count"], 2)
        self.assertEqual(res["clash_count"], 0)
        self.assertTrue(res["has_pbc"])
        self.assertEqual(res["pbc_box"]["a"], 50.0)

    def test_corrupt_or_empty_pdb(self):
        res = validate_structure(["REMARK 200 Not an atom line", "END"])
        self.assertFalse(res["valid"])
        self.assertIn("error", res)


if __name__ == "__main__":
    unittest.main()
