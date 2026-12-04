import unittest
from panbio.castpfold import parse_pockets, rank_pockets, grid


class CASTpFoldTests(unittest.TestCase):
    def test_documented_pocket_format(self):
        raw = ("ATOM     46  O   ILE A   6      -8.567  25.365 -35.311  1.00  0.61  11  POC\n"
               "ATOM     52  CA  SER A   7      -6.730  27.260 -36.256  1.00  0.48  11  POC\n").encode()
        geo = b"POC: Molecule ID N_mth Area_sa Area_ms Vol_sa Vol_ms Lenth cnr\nPOC: example 11 1 10 20 30 40 50 6\n"
        table, groups = parse_pockets(raw,geo)
        self.assertEqual(groups[11]["residues"], {"A:6","A:7"})
        self.assertEqual(rank_pockets(groups,["A:6","A:7"],["A:6"]).iloc[0].essential_hits, 1)
        self.assertAlmostEqual(grid(groups[11])["size_x"], 11.837, places=6)
