import unittest
import numpy as np
from panbio.stereochemistry import peptide_class,rama_category,score_class,interpolate,parse_grid

class TestStereochemistry(unittest.TestCase):
    def test_omega(self):
        for v,k in [(0,"Cis"),(-29,"Cis"),(30,"Twisted"),(-150,"Twisted"),(151,"Trans"),(-180,"Trans"),(None,"Not assessed")]:
            self.assertEqual(peptide_class(v),k)
    def test_categories(self):
        self.assertEqual(rama_category("GLY","PRO",180),"Gly")
        self.assertEqual(rama_category("VAL","PRO",180),"Pre-Pro")
        self.assertEqual(rama_category("PRO","ALA",60),"Cis-Pro")
        self.assertEqual(rama_category("PRO","ALA",100),"Trans-Pro")
        self.assertEqual(rama_category("PRO","ALA",None),None)
        self.assertEqual(rama_category("VAL","ALA",180),"Ile/Val")
    def test_cutoffs(self):
        self.assertEqual(score_class("General",0.0005),"Allowed")
        self.assertEqual(score_class("Gly",0.0005),"Outlier")
        self.assertEqual(score_class("Cis-Pro",0.001),"Outlier")
        self.assertEqual(score_class("Cis-Pro",0.002),"Allowed")
        self.assertEqual(score_class("Gly",0.02),"Favored")
    def test_grid(self):
        grid=parse_grid(b"-179 -179 0.8\\n179 -179 0.4\\n")
        self.assertAlmostEqual(interpolate(grid,-179,-179),0.8)
        self.assertAlmostEqual(interpolate(grid,180,-179),0.6)
        self.assertAlmostEqual(interpolate(grid,-180,-179),0.6)
        self.assertAlmostEqual(interpolate(grid,-177,-177),0)
