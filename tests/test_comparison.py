import unittest
import numpy as np
from io import BytesIO
from zipfile import ZipFile
from panbio.comparison import rigid_fit, compare, site_distances, comparison_zip

def pdb(coords, start=1):
    lines=[]
    for i,(xyz,aa) in enumerate(zip(coords,["ALA","GLY","SER","VAL"]),1):
        x,y,z=xyz
        lines.append(f"ATOM  {i:5d}  CA  {aa} A{start+i-1:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           C  ")
    return ("\n".join(lines)+"\nEND\n").encode()

class ComparisonTests(unittest.TestCase):
    def test_rigid_fit(self):
        x=np.array([[0,0,0],[2,0,0],[0,3,0],[0,0,4]],float)
        y=x@np.array([[0,1,0],[-1,0,0],[0,0,1]])+[7,3,-4]
        rot,shift,rms,delta=rigid_fit(x,y)
        self.assertAlmostEqual(rms,0,places=10)
        self.assertAlmostEqual(np.linalg.det(rot),1)
        np.testing.assert_allclose(y@rot+shift,x,atol=1e-10)
    def test_reflection_not_allowed(self):
        x=np.array([[0,0,0],[2,0,0],[0,3,0],[0,0,4]],float)
        y=x*[-1,1,1]
        rot,_,rms,_=rigid_fit(x,y)
        self.assertAlmostEqual(np.linalg.det(rot),1)
        self.assertGreater(rms,0.1)
    def test_compare_numbering_and_site(self):
        x=np.array([[0,0,0],[2,0,0],[0,3,0],[0,0,4]],float)
        r=compare([("ref",pdb(x),"A"),("mobile",pdb(x+7,11),"A")])
        self.assertEqual(r["summary"][1]["common_CA"],4)
        self.assertAlmostEqual(r["pairs"][0]["RMSD_A"],0,places=10)
        site=site_distances(r,"A:1","CA","A:2","CA")
        self.assertEqual(site[1]["residue_a"],"A:11")
        self.assertAlmostEqual(site[1]["distance_A"],2)
        self.assertIsNone(site_distances(r,"A:1","CB","A:2","CA")[1]["distance_A"])
        with ZipFile(BytesIO(comparison_zip(r,site,{}))) as z:
            self.assertIsNone(z.testzip())
            self.assertIn("pairs.csv",z.namelist())
            self.assertIn("aligned/model_02.pdb",z.namelist())
            self.assertIn("site_distances.csv",z.namelist())
    def test_collinear_rejected(self):
        x=np.array([[0,0,0],[1,0,0],[2,0,0]],float)
        with self.assertRaises(ValueError): rigid_fit(x,x)

if __name__=="__main__":
    unittest.main()
