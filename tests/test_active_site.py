import unittest
from io import BytesIO
from zipfile import ZipFile
from panbio.active_site import analyze_site, parse_residue_selection
from panbio.comparison import compare, comparison_zip

def pdb():
    rows=[]
    atoms=[("CA","GLU",1,(0,0,0),"C"),("OE1","GLU",1,(1,0,0),"O"),
           ("CA","GLN",2,(0,4,0),"C"),("NE2","GLN",2,(3.8,0,0),"N"),
           ("CA","ARG",3,(0,0,4),"C"),("NH1","ARG",3,(1,0,3),"N")]
    for i,(a,r,n,(x,y,z),e) in enumerate(atoms,1):
        rows.append(f"ATOM  {i:5d} {a:>4s} {r} A{n:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {e:>2s}  ")
    return ("\n".join(rows)+"\nEND\n").encode()

class ActiveSiteTests(unittest.TestCase):
    def test_network(self):
        r=compare([("a",pdb(),"A"),("b",pdb(),"A")])
        site=analyze_site(r,["A:1","A:2","A:3"])
        self.assertEqual(len(site["common_CA"]),3)
        self.assertAlmostEqual(site["rmsd"][1]["local_refit_site_RMSD_A"],0,places=6)
        hb=[x for x in site["interactions"] if x["type"]=="H-bond screen"]
        self.assertTrue(hb)
        self.assertTrue(all(x["DHA_deg"] is None and x["status"]=="Distance-only candidate" for x in hb))
        self.assertTrue(any(x["type"]=="Salt bridge candidate" for x in site["interactions"]))
        with ZipFile(BytesIO(comparison_zip(r,[],{},network=site))) as z:
            self.assertIsNone(z.testzip())
            self.assertIn("active_site/interactions.csv",z.namelist())
            self.assertIn("active_site/rmsd.csv",z.namelist())

class BulkSelectionTests(unittest.TestCase):
    def test_mixed_delimiters_and_duplicates(self):
        self.assertEqual(parse_residue_selection("106, A:198; 106\n201 339",["A:106","A:198","A:201","A:339"]),["A:106","A:198","A:201","A:339"])
    def test_invalid_and_ambiguous(self):
        for value in ("999","106"):
            with self.assertRaises(ValueError):
                parse_residue_selection(value,["A:106","B:106"])
    def test_insertion_code(self):
        self.assertEqual(parse_residue_selection("198A",["A:198A"]),["A:198A"])
    def test_limit(self):
        ids=[f"A:{i}" for i in range(31)]
        with self.assertRaises(ValueError):
            parse_residue_selection(",".join(ids),ids)

if __name__=="__main__":
    unittest.main()
