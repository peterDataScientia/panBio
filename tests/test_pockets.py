import unittest
from unittest.mock import patch
from zipfile import ZipFile
from io import BytesIO
from panbio import pockets

class PocketTests(unittest.TestCase):
    def test_submit_contract(self):
        with patch("panbio.pockets.request_json",return_value=(202,{"location":"https://proteins.plus/api/dogsite3_rest/abc"})) as call:
            url,_=pockets.submit("1hck","A",True)
            self.assertEqual(url,"https://proteins.plus/api/dogsite3_rest/abc")
            payload=call.call_args.kwargs["json"]["dogsite3"]
            self.assertEqual(payload["analysisDetail"],"1")
            self.assertEqual(payload["bindingSitePredictionGranularity"],"1")
            self.assertEqual(payload["ligandBias"],"0")
    def test_safe_urls(self):
        for url in ("http://proteins.plus/a","https://evil.example/a","//evil.example/a","https://proteins.plus@evil.example/a"):
            with self.assertRaises(ValueError):pockets.safe_url(url)
    def test_upload_id(self):
        self.assertEqual(pockets.upload_id({"id":"model-1234"}),"model-1234")
        with self.assertRaises(ValueError):pockets.upload_id({"message":"pending"})
    def test_archive(self):
        table=b"name\tvolume\tdrugScore\nP_0\t100.0\t0.5\n"
        meta={"residues":["https://proteins.plus/results/pocket.pdb"],"pockets":[]}
        with patch("panbio.pockets.fetch_file",return_value=b"ATOM"):
            raw=pockets.pocket_archive("1hck","https://proteins.plus/api/dogsite3_rest/abc",meta,table)
        with ZipFile(BytesIO(raw)) as z:
            self.assertIsNone(z.testzip())
            self.assertIn("descriptors.csv",z.namelist())
            self.assertIn("residues/001_pocket.pdb",z.namelist())
            self.assertIn("manifest.json",z.namelist())

class FunctionalRankingTests(unittest.TestCase):
    def test_ranking(self):
        urls=["https://proteins.plus/results/model_P_1_res.pdb","https://proteins.plus/results/model_P_2_res.pdb"]
        table=b"name\tvolume\nP_1\t248.32\nP_2\t222.72\n"
        def residue(n):
            return f"ATOM      1  CA  GLU A{n:4d}       0.000   0.000   0.000  1.00 20.00           C\n".encode()
        def load(url):
            return residue(201) if url==urls[0] else residue(198)+residue(413)+residue(201)
        result=pockets.functional_ranking({"residues":urls},table,["A:198","A:201","A:413"],["A:198","A:413"],loader=load)
        self.assertTrue(result["complete"])
        self.assertEqual(result["rows"][0]["pocket"],"P_2")
        self.assertEqual(result["rows"][0]["functional_rank"],1)
        self.assertEqual(result["rows"][0]["coverage_pct"],100)
        missing=pockets.functional_ranking({"residues":urls[:1]},table,["A:198"],loader=load)
        self.assertFalse(missing["complete"])
        self.assertTrue(all(r["functional_rank"] is None for r in missing["rows"]))
    def test_parameters_json(self):
        import json
        meta={"parameters":{"chain":"all"}}
        with ZipFile(BytesIO(pockets.pocket_archive("model","job",meta,b"name\tvolume\nP_1\t1\n"))) as z:
            self.assertEqual(json.loads(z.read("parameters.json")),{"chain":"all"})
    def test_explicit_ids(self):
        self.assertEqual(pockets.parse_targets("A:198, A:413 A:198"),["A:198","A:413"])
        with self.assertRaises(ValueError):pockets.parse_targets("198")

if __name__=="__main__":
    unittest.main()
