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

if __name__=="__main__":
    unittest.main()
