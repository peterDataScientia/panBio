import unittest
from unittest.mock import patch
from io import BytesIO
from zipfile import ZipFile
from panbio import molprobity

class BatchTests(unittest.TestCase):
    def test_four_models_and_failure_isolation(self):
        report={"rotalyze":{"status":"Completed","stdout":"report","stderr":"","files":{}}}
        progress=[]
        inputs=[("same.pdb",b"first"),("bad.pdb",b"bad"),("same.pdb",b"third"),("fourth.pdb",b"fourth")]
        with patch.object(molprobity,"validate",side_effect=[report,ValueError("bad PDB"),report,report]) as run:
            batch=molprobity.validate_batch(inputs,["rotalyze"],progress=lambda *a:progress.append(a))
        self.assertEqual(run.call_count,4)
        self.assertEqual([x[2]["rotalyze"]["status"] for x in batch],["Completed","Failed","Completed","Completed"])
        self.assertEqual(progress[-1],(4,4,"fourth.pdb"))
        with ZipFile(BytesIO(molprobity.batch_validation_zip(batch))) as z:
            names=[n for n in z.namelist() if n.startswith("models/")]
            self.assertEqual(len(set(names)),4)
            self.assertIn("Failed",z.read("batch_status.csv").decode())
            with ZipFile(BytesIO(z.read(names[2]))) as inner:
                self.assertEqual(inner.read("input/original.pdb"),b"third")

    def test_batch_limits(self):
        with self.assertRaises(ValueError):
            molprobity.validate_batch([("x",b"x")]*21,["rotalyze"])
        with self.assertRaises(ValueError):
            molprobity.validate_batch([],["rotalyze"])
        with patch.object(molprobity,"MAX_BATCH_BYTES",1):
            with self.assertRaises(ValueError):
                molprobity.validate_batch([("x",b"xx")],["rotalyze"])
