import json
import unittest
from io import BytesIO
from zipfile import ZipFile
from PIL import Image
from panbio.figure_style import configure_figures
from panbio import validation_figures as vf

def report(kind,summary,rows):
    return {"status":"Completed","stdout":"","files":{"scientific_report.json":json.dumps(
        {"validation_type":kind,"summary_results":{"":summary},"flat_results":rows}).encode()}}

def sample():
    return {
        "ramalyze":{"status":"Completed","stdout":
            "residue:score%:phi:psi:evaluation:type\n A   2  LEU:85.82:-58.09:-46.24:Favored:General\n A   3  VAL:0.01:89.94:122.95:OUTLIER:Isoleucine or valine\nSUMMARY: 1 Favored, 0 Allowed, 1 Outlier out of 2 residues (altloc A where applicable)\n"},
        "rotalyze":report("rotalyze",dict(num_favored=1,num_allowed=0,num_outliers=0,num_residues=1),[
            dict(chain_id="A",resseq="   2",icode=" ",resname="LEU",altloc="",score=95.0,evaluation="Favored",rotamer_name="mt")]),
        "clashscore":report("clashscore",dict(clashscore=3.0,num_clashes=1),[
            dict(overlap=-0.55,chain_id=" A",resseq="   2",resname="LEU",name="CD1",target_chain_id=" A",target_resseq="   3",target_resname="VAL",target_name="CG1")]),
        "cbetadev":{"status":"Completed","stdout":"pdb:alt:res:chainID:resnum:dev:dihedralNABB:Occ:ALT:\ninput : :leu: A:   2 :  0.304:-101.25:   1.00: :\nSUMMARY: 1 C-beta deviations >= 0.25 Angstrom (Goal: 0)\n"}
    }

class NativeFiguresTests(unittest.TestCase):
    def test_native_metrics_and_missing_values(self):
        rows=vf.metrics([("a.pdb",b"",sample()),("b.pdb",b"",{})])
        self.assertEqual(rows[0]["rama_outlier_pct"],50)
        self.assertEqual(rows[0]["rotamer_favored_pct"],100)
        self.assertEqual(rows[0]["clashscore"],3)
        self.assertEqual(rows[0]["cbeta_outliers"],1)
        self.assertIsNone(rows[1]["clashscore"])
        self.assertIn("did not complete",rows[1]["issues"])
        self.assertEqual(vf.clash_rows(sample())[0]["overlap_A"],.55)

    def test_mismatched_native_summary_is_not_plotted(self):
        x=sample()
        x["ramalyze"]["stdout"]=x["ramalyze"]["stdout"].replace("1 Favored","2 Favored")
        with self.assertRaises(ValueError):
            vf.rama_rows(x)

    def test_publication_zip_with_png_and_csv(self):
        configure_figures(90,80,1,"#184E77",output_format="png")
        zdata=vf.publication_zip([("a.pdb",b"",sample())],[0],settings={"dpi":600})
        with ZipFile(BytesIO(zdata)) as z:
            manifest=json.loads(z.read("manifest.json"))
            self.assertTrue(all(v=="Completed" for v in manifest["sections"].values()),manifest["sections"])
            images=[n for n in z.namelist() if n.endswith(".png")]
            self.assertEqual(len(images),10)
            self.assertIn("validation_summary.csv",z.namelist())
            for n in images:
                with Image.open(BytesIO(z.read(n))) as im:
                    self.assertEqual(im.format,"PNG")
                    self.assertAlmostEqual(im.info["dpi"][0],600,delta=1)
                self.assertIn(n[:-4]+".csv",z.namelist())
