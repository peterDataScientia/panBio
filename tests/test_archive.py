import unittest
import json
from io import BytesIO
from zipfile import ZipFile
from unittest.mock import patch
from panbio.archive import Archive, archive_name, structure_zip, trajectory_zip, annotation_field

class ArchiveTests(unittest.TestCase):
    def test_manifest_and_error_reporting(self):
        a=Archive({"source":"example"})
        a.put("input/original.pdb",b"ATOM")
        a.table("empty.csv",[])
        def fail():
            raise ValueError("reference unavailable")
        a.section("reference",fail)
        with ZipFile(BytesIO(a.finish())) as z:
            self.assertIsNone(z.testzip())
            self.assertEqual(z.read("input/original.pdb"),b"ATOM")
            m=json.loads(z.read("manifest.json"))
            self.assertEqual(m["sections"]["empty.csv"],"No records")
            self.assertIn("Incomplete:",m["sections"]["reference"])
            self.assertEqual(len(m["files"]),1)

    def test_annotation_provenance(self):
        data=b"EXPDTA    THEORETICAL MODEL (SWISS-MODEL SERVER)"
        self.assertEqual(annotation_field(data,[{"CA_B_factor_A2":0.8}])[0],"CA_local_quality_score")
        self.assertEqual(annotation_field(b"",[{"CA_B_factor_A2":0.8}])[0],"CA_coordinate_file_annotation")
        self.assertEqual(annotation_field(b"EXPDTA    X-RAY DIFFRACTION",[{"CA_B_factor_A2":20}])[0],"CA_B_factor_A2")

    def test_safe_filename(self):
        self.assertNotIn("/",archive_name("../../model.pdb"))
        self.assertTrue(archive_name("model.pdb").endswith("_PanBio.zip"))

    def test_md_archive(self):
        from panbio.figure_style import configure_figures
        configure_figures(130,100,1,"#184E77",output_format="png")
        try:
            result={"stride":1,"n_frames":2,"cap_reached":False,
                    "frames":[{"sampled_frame":0,"RMSD_nm":0,"Rg_nm":1.2},
                              {"sampled_frame":1,"RMSD_nm":0.1,"Rg_nm":1.3}],
                    "residues":[{"residue_index":0,"RMSF_nm":0.05}]}
            data=trajectory_zip("top.pdb","traj.xtc",result,settings={"dpi":600})
            with ZipFile(BytesIO(data)) as z:
                self.assertIsNone(z.testzip())
                for name in ("RMSD_nm.png","Rg_nm.png","RMSF_nm.png"):
                    self.assertTrue(z.read(name).startswith(b"\x89PNG"))
                self.assertIn("trajectory_frames.csv",z.namelist())
                self.assertIn("trajectory_rmsf.csv",z.namelist())
                self.assertEqual(json.loads(z.read("manifest.json"))["sections"]["MD figures"],"Completed")
        finally:
            configure_figures(130,100,1,"#184E77")

if __name__=="__main__":
    unittest.main()
