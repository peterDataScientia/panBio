import tempfile
from pathlib import Path
import unittest
import numpy as np
import mdtraj as md
from panbio.dynamics import analyse_trajectory, mass_weighted_rg

class TestDynamics(unittest.TestCase):
    def test_mass_weighted_center(self):
        xyz=np.array([[[0.,0.,0.],[2.,0.,0.]]])
        self.assertAlmostEqual(mass_weighted_rg(xyz,[1.,3.])[0],np.sqrt(.75))
    def test_rigid_translation(self):
        topology=md.Topology(); chain=topology.add_chain()
        for i in range(3):
            res=topology.add_residue("ALA",chain,resSeq=i+1)
            topology.add_atom("CA",md.element.carbon,res)
        base=np.array([[0,0,0],[0.3,0,0],[0,0.4,0]],dtype=np.float32)
        traj=md.Trajectory(np.stack([base,base+1]),topology)
        with tempfile.TemporaryDirectory() as tmp:
            top=Path(tmp)/"top.pdb"; dcd=Path(tmp)/"traj.dcd"
            traj[0].save_pdb(str(top));traj.save_dcd(str(dcd))
            result=analyse_trajectory(top.read_bytes(),".pdb",dcd.read_bytes(),".dcd",secondary=False)
        self.assertEqual(result["n_frames"],2)
        self.assertEqual(result["n_ca"],3)
        self.assertLess(max(r["RMSD_nm"] for r in result["frames"]),1e-4)
        self.assertLess(max(r["RMSF_nm"] for r in result["residues"]),1e-4)

if __name__=="__main__":unittest.main()
