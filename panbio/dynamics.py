"""Bounded trajectory analysis with explicit units and alignment."""
from pathlib import Path
import tempfile
import numpy as np

MAX_BYTES=200*1024*1024
MAX_ATOMS=100000
MAX_PROTEIN_ATOMS=20000
MAX_FRAMES=500

def mass_weighted_rg(xyz,masses):
    weights=np.asarray(masses,dtype=np.float64)
    weights=weights/weights.sum()
    out=[]
    for frame in xyz:
        center=np.average(frame,axis=0,weights=weights)
        out.append(np.sqrt(np.dot(weights,np.sum((frame-center)**2,axis=1))))
    return np.asarray(out)

def analyse_trajectory(top_bytes,top_ext,traj_bytes,traj_ext,*,stride=1,max_frames=200,secondary=True):
    import mdtraj as md
    if top_ext not in (".pdb",".gro") or traj_ext not in (".xtc",".trr",".dcd"):
        raise ValueError("Use matching PDB/GRO topology and XTC/TRR/DCD trajectory.")
    if not top_bytes or not traj_bytes or len(top_bytes)>15*1024*1024 or len(traj_bytes)>MAX_BYTES:
        raise ValueError("Topology limit 15 MB; trajectory limit 200 MB.")
    if not 1<=max_frames<=MAX_FRAMES or not 1<=stride<=10000:
        raise ValueError("Invalid frame cap or stride.")
    with tempfile.TemporaryDirectory() as tmp:
        top_path=Path(tmp)/("topology"+top_ext); top_path.write_bytes(top_bytes)
        traj_path=Path(tmp)/("trajectory"+traj_ext);traj_path.write_bytes(traj_bytes)
        topology=md.load_topology(str(top_path))
        if topology.n_atoms>MAX_ATOMS: raise ValueError("Topology exceeds 100,000 atoms.")
        first=md.load_frame(str(traj_path),0,top=topology)
        if first.n_atoms!=topology.n_atoms: raise ValueError("Topology/trajectory atom counts differ.")
        del first
        indices=topology.select("protein")
        if not len(indices) or len(indices)>MAX_PROTEIN_ATOMS:
            raise ValueError("Protein selection empty or exceeds 20,000 atoms.")
        parts=[];count=0
        for part in md.iterload(str(traj_path),top=topology,chunk=10,stride=stride,atom_indices=indices):
            part=part[:max_frames-count]
            if part.n_frames:
                parts.append(part);count+=part.n_frames
            if count>=max_frames: break
        if not parts: raise ValueError("No trajectory frames read.")
        traj=md.join(parts,check_topology=True) if len(parts)>1 else parts[0]
    ca=traj.topology.select("name CA")
    if len(ca)<3: raise ValueError("At least three protein C-alpha atoms are required.")
    if not np.isfinite(traj.xyz).all(): raise ValueError("Non-finite coordinates.")
    traj.superpose(traj,frame=0,atom_indices=ca,parallel=False)
    xyz=traj.xyz[:,ca,:].astype(np.float64)
    rmsd=np.sqrt(np.mean(np.sum((xyz-xyz[0])**2,axis=2),axis=1))
    rmsf=np.sqrt(np.mean(np.sum((xyz-xyz.mean(axis=0))**2,axis=2),axis=0))
    masses=np.array([a.element.mass if a.element is not None else 0.0 for a in traj.topology.atoms])
    if np.any(masses<=0): raise ValueError("Unknown atomic masses prevent mass-weighted radius of gyration.")
    rg=mass_weighted_rg(traj.xyz,masses)
    frames=[dict(sampled_frame=i*stride,RMSD_nm=float(rmsd[i]),Rg_nm=float(rg[i])) for i in range(count)]
    if traj_ext in (".xtc",".trr") and np.isfinite(traj.time).all():
        for row,time in zip(frames,traj.time): row["time_ps"]=float(time)
    if secondary:
        ss=md.compute_dssp(traj,simplified=True)
        for row,codes in zip(frames,ss):
            valid=np.isin(codes,["H","E","C"])
            n=int(valid.sum())
            for c,key in (("H","helix_pct"),("E","strand_pct"),("C","coil_pct")):
                row[key]=100*float((codes==c).sum())/n if n else float("nan")
            row["DSSP_assigned_residues"]=n
    residues=[]
    for i,value in zip(ca,rmsf):
        res=traj.topology.atom(int(i)).residue
        residues.append(dict(residue_index=res.index,chain_index=res.chain.index,resSeq=res.resSeq,
                             residue_name=res.name,RMSF_nm=float(value)))
    return dict(frames=frames,residues=residues,n_frames=count,n_protein_atoms=traj.n_atoms,
                n_ca=len(ca),stride=stride,cap_reached=count==max_frames)
