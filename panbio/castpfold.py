"""CASTpFold integration using the external castpfoldpy CLI.
No predictions are fabricated; raw server artifacts are preserved.
"""
import io
import math
import re
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path
import pandas as pd

MAX_INPUT = 2 * 1024 * 1024
MAX_OUTPUT = 100 * 1024 * 1024

def parse_pockets(raw, geometry):
    """Read fixed PDB columns and the documented pocket ID after column 66."""
    groups = {}
    for line in raw.decode("ascii").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        pid = int(line[66:].split()[0])
        residue = f"{line[21].strip() or '_'}:{int(line[22:26])}{line[26].strip()}"
        xyz = tuple(float(line[i:i+8]) for i in (30, 38, 46))
        if not all(math.isfinite(x) for x in xyz):
            raise ValueError("Non-finite pocket coordinates")
        group = groups.setdefault(pid, {"residues": set(), "atoms": [], "xyz": []})
        group["residues"].add(residue)
        group["atoms"].append(line[:66])
        group["xyz"].append(xyz)
    table = pd.read_csv(io.BytesIO(geometry), sep=r"\s+")
    required = {"ID", "Area_sa", "Area_ms", "Vol_sa", "Vol_ms", "N_mth"}
    if not required <= set(table.columns) or table["ID"].duplicated().any():
        raise ValueError("Invalid CASTpFold geometry table")
    if not groups or not set(groups) <= set(table["ID"]):
        raise ValueError("Pocket atoms do not match geometry IDs")
    return table, groups

def rank_pockets(groups, targets, essential):
    targets, essential = set(targets), set(essential)
    if not targets or not essential <= targets:
        raise ValueError("Essential residues must be a subset of targets")
    rows = []
    for pid, group in groups.items():
        ids = group["residues"]
        rows.append(dict(pocket=pid, essential_hits=len(ids & essential),
                         target_hits=len(ids & targets),
                         coverage_pct=100*len(ids & targets)/len(targets),
                         jaccard_pct=100*len(ids & targets)/len(ids | targets),
                         matched=";".join(sorted(ids & targets))))
    return pd.DataFrame(rows).sort_values(
        ["essential_hits", "target_hits", "pocket"],
        ascending=[False, False, True])

def grid(group, padding=5.0):
    """Bounding box of pocket-lining atoms, not a validated docking box."""
    xyz = list(zip(*group["xyz"]))
    bounds = [(min(a), max(a)) for a in xyz]
    return dict(zip(("center_x","center_y","center_z","size_x","size_y","size_z"),
                    [(a+b)/2 for a,b in bounds]+[b-a+2*padding for a,b in bounds]))

def predict(data, radius=1.4):
    if not 0.5 <= radius <= 3.0:
        raise ValueError("Probe radius outside supported UI range")
    if len(data)>MAX_INPUT or not any(l.startswith(b"ATOM  ") for l in data.splitlines()):
        raise ValueError("Supply a PDB with ATOM records, at most 2 MiB")
    exe = shutil.which("castpfoldpy")
    if not exe:
        raise RuntimeError("Install the optional castpfoldpy package first")
    with tempfile.TemporaryDirectory(prefix="panbio_castp_") as tmp:
        root = Path(tmp)
        pdb = root/"structure.pdb"
        pdb.write_bytes(data)
        out = root/"results"
        out.mkdir()
        proc = subprocess.run([exe,"--submit-download","-p",str(pdb),"-d",str(out),
                               "--radius",str(radius),"--pocket","--wait","30",
                               "--extra-wait","30","--retries","10"],
                              capture_output=True,text=True,timeout=900)
        if proc.returncode:
            raise RuntimeError("CASTpFold client failed: "+(proc.stderr or proc.stdout)[-1500:])
        files = list(out.rglob("*.poc"))
        if len(files)!=1:
            raise ValueError("Expected one downloaded .poc result")
        poc = files[0]
        geo = poc.with_suffix(".pocInfo")
        table, groups = parse_pockets(poc.read_bytes(),geo.read_bytes())
        archive = io.BytesIO()
        total = 0
        with zipfile.ZipFile(archive,"w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(poc.parent.iterdir()):
                if f.is_file() and not f.is_symlink():
                    total += f.stat().st_size
                    if total > MAX_OUTPUT:
                        raise ValueError("CASTpFold output exceeds limit")
                    z.writestr(f.name,f.read_bytes())
        return table, groups, archive.getvalue()
