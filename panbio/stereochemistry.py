"""Backbone torsions and empirical Top8000 assessment (first PDB model).

Reference grid data: Richardson Laboratory, CC BY 4.0.
https://github.com/rlabduke/reference_data/tree/7b0c33dd2885380f44c49ede639d84d5e87abad9/Top8000/Top8000_ramachandran_pct_contour_grids
Williams et al. (2018), Protein Science, doi:10.1002/pro.3330.
Classification thresholds and precedence follow mmtbx.validation.ramalyze.
Independent numerical agreement with CCTBX is not yet established.
"""
from functools import lru_cache
from hashlib import sha1
from io import StringIO
from math import degrees, isfinite, floor
import numpy as np
import requests
from Bio.PDB import PDBParser
from Bio.PDB.vectors import calc_dihedral
from Bio.PDB.Polypeptide import is_aa
from .structure import residue_label

REF = "7b0c33dd2885380f44c49ede639d84d5e87abad9"
BASE = f"https://raw.githubusercontent.com/rlabduke/reference_data/{REF}/Top8000/Top8000_ramachandran_pct_contour_grids/"
TABLES = {
    "General": ("general-noGPIVpreP","398b36acb7b128eda0492909089fe18a7293e7b2",0.0005),
    "Gly": ("gly-sym","849897366b864a178e6502c8389537828e0a8015",0.001),
    "Ile/Val": ("ileval-nopreP","be0f452c7948979f882206ca895d4e6795842a2c",0.001),
    "Pre-Pro": ("prepro-noGP","b343f67060213f8f54997065f295ed67e3d4e852",0.001),
    "Trans-Pro": ("transpro","3bad2646d7493b7cd1ee65dd95457f0161dcd49c",0.001),
    "Cis-Pro": ("cispro","0f793232cc65f2fe6c3423798833e3cdafb1b3f0",0.002),
}

def peptide_class(omega):
    if omega is None or not isfinite(omega):
        return "Not assessed"
    a=abs((omega+180)%360-180)
    if a < 30: return "Cis"
    if a > 150: return "Trans"
    return "Twisted"

def rama_category(name, next_name, omega):
    if name=="GLY": return "Gly"
    if name=="PRO":
        if omega is None: return None
        return "Cis-Pro" if abs(omega)<90 else "Trans-Pro"
    if next_name=="PRO": return "Pre-Pro"
    if name in ("ILE","VAL"): return "Ile/Val"
    return "General"

def score_class(category, score):
    if category not in TABLES or score is None or not isfinite(score):
        return "Not assessed"
    if score>=0.02: return "Favored"
    if score>=TABLES[category][2]: return "Allowed"
    return "Outlier"

def parse_grid(raw):
    text=raw.decode("ascii")
    grid=np.zeros((180,180),dtype=float)
    seen=set()
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"): continue
        x,y,v=map(float,line.split())
        i,j=(x+179)/2,(y+179)/2
        if not (i.is_integer() and j.is_integer() and 0<=i<180 and 0<=j<180 and 0<=v<=1):
            raise ValueError("Unexpected Top8000 grid record")
        key=int(i),int(j)
        if key in seen: raise ValueError("Duplicate grid coordinate")
        seen.add(key)
        grid[key]=v
    if not seen or grid.max()<=0: raise ValueError("Empty reference grid")
    grid.setflags(write=False)
    return grid

@lru_cache(maxsize=6)
def reference_grid(category):
    suffix,digest,_=TABLES[category]
    response=requests.get(BASE+"rama8000-"+suffix+".data",timeout=20)
    response.raise_for_status()
    raw=response.content
    if sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()!=digest:
        raise ValueError("Reference grid Git blob checksum mismatch")
    return parse_grid(raw)

def interpolate(grid, phi, psi):
    # Periodic bilinear interpolation of the 2-degree bin-centred grid.
    x,y=((v+179)/2 for v in (phi,psi))
    i,j=floor(x),floor(y)
    u,w=x-i,y-j
    return float((1-u)*(1-w)*grid[i%180,j%180]+u*(1-w)*grid[(i+1)%180,j%180]+
                 (1-u)*w*grid[i%180,(j+1)%180]+u*w*grid[(i+1)%180,(j+1)%180])

def atom(res,name):
    if res is None or res.is_disordered()==2 or name not in res: return None
    a=res[name]
    if a.is_disordered() or a.get_altloc().strip() or not np.all(np.isfinite(a.coord)): return None
    return a

def connected(left,right):
    c,n=atom(left,"C"),atom(right,"N")
    return c is not None and n is not None and 0.9<float(c-n)<1.8

def dihedral(*atoms):
    if any(a is None for a in atoms): return None
    xyz=np.array([a.coord for a in atoms],dtype=float)
    b=np.diff(xyz,axis=0)
    if min(np.linalg.norm(np.cross(b[0],b[1])),np.linalg.norm(np.cross(b[1],b[2])))<1e-8:
        return None
    v=degrees(calc_dihedral(*(a.get_vector() for a in atoms)))
    return float(v) if isfinite(v) else None

def pdb_segments(data):
    """Respect explicit first-model TER records, even if chain IDs are reused."""
    segments, ambiguous = {}, set()
    segment=0
    seen_model=False
    for line in data.decode("ascii",errors="replace").splitlines():
        record=line[:6].strip()
        if record=="MODEL":
            if seen_model: break
            seen_model=True
        elif record=="ENDMDL": break
        elif record=="TER": segment+=1
        elif record=="ATOM" and len(line)>=27:
            try:
                key=f'{line[21].strip() or "_"}:{int(line[22:26])}{line[26].strip()}'
            except ValueError:
                continue
            if key in segments and segments[key]!=segment: ambiguous.add(key)
            segments[key]=segment
    return segments,ambiguous

def backbone_records(data):
    model=next(PDBParser(QUIET=True).get_structure("protein",StringIO(data.decode("ascii",errors="replace"))).get_models())
    records=[]
    segments,ambiguous=pdb_segments(data)
    def linked(left,right):
        a,b=residue_label(left),residue_label(right)
        return (a in segments and b in segments and a not in ambiguous and b not in ambiguous
                and segments[a]==segments[b] and connected(left,right))
    for chain in model:
        residues=list(chain)
        for i,res in enumerate(residues):
            if not is_aa(res,standard=True) or res.id[0]!=" ": continue
            prev=residues[i-1] if i else None
            nxt=residues[i+1] if i+1<len(residues) else None
            if prev is not None and (not is_aa(prev,standard=True) or prev.id[0]!=" " or not linked(prev,res)): prev=None
            if nxt is not None and (not is_aa(nxt,standard=True) or nxt.id[0]!=" " or not linked(res,nxt)): nxt=None
            n,ca,c=(atom(res,k) for k in ("N","CA","C")) if residue_label(res) not in ambiguous else (None,None,None)
            phi=dihedral(atom(prev,"C"),n,ca,c)
            psi=dihedral(n,ca,c,atom(nxt,"N"))
            omega=dihedral(atom(prev,"CA"),atom(prev,"C"),n,ca)
            category=rama_category(res.resname,nxt.resname if nxt is not None else None,omega) if phi is not None and psi is not None else None
            records.append(dict(residue=residue_label(res),chain=chain.id.strip() or "_",aa=res.resname,
                                preceding_residue=residue_label(prev) if prev is not None else None,
                                following_residue=residue_label(nxt) if nxt is not None else None,
                                phi_deg=phi,psi_deg=psi,omega_in_deg=omega,
                                peptide_class=peptide_class(omega),rama_category=category))
    return records

def torsion_atoms(record, kind):
    key=record["residue"]
    prev,nxt=record["preceding_residue"],record["following_residue"]
    if kind=="phi" and record["phi_deg"] is not None:
        return [(prev,"C"),(key,"N"),(key,"CA"),(key,"C")]
    if kind=="psi" and record["psi_deg"] is not None:
        return [(key,"N"),(key,"CA"),(key,"C"),(nxt,"N")]
    if kind=="omega" and record["omega_in_deg"] is not None:
        return [(prev,"CA"),(prev,"C"),(key,"N"),(key,"CA")]
    return []

def assess(records,grids):
    out=[]
    for r in records:
        category=r["rama_category"]
        score=interpolate(grids[category],r["phi_deg"],r["psi_deg"]) if category in grids else None
        out.append(dict(r,rama_score=score,rama_class=score_class(category,score)))
    return out

def reference_svg(category,grid,rows):
    from .plots import start
    from .svg import esc
    p=start(650,650,"PanBio | "+category+" Ramachandran","Top8000 grid cells; points scored by periodic bilinear interpolation.")
    l,t,s=85,75,510
    colors={"Favored":"#85bda0","Allowed":"#dceee2","Outlier":"#ffffff"}
    # Render empirical grid as run-length SVG rectangles, not artificial contours.
    for j in range(180):
        i=0
        while i<180:
            kind=score_class(category,float(grid[i,j]))
            k=i+1
            while k<180 and score_class(category,float(grid[k,j]))==kind: k+=1
            if kind!="Outlier":
                p.append(f'<rect x="{l+i*s/180:.4f}" y="{t+(179-j)*s/180:.4f}" width="{(k-i)*s/180:.4f}" height="{s/180:.4f}" fill="{colors[kind]}"/>')
            i=k
    for v in range(-180,181,60):
        x=l+(v+180)/360*s;y=t+(180-v)/360*s
        p.append(f'<path d="M{x} {t} V{t+s} M{l} {y} H{l+s}" stroke="#9aa8b5" stroke-opacity=".35" fill="none"/><text x="{x}" y="{t+s+17}" font-size="11" text-anchor="middle">{v}</text><text x="{l-10}" y="{y+4}" font-size="11" text-anchor="end">{v}</text>')
    for r in rows:
        if r["rama_category"]!=category: continue
        x=l+(r["phi_deg"]+180)/360*s;y=t+(180-r["psi_deg"])/360*s
        col="#b42318" if r["rama_class"]=="Outlier" else "#174c82"
        p.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3" fill="{col}"><title>{esc(r["residue"]+" "+r["rama_class"])}</title></circle>')
    p.append(f'<rect x="{l}" y="{t}" width="{s}" height="{s}" fill="none" stroke="#263747"/><text x="{l+s/2}" y="630" font-size="14" text-anchor="middle">Phi (degrees)</text><text transform="translate(23 {t+s/2}) rotate(-90)" font-size="14" text-anchor="middle">Psi (degrees)</text></g></svg>')
    return "".join(p)
