"""Coordinate-derived structural elements, geometry and turn candidates."""
from collections import Counter
from io import StringIO
from math import degrees
import re
import numpy as np
from Bio.PDB import PDBParser, PPBuilder
from Bio.PDB.vectors import calc_dihedral
from .analysis import SS, label

IDEALS = {"I":(-60,-30,-90,0), "II":(-60,120,80,0),
          "I'":(60,30,90,0), "II'":(60,-120,-80,0),
          "VIII":(-60,-30,-120,120)}
EXPLANATIONS = {
    "H":"Alpha helix: DSSP identifies backbone hydrogen bonding consistent with an i to i+4 pattern.",
    "G":"3₁₀ helix: typically an i to i+3 backbone hydrogen-bond pattern.",
    "I":"Pi helix: typically an i to i+5 backbone hydrogen-bond pattern.",
    "P":"Polyproline II-like conformation: extended left-handed backbone; not an alpha helix.",
    "E":"Extended beta strand: sheet relationships depend on actual DSSP bridge partners.",
    "B":"Isolated beta bridge: a local DSSP bridge, not necessarily a complete sheet.",
    "T":"DSSP hydrogen-bonded turn. A geometric beta-turn subtype requires a separate calculation.",
    "S":"DSSP bend: backbone curvature criterion, not proof of a particular beta-turn type.",
    "-":"Unassigned/coil: may be ordered in the supplied structure; not proof of mobility."
}

def elements(rows):
    """Group contiguous equal assignments without joining chains or DSSP gaps."""
    groups=[]
    for r in rows:
        prev=groups[-1][-1] if groups else None
        if prev and (r["chain"],r["segment"],r["code"]) == (prev["chain"],prev["segment"],prev["code"]) and r["index"]==prev["index"]+1:
            groups[-1].append(r)
        else:
            groups.append([r])
    counters=Counter()
    out=[]
    for group in groups:
        first,last=group[0],group[-1]
        code=first["code"]; counters[(first["chain"],code)]+=1
        eid=f'{first["chain"]}:{code}{counters[(first["chain"],code)]}'
        orient=sorted({r["orientation"] for r in group if r["orientation"]})
        out.append(dict(element=eid,chain=first["chain"],code=code,assignment=SS[code],
                        start=first["residue"],end=last["residue"],length=len(group),
                        orientation=", ".join(orient),asa_A2=sum(r["asa_A2"] for r in group),
                        indices=[r["index"] for r in group]))
    return out

def element_bridges(groups, bridges):
    index={i:g["element"] for g in groups for i in g["indices"]}
    counts=Counter()
    for b in bridges:
        if b["a"] not in index or b["b"] not in index:
            continue
        a,c=sorted((index[b["a"]],index[b["b"]]))
        counts[(a,c,b["orientation"])]+=1
    return [dict(element_a=a,element_b=b,orientation=o,bridge_pairs=n)
            for (a,b,o),n in sorted(counts.items())]

def classify_turn(angles):
    matches=[]
    for name, ideal in IDEALS.items():
        errors=[abs((a-b+180)%360-180) for a,b in zip(angles,ideal)]
        if max(errors)<=45 and sum(e>30 for e in errors)<=1:
            matches.append((sum(e*e for e in errors),name))
    return min(matches)[1] if matches else "Unclassified"

def residue_label(res):
    return f'{res.parent.id.strip() or "_"}:{res.id[1]}{res.id[2].strip()}'

def structure_geometry(data, rows):
    model=next(PDBParser(QUIET=True).get_structure("p",StringIO(data.decode("ascii",errors="replace"))).get_models())
    lookup={label(r):r for r in rows}
    geometry=[]; turns=[]
    for pep in PPBuilder().build_peptides(model,aa_only=False):
        angles=pep.get_phi_psi_list()
        labels=[residue_label(r) for r in pep]
        for res,(phi,psi),key in zip(pep,angles,labels):
            if key not in lookup or phi is None or psi is None:
                continue
            r=lookup[key]
            geometry.append(dict(residue=key,aa=r["aa"],assignment=r["assignment"],
                                 phi_deg=round(degrees(phi),3),psi_deg=round(degrees(psi),3),
                                 asa_A2=r["asa_A2"],
                                 CA_B_factor_A2=round(float(res["CA"].bfactor),3) if "CA" in res else None))
        for i in range(len(pep)-3):
            keys=labels[i:i+4]
            if any(k not in lookup for k in keys): continue
            rs=[lookup[k] for k in keys]
            if len({(r["chain"],r["segment"]) for r in rs})!=1: continue
            if any(b["index"]!=a["index"]+1 for a,b in zip(rs,rs[1:])): continue
            if any(r["code"] in "HGIP" for r in rs[1:3]): continue
            if all(r["code"] in "EB" for r in rs[1:3]): continue
            if not all("CA" in r for r in pep[i:i+4]): continue
            distance=float(pep[i]["CA"]-pep[i+3]["CA"])
            if distance>=7: continue
            central=angles[i+1]+angles[i+2]
            if any(x is None for x in central): continue
            vals=tuple(degrees(a) for a in central)
            r1,r2=pep[i+1],pep[i+2]
            omega=None
            if all(a in r1 for a in ("CA","C")) and all(a in r2 for a in ("N","CA")):
                omega=degrees(calc_dihedral(r1["CA"].get_vector(),r1["C"].get_vector(),
                                             r2["N"].get_vector(),r2["CA"].get_vector()))
            kind=("Unclassified (cis peptide)" if abs(omega)<30 else "Unclassified (twisted peptide)") if omega is not None and abs(omega)<=150 else classify_turn(vals)
            turns.append(dict(start=keys[0],end=keys[-1],type=kind,CA_distance_A=round(distance,3),
                              phi_i1=round(vals[0],2),psi_i1=round(vals[1],2),
                              phi_i2=round(vals[2],2),psi_i2=round(vals[3],2),
                              omega_deg=round(omega,2) if omega is not None else None,
                              indices=[r["index"] for r in rs]))
    return geometry, turns

def selection(key):
    chain,res=key.split(":",1)
    m=re.fullmatch(r"(-?\d+)([A-Za-z]?)",res)
    if not m: raise ValueError("Unsupported PDB residue identifier: "+key)
    return dict(chain=" " if chain=="_" else chain,resi=int(m[1]),icode=m[2] or " ")

def coordinate_map(data):
    model=next(PDBParser(QUIET=True).get_structure("p",StringIO(data.decode("ascii",errors="replace"))).get_models())
    return {(residue_label(a.parent),a.name):dict(zip(("x","y","z"),map(float,a.coord)))
            for a in model.get_atoms() if a.parent.id[0]==" "}

def contact_atom(value):
    chain,num,icode,resname,atom=value.split(":")
    return f'{chain.strip() or "_"}:{num}{icode.strip()}',atom
