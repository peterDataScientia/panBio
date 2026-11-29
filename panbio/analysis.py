"""Coordinate-derived annotations; no fabricated fallback data."""
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from Bio.PDB import PDBParser, NeighborSearch

SS = {"H":"Alpha helix","G":"3₁₀ helix","I":"Pi helix","P":"PPII helix","E":"Beta strand","B":"Isolated beta bridge","T":"DSSP hydrogen-bonded turn","S":"Bend","-":"Unassigned / coil"}
COLORS = {"H":"#bd433c","G":"#e07858","I":"#a54982","P":"#9659ad","E":"#3279b9","B":"#8472ac","T":"#24856d","S":"#bd8828","-":"#7b8794"}

def parse_dssp(text):
    rows, links, bonds = [], {}, {}
    started = False
    segment = 0
    for line in text.splitlines():
        if not started:
            started = line.lstrip().startswith("#  RESIDUE") or bool(re.match(r"\s*#\s+RESIDUE", line))
            continue
        if not line.strip(): continue
        if len(line) < 17: raise ValueError("Malformed DSSP residue line")
        if line[13] == "!":
            segment += 1
            continue
        if len(line) < 83: raise ValueError("Truncated DSSP residue line")
        idx = int(line[:5])
        code = line[16].strip() or "-"
        if code not in SS: raise ValueError("Unsupported DSSP code: "+code)
        aa = line[13]
        r = dict(index=idx, chain=line[11].strip() or "_", residue=line[5:11].strip(), aa="C" if aa.islower() else aa, code=code, assignment=SS[code], segment=segment, sheet=line[33].strip(), asa_A2=int(line[34:38]), orientation="")
        rows.append(r)
        for bridge_label, field in zip(line[23:25], (line[25:29],line[29:33])):
            partner=int(field.strip() or "0")
            if partner and bridge_label.isalpha():
                key=tuple(sorted((idx,partner)))
                orientation="parallel" if bridge_label.islower() else "antiparallel"
                if key in links and links[key] != orientation: raise ValueError("Conflicting DSSP bridge labels")
                links[key]=orientation
        # First and second N-H --> O pairs are donor-side entries.
        for field in (line[38:50],line[61:72]):
            # Classic fixed columns: offset and energy separated by comma.
            m=re.fullmatch(r"\s*(-?\d+)\s*,\s*(-?\d+(?:\.\d+)?)\s*",field)
            if m:
                offset,energy=int(m[1]),float(m[2])
                if offset and energy < -0.5:
                    bonds[(idx,idx+offset)] = energy
    if not rows: raise ValueError("No residues in DSSP output")
    lookup={r["index"]:r for r in rows}
    if len(lookup)!=len(rows): raise ValueError("Duplicate DSSP indices")
    orientation_sets={k:set() for k in lookup}
    bridges=[]
    for (a,b),o in sorted(links.items()):
        if a not in lookup or b not in lookup: continue
        orientation_sets[a].add(o);orientation_sets[b].add(o)
        bridges.append(dict(a=a,b=b,residue_a=label(lookup[a]),residue_b=label(lookup[b]),orientation=o))
    for r in rows:
        s=orientation_sets[r["index"]]
        r["orientation"]="mixed" if len(s)>1 else next(iter(s),"")
    hb=[dict(donor=label(lookup[a]),acceptor=label(lookup[b]),dssp_energy_kcal_mol=e) for (a,b),e in sorted(bonds.items()) if a in lookup and b in lookup]
    return rows,bridges,hb

def label(r):
    return f'{r["chain"]}:{r["residue"]}'

def run_dssp(pdb_bytes, *, force_ccd=False):
    exe=shutil.which("mkdssp")
    if not exe: raise RuntimeError("mkdssp 4 is required; see README or Docker instructions.")
    with tempfile.TemporaryDirectory() as tmp:
        src=Path(tmp)/"input.pdb"; out=Path(tmp)/"output.dssp"
        src.write_bytes(pdb_bytes if pdb_bytes.startswith(b"HEADER") else b"HEADER    PANBIO INPUT\n"+pdb_bytes)
        args=[exe,"--output-format=dssp"]
        def execute(extra):
            out.unlink(missing_ok=True)
            return subprocess.run(args+extra+[str(src),str(out)],capture_output=True,text=True,timeout=120)
        p=None if force_ccd else execute([])
        dictionary_error=p is not None and (p.returncode or not out.exists()) and any(x in p.stderr.lower() for x in ("unknown compound","missing compound information","compound factory","data sources is found","components.cif","retrieve compound information"))
        if force_ccd or dictionary_error:
            from .ccd import write_components
            ccd=Path(tmp)/"components.cif"
            try:
                write_components(pdb_bytes,ccd)
            except Exception as e:
                raise RuntimeError("DSSP chemical dictionary unavailable. Official RCSB CCD retrieval failed: "+str(e)) from e
            p=execute(["--components",str(ccd)])
        if p.returncode or not out.exists():
            raise RuntimeError("DSSP failed: "+p.stderr[-1500:])
        raw=out.read_text(errors="replace")
    return (*parse_dssp(raw),raw)

POS={"LYS":{"NZ"},"ARG":{"NH1","NH2","NE"}}
NEG={"ASP":{"OD1","OD2"},"GLU":{"OE1","OE2"}}
NONPOLAR={"ALA","VAL","LEU","ILE","MET","PHE","TRP","PRO"}
def contact_screen(pdb_bytes):
    from io import StringIO
    structure=PDBParser(QUIET=True).get_structure("protein",StringIO(pdb_bytes.decode("ascii",errors="replace")))
    model=next(structure.get_models())
    atoms=[a for a in model.get_atoms() if a.parent.id[0]==" " and a.element!="H"]
    if not atoms: return []
    if len(atoms)>60000: raise ValueError("Contact screen limited to 60,000 atoms")
    def key(a):
        r=a.parent
        return (r.parent.id,r.id[1],r.id[2],r.resname,a.name)
    def charged(a,table): return a.name in table.get(a.parent.resname,set())
    def nonpolar(a): return a.parent.resname in NONPOLAR and a.element=="C" and a.name not in {"CA","C"}
    result=[]
    for a,b in NeighborSearch(atoms).search_all(4.5,level="A"):
        if a.parent is b.parent: continue
        d=float(a-b); kind=None
        if d<=4.0 and ((charged(a,POS) and charged(b,NEG)) or (charged(b,POS) and charged(a,NEG))): kind="Candidate salt bridge"
        elif d<=2.3 and a.parent.resname==b.parent.resname=="CYS" and a.name==b.name=="SG": kind="Candidate disulfide"
        elif nonpolar(a) and nonpolar(b): kind="Nonpolar carbon contact"
        if kind:
            result.append(dict(type=kind,atom_a=":".join(map(str,key(a))),atom_b=":".join(map(str,key(b))),distance_A=round(d,3)))
    return sorted(result,key=lambda r:(r["type"],r["distance_A"],r["atom_a"],r["atom_b"]))
