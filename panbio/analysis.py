"""Coordinate-derived annotations; no fabricated fallback data."""
from pathlib import Path
import os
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

def dssp_info():
    """Inspect the installed executable, not the OS or assumed package version."""
    exe = shutil.which("mkdssp") or shutil.which("dssp")
    if not exe:
        raise RuntimeError("DSSP executable not found; install DSSP using packages.txt or Docker.")
    version = subprocess.run([exe, "--version"], capture_output=True, text=True, timeout=15)
    help_result = subprocess.run([exe, "--help"], capture_output=True, text=True, timeout=15)
    version_text = (version.stdout + "\n" + version.stderr).strip()
    help_text = help_result.stdout + "\n" + help_result.stderr
    match = re.search(r"\b(\d+)\.\d+(?:\.\d+)?\b", version_text)
    major = int(match.group(1)) if match else None
    options = set(re.findall(r"(?<![\w-])--[a-z][a-z0-9-]*", help_text))
    return exe, version_text.splitlines()[0] if match else "version unknown", major, options


def dssp_compatible_pdb(pdb_bytes):
    """Prepare a private coordinate-only PDB for legacy theoretical models.

    DSSP does not need experimental metadata for backbone assignments.
    Preserve all coordinate, model and connectivity records byte-for-byte;
    retain the unmodified uploaded PDB separately in the application.
    """
    lines = pdb_bytes.splitlines(keepends=True)
    theoretical = any(
        line.startswith(b"EXPDTA") and b"THEORETICAL MODEL" in line.upper()
        for line in lines
    )
    if theoretical:
        keep = {b"ATOM", b"HETATM", b"ANISOU", b"TER", b"MODEL", b"ENDMDL",
                b"CONECT", b"SSBOND", b"LINK", b"CRYST1", b"ORIGX1", b"ORIGX2",
                b"ORIGX3", b"SCALE1", b"SCALE2", b"SCALE3"}
        records = [line.rstrip(b"\r\n") for line in lines if line[:6].strip() in keep]
        if not any(line.startswith(b"ATOM  ") for line in records):
            raise ValueError("Theoretical model has no ATOM records.")
        return (b"HEADER    THEORETICAL MODEL\n" + b"\n".join(records) + b"\nEND\n")
    return pdb_bytes if pdb_bytes.startswith(b"HEADER") else b"HEADER    PANBIO INPUT\n" + pdb_bytes


def run_dssp(pdb_bytes, *, force_ccd=False):
    exe, version, major, options = dssp_info()
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp)/"input.pdb"
        out = Path(tmp)/"output.dssp"
        src.write_bytes(dssp_compatible_pdb(pdb_bytes))
        # DSSP 4 chooses classic output from the .dssp extension even if
        # --output-format is absent. DSSP 2/3 use explicit input/output flags.
        legacy = major is not None and major < 4
        fmt = ["--output-format=dssp"] if not legacy and "--output-format" in options else []
        attempts = []
        def execute(extra=(), env=None):
            out.unlink(missing_ok=True)
            io = ["-i", str(src), "-o", str(out)] if legacy else [str(src), str(out)]
            command = [exe, *fmt, *extra, *io]
            p = subprocess.run(command, capture_output=True, text=True, timeout=120,
                               env=env, cwd=tmp)
            attempts.append((" ".join(command[1:]), (p.stderr or p.stdout or "").strip()))
            return p

        def failed(p):
            return p.returncode != 0 or not out.is_file() or out.stat().st_size == 0

        def unknown_option(p):
            return any(x in (p.stderr + "\n" + p.stdout).lower() for x in
                       ("unknown option", "unrecognized option", "unrecognised option", "invalid option"))

        p = None if force_ccd else execute()
        if p is not None and failed(p) and unknown_option(p) and fmt:
            fmt = []
            p = execute()
        dictionary_error = p is not None and failed(p) and any(
            x in (p.stderr + "\n" + p.stdout).lower() for x in
            ("unknown compound", "missing compound information", "compound factory",
             "data sources is found", "components.cif", "retrieve compound information",
             "chemical component", "compound definition"))
        if force_ccd or dictionary_error:
            if legacy:
                raise RuntimeError(f"DSSP {version}: CCD recovery requires DSSP 4.")
            from .ccd import write_components
            ccd = Path(tmp)/"components.cif"
            try:
                write_components(pdb_bytes, ccd)
            except Exception as e:
                raise RuntimeError(f"DSSP {version}: official RCSB CCD retrieval failed: {e}") from e
            # Older DSSP 4 releases lack --components. Use the libcifpp
            # resource directory and private working directory instead.
            env = dict(os.environ, LIBCIFPP_DATA_DIR=tmp)
            extra = ["--components", str(ccd)] if "--components" in options else []
            p = execute(extra, env)
            if failed(p) and unknown_option(p) and extra:
                p = execute(env=env)
            if failed(p) and unknown_option(p) and fmt:
                fmt = []
                p = execute(env=env)
        if failed(p):
            detail = "\n".join(f"{cmd}: {msg[-700:] or 'no output'}" for cmd, msg in attempts)
            raise RuntimeError(f"DSSP failed ({version}).\n{detail}\n"
                               "Check the installed DSSP and libcifpp dictionary; no annotations were substituted.")
        raw = out.read_text(errors="replace")
    return (*parse_dssp(raw), raw)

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
