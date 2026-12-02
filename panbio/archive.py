"""Self-contained result archives; no fabricated results or silent omissions."""
from io import BytesIO, StringIO
import csv
import json
import re
from zipfile import ZipFile, ZIP_DEFLATED
from collections import Counter
from .analysis import contact_screen, SS
from .structure import elements, element_bridges, structure_geometry
from .stereochemistry import backbone_records, reference_grid, assess, reference_svg, TABLES, REF
from .plots import topology_svg, sheet_svg, rama_svg, xy_svg
from .svg import sequence_svg, bridge_svg
from . import __version__


def annotation_field(data, geometry):
    metadata = [l.upper() for l in data.splitlines() if l[:6].strip() not in (b"ATOM", b"HETATM")]
    swiss = any(b"SWISS-MODEL" in l for l in metadata)
    theoretical = any(l.startswith(b"EXPDTA") and b"THEORETICAL MODEL" in l for l in metadata)
    experimental = any(l.startswith(b"EXPDTA") and any(m in l for m in
        (b"X-RAY DIFFRACTION", b"NEUTRON DIFFRACTION", b"ELECTRON DIFFRACTION")) for l in metadata)
    vals = [r["CA_B_factor_A2"] for r in geometry if r["CA_B_factor_A2"] is not None]
    if swiss and vals and all(0 <= v <= 1 for v in vals):
        return "CA_local_quality_score", "Local model quality score"
    if experimental and not (swiss or theoretical):
        return "CA_B_factor_A2", "C-alpha B-factor [Å²]"
    return "CA_coordinate_file_annotation", "C-alpha coordinate-file annotation"


def archive_name(name):
    return (re.sub(r"[^A-Za-z0-9_.-]+", "_", str(name)).strip("._")[:100] or "structure") + "_PanBio.zip"


class Archive:
    def __init__(self, metadata):
        self.buffer = BytesIO()
        self.zip = ZipFile(self.buffer, "w", compression=ZIP_DEFLATED)
        self.manifest = dict(metadata, panbio_version=__version__, files=[], sections={})

    def put(self, path, data):
        if isinstance(data, str):
            data = data.encode("utf-8")
        self.zip.writestr(path, data)
        self.manifest["files"].append({"path": path, "bytes": len(data)})

    def table(self, path, rows):
        if not rows:
            self.manifest["sections"][path] = "No records"
            return
        keys = list(dict.fromkeys(k for r in rows for k in r))
        stream = StringIO()
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)
        self.put(path, stream.getvalue())

    def figure(self, stem, data):
        if isinstance(data, bytes):
            if not data.startswith(b"\x89PNG\r\n\x1a\n"):
                raise ValueError("Expected PNG image")
            self.put(stem + ".png", data)
        else:
            self.put(stem + ".svg", data)

    def section(self, name, fn):
        try:
            fn()
            self.manifest["sections"][name] = "Completed"
        except Exception as exc:
            self.manifest["sections"][name] = "Incomplete: " + str(exc)[:500]

    def finish(self):
        self.zip.writestr("manifest.json", json.dumps(self.manifest, indent=2, ensure_ascii=False))
        self.zip.close()
        return self.buffer.getvalue()


def structure_zip(name, rows, bridges, hb, raw, data, *, engine, settings):
    """All chains, first model, all available static analysis modules."""
    a = Archive({"source": name, "scope": "All chains; first coordinate model",
                 "dssp_engine": engine, "figure_settings": settings,
                 "reference_grid_commit": REF,
                 "limitations": ["Top8000 agreement with CCTBX not independently established.",
                    "Contact and beta-turn results are geometric candidates.",
                    "Unavailable sections are recorded in this manifest."]})
    a.put("input/original.pdb", data)
    a.put("secondary/structure.dssp", raw)
    a.table("secondary/residues.csv", rows)
    groups = elements(rows)
    a.table("secondary/elements.csv", groups)
    a.table("secondary/composition.csv", [{"code": k, "assignment": v, "residues": sum(r["code"] == k for r in rows)} for k,v in SS.items()])
    a.table("sheets/beta_pairs.csv", bridges)
    pairs = element_bridges(groups, bridges)
    a.table("sheets/strand_relationships.csv", pairs)
    a.table("interactions/backbone_hbonds.csv", hb)
    a.table("loops/nonhelical_elements.csv", [g for g in groups if g["code"] in "-STP"])
    def topology():
        a.figure("secondary/topology", topology_svg(rows))
        a.figure("secondary/sequence", sequence_svg(rows))
        if pairs: a.figure("sheets/strand_relationships", sheet_svg(pairs))
        if bridges: a.figure("sheets/beta_pairs", bridge_svg(bridges))
    a.section("Topology diagrams", topology)
    a.section("Geometric contacts", lambda: a.table("interactions/contacts.csv", contact_screen(data)))
    def geometry():
        geom, turns = structure_geometry(data, rows)
        a.table("loops/beta_turn_candidates.csv", turns)
        field, title = annotation_field(data, geom)
        a.table("geometry/backbone_geometry.csv", [
            {**{k:v for k,v in r.items() if k!="CA_B_factor_A2"}, field:r["CA_B_factor_A2"]} for r in geom])
        if geom:
            a.figure("geometry/ramachandran", rama_svg(geom))
        vals = [r["CA_B_factor_A2"] for r in geom if r["CA_B_factor_A2"] is not None]
        if vals:
            a.figure("geometry/" + field, xy_svg(range(1,len(vals)+1), vals,title,"Selected geometry record",title))
    a.section("DSSP-linked geometry and turns", geometry)
    a.section("DSSP ASA", lambda: a.figure("geometry/DSSP_ASA", xy_svg(
        [r["index"] for r in rows],[r["asa_A2"] for r in rows],"DSSP solvent-accessible area","DSSP residue index","Å²")))
    bb = []
    def torsions():
        bb.extend(backbone_records(data))
        a.table("geometry/complete_backbone_torsions.csv", bb)
    a.section("Backbone torsions", torsions)
    def top8000():
        if not bb: raise ValueError("No backbone records available")
        grids = {k:reference_grid(k) for k in TABLES}
        evaluated = assess(bb, grids)
        a.table("validation/top8000_assessment.csv", evaluated)
        counts = Counter(r["rama_class"] for r in evaluated)
        n = sum(counts[k] for k in ("Favored","Allowed","Outlier"))
        a.table("validation/top8000_summary.csv", [
            {"class":k,"count":counts[k],"assessed_total":n,"percent":100*counts[k]/n if n else None}
            for k in ("Favored","Allowed","Outlier")])
        a.table("validation/top8000_outliers.csv", [r for r in evaluated if r["rama_class"]=="Outlier"])
        for cat in TABLES:
            a.figure("validation/ramachandran_"+cat.replace("/","_"), reference_svg(cat, grids[cat], evaluated))
    a.section("Top8000 assessment", top8000)
    return a.finish()


def trajectory_zip(topology, trajectory, result, *, settings):
    a = Archive({"source":trajectory,"topology":topology,"scope":"Computed sampled-frame MD results; raw inputs excluded",
                 "figure_settings":settings,"stride":result["stride"],"sampled_frames":result["n_frames"],
                 "cap_reached":result["cap_reached"],"limitations":["RMSD is relative to first sampled frame; no convergence inferred."]})
    frames, residues = result["frames"],result["residues"]
    a.table("trajectory_frames.csv",frames)
    a.table("trajectory_rmsf.csv",residues)
    def plots():
        for key,title in (("RMSD_nm","C-alpha RMSD"),("Rg_nm","Protein radius of gyration")):
            a.figure(key,xy_svg([r["sampled_frame"] for r in frames],[r[key] for r in frames],title,"Sampled source frame","nm"))
        a.figure("RMSF_nm",xy_svg([r["residue_index"] for r in residues],[r["RMSF_nm"] for r in residues],"C-alpha RMSF","Protein topology residue index (0-based)","nm"))
        if frames and "helix_pct" in frames[0] and any(r["DSSP_assigned_residues"] for r in frames):
            for key,title in (("helix_pct","Helical fraction"),("strand_pct","Beta-strand fraction"),("coil_pct","Coil fraction")):
                a.figure(key,xy_svg([r["sampled_frame"] for r in frames],[r[key] for r in frames],title,"Sampled source frame","%"))
    a.section("MD figures",plots)
    return a.finish()
