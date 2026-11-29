"""Reproducible Phase 1 verification; not independent DSSP algorithm validation."""
import argparse
import csv
import hashlib
from collections import Counter
from io import StringIO
import itertools
import json
import math
from pathlib import Path
import platform
from xml.etree import ElementTree as ET

import Bio
from Bio.PDB import PDBParser
from Bio.PDB.DSSP import make_dssp_dict
import requests

from panbio import __version__
from panbio.analysis import run_dssp, dssp_info, contact_screen, label
from panbio.structure import elements, element_bridges, structure_geometry, residue_label, contact_atom
from panbio.plots import topology_svg, sheet_svg, rama_svg
from panbio.viewer import viewer_html

PANEL = Path(__file__).with_name("panel.json")

def write_csv(path, rows):
    if not rows:
        path.write_text("", encoding="utf8")
        return
    with path.open("w", newline="", encoding="utf8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def ref_label(key):
    chain,(_,num,icode)=key
    return f'{chain.strip() or "_"}:{num}{icode.strip()}'

def parser_compare(rows,hb,raw_path):
    ref,keys=make_dssp_dict(str(raw_path))
    obs={label(r):r for r in rows}
    ref_by_label={ref_label(k):ref[k] for k in keys}
    shared=set(obs)&set(ref_by_label)
    differences=[]
    for k in sorted(shared):
        r=obs[k]; a,ss,asa,*_=ref_by_label[k]
        a="C" if a.islower() else a
        if (r["aa"],r["code"],r["asa_A2"])!=(a,ss,asa):
            differences.append(dict(residue=k,observed=f'{r["aa"]}/{r["code"]}/{r["asa_A2"]}',reference=f"{a}/{ss}/{asa}"))
    index={v[5]:k for k,v in ref_by_label.items()}
    expected={}
    for k,v in ref_by_label.items():
        for offset,energy in ((v[6],v[7]),(v[10],v[11])):
            target=index.get(v[5]+offset)
            if offset and energy < -0.5 and target is not None:
                expected[(k,target)]=energy
    observed={(b["donor"],b["acceptor"]):b["dssp_energy_kcal_mol"] for b in hb}
    bond_diffs=[]
    for k in sorted(set(expected)|set(observed)):
        a,b=observed.get(k),expected.get(k)
        if a!=b:
            bond_diffs.append(dict(donor=k[0],acceptor=k[1],observed=a,reference=b))
    return dict(reference_residues=len(ref_by_label),matched_residues=len(shared),
                missing_from_panbio=sorted(set(ref_by_label)-set(obs)),
                missing_from_reference=sorted(set(obs)-set(ref_by_label)),
                duplicate_panbio_labels=len(rows)-len(obs),
                residue_disagreements=differences,
                reference_hbonds=len(expected),hbond_disagreements=bond_diffs),ref_by_label

def disulfide_compare(data, contacts):
    model=next(PDBParser(QUIET=True).get_structure("p",StringIO(data.decode("ascii",errors="replace"))).get_models())
    cysteines=[r for r in model.get_residues() if r.id[0]==" " and r.resname=="CYS" and "SG" in r]
    expected={}
    for a,b in itertools.combinations(cysteines,2):
        d=float(a["SG"]-b["SG"])
        if d<=2.3:
            expected[tuple(sorted((residue_label(a),residue_label(b))))]=round(d,3)
    observed={}
    for r in contacts:
        if r["type"]=="Candidate disulfide":
            pair=tuple(sorted((contact_atom(r["atom_a"])[0],contact_atom(r["atom_b"])[0])))
            observed[pair]=r["distance_A"]
    # Deposited SSBOND annotations are contextual evidence, not assumed identical to a distance rule.
    annotated=[]
    def pdb_label(line,chain,num,icode):
        return f'{line[chain].strip() or "_"}:{int(line[num[0]:num[1]])}{line[icode].strip()}'
    for line in data.decode("ascii",errors="replace").splitlines():
        if line.startswith("SSBOND") and len(line)>=36:
            try:
                annotated.append(tuple(sorted((pdb_label(line,15,(17,21),21),pdb_label(line,29,(31,35),35)))))
            except ValueError:
                continue
    mismatches=[dict(pair=list(k),observed=observed.get(k),reference=expected.get(k))
                for k in sorted(set(observed)|set(expected)) if observed.get(k)!=expected.get(k)]
    return dict(brute_force_pairs=len(expected),panbio_pairs=len(observed),mismatches=mismatches,
                deposited_SSBOND_pairs=[list(p) for p in sorted(set(annotated))],
                deposited_pairs_detected=sum(p in observed for p in set(annotated)))

def angle_summary(geometry,ref):
    errors=[]
    for r in geometry:
        v=ref.get(r["residue"])
        if v is None or abs(v[3])>180 or abs(v[4])>180:
            continue
        errors.extend(abs((r[k]-a+180)%360-180) for k,a in (("phi_deg",v[3]),("psi_deg",v[4])))
    return dict(compared_angles=len(errors),mean_abs_deg=sum(errors)/len(errors) if errors else None,
                max_abs_deg=max(errors) if errors else None,
                above_1_deg=sum(e>1 for e in errors))

def benchmark(entry,out):
    pid=entry["id"]
    folder=out/pid
    folder.mkdir(parents=True,exist_ok=True)
    url=f"https://files.rcsb.org/download/{pid}.pdb"
    response=requests.get(url,timeout=(15,60))
    response.raise_for_status()
    data=response.content
    if not any(l.startswith(b"ATOM  ") for l in data.splitlines()):
        raise ValueError("RCSB response has no PDB ATOM records")
    (folder/"input.pdb").write_bytes(data)
    rows,bridges,hb,raw=run_dssp(data)
    raw_path=folder/"raw.dssp"
    raw_path.write_text(raw,encoding="utf8")
    parser,ref=parser_compare(rows,hb,raw_path)
    groups=elements(rows)
    pairs=element_bridges(groups,bridges)
    geometry,turns=structure_geometry(data,rows)
    contacts=contact_screen(data)
    disulfides=disulfide_compare(data,contacts)
    angles=angle_summary(geometry,ref)
    codes=Counter(r["code"] for r in rows)
    orientations=Counter(b["orientation"] for b in bridges)
    contact_types=Counter(c["type"] for c in contacts)
    features={"alpha":codes["H"]>0,"beta":codes["E"]>0,
              "parallel":orientations["parallel"]>0,"antiparallel":orientations["antiparallel"]>0,
              "disulfide":contact_types["Candidate disulfide"]>0}
    ids={r["index"] for r in rows}
    labels={label(r) for r in rows}
    partition=[i for g in groups for i in g["indices"]]
    checks={
        "same_raw_residue_keys":not(parser["missing_from_panbio"] or parser["missing_from_reference"] or parser["duplicate_panbio_labels"]),
        "same_raw_aa_ss_asa":not parser["residue_disagreements"],
        "same_raw_donor_hbonds":not parser["hbond_disagreements"],
        "element_partition":len(partition)==len(ids) and set(partition)==ids,
        "bridge_endpoints":all(b["a"] in ids and b["b"] in ids and b["a"]!=b["b"] for b in bridges),
        "group_bridge_conservation":sum(p["bridge_pairs"] for p in pairs)==len(bridges),
        "hbond_endpoints":all(b["donor"] in labels and b["acceptor"] in labels for b in hb),
        "turn_geometry":all(t["CA_distance_A"]<=7 and len(t["indices"])==4 and set(t["indices"])<=ids for t in turns),
        "disulfide_brute_force":not disulfides["mismatches"],
        "expected_features":all(features[x] for x in entry["expect"])
    }
    figures={"topology.svg":topology_svg(rows)}
    if pairs: figures["sheets.svg"]=sheet_svg(pairs)
    if geometry: figures["ramachandran.svg"]=rama_svg(geometry)
    for filename,svg in figures.items():
        ET.fromstring(svg)
        (folder/filename).write_text(svg,encoding="utf8")
    checks["svg_xml_valid"]=True
    html=viewer_html(data,rows)
    checks["viewer_html_generated"]=isinstance(html,str) and "const styles=" in html and "PDBDATA" not in html
    for name,records in (("residues",rows),("bridges",bridges),("hbonds",hb),("elements",groups),
                         ("strand_relationships",pairs),("geometry",geometry),("turns",turns),("contacts",contacts)):
        write_csv(folder/(name+".csv"),records)
    return dict(pdb=pid,protein=entry["protein"],source=url,sha256=hashlib.sha256(data).hexdigest(),
                status="PASS" if all(checks.values()) else "FAIL",checks=checks,
                residues=len(rows),alpha_residues=codes["H"],beta_residues=codes["E"],
                parallel_pairs=orientations["parallel"],antiparallel_pairs=orientations["antiparallel"],
                backbone_hbonds=len(hb),salt_bridges=contact_types["Candidate salt bridge"],
                disulfides=contact_types["Candidate disulfide"],nonpolar_contacts=contact_types["Nonpolar carbon contact"],
                turn_candidates=len(turns),geometry_records=len(geometry),
                parser=parser,disulfide_comparison=disulfides,angle_comparison=angles,
                expected_features=entry["expect"])

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--output",default="validation/results")
    p.add_argument("--pdb",nargs="+")
    args=p.parse_args()
    out=Path(args.output);out.mkdir(parents=True,exist_ok=True)
    panel=json.loads(PANEL.read_text())
    if args.pdb:
        requested={x.upper() for x in args.pdb}
        panel=[x for x in panel if x["id"] in requested]
        if len(panel)!=len(requested): p.error("PDB ID not in benchmark panel")
    engine=dssp_info()[1]
    results=[]
    for entry in panel:
        try:
            r=benchmark(entry,out)
        except Exception as e:
            r=dict(pdb=entry["id"],protein=entry["protein"],status="ERROR",error=f"{type(e).__name__}: {e}")
        results.append(r)
        print(r["pdb"],r["status"],r.get("checks",r.get("error")),flush=True)
    metadata=dict(panbio=__version__,dssp=engine,biopython=Bio.__version__,python=platform.python_version())
    (out/"report.json").write_text(json.dumps(dict(environment=metadata,results=results),indent=2,allow_nan=False),encoding="utf8")
    columns=["pdb","protein","status","residues","alpha_residues","beta_residues","parallel_pairs","antiparallel_pairs","backbone_hbonds","salt_bridges","disulfides","nonpolar_contacts","turn_candidates","geometry_records"]
    write_csv(out/"summary.csv",[{k:r.get(k,"") for k in columns} for r in results])
    report=["# PanBio Phase 1 — structural verification","",
            f"PanBio {__version__}; {engine}; Biopython {Bio.__version__}.",
            "Raw DSSP parser agreement is not independent structural-algorithm validation.","",
            "| PDB | Protein | Status | Residues | Alpha | Beta | Parallel pairs | Antiparallel pairs | Disulfides |","|---|---|---|---:|---:|---:|---:|---:|---:|"]
    for r in results:
        report.append("| "+" | ".join(str(r.get(k,"—")) for k in ["pdb","protein","status","residues","alpha_residues","beta_residues","parallel_pairs","antiparallel_pairs","disulfides"])+" |")
    report.extend(["","## Diagnostics"])
    for r in results:
        failed=[k for k,v in r.get("checks",{}).items() if not v]
        report.append(f"- {r['pdb']}: {r.get('error') or (', '.join(failed) if failed else 'All predefined checks passed')}")
    report.extend(["","## Limits","Angle comparison is descriptive; no MolProbity allowed-region validation. Deposited SSBOND annotation comparison is contextual. Browser/WebGL rendering, full turn classification, external interaction tools and GROMACS trajectory benchmarking remain pending."])
    (out/"report.md").write_text("\n".join(report)+"\n",encoding="utf8")
    return 0 if all(r["status"]=="PASS" for r in results) else 1

if __name__=="__main__":
    raise SystemExit(main())
