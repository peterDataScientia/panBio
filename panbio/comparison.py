"""Explicit chain selection, sequence-based C-alpha correspondence and rigid fits."""
from io import StringIO
from itertools import combinations
import numpy as np
from Bio.PDB import PDBParser, PDBIO
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner, substitution_matrices
from .structure import residue_label
from .stereochemistry import atom
from .viewer import js
from .archive import Archive
from .plots import xy_svg


def parse_model(data):
    return next(PDBParser(QUIET=True).get_structure("model",StringIO(data.decode("ascii",errors="replace"))).get_models())


def chains(data):
    return [c.id for c in parse_model(data) if any(r.id[0]==" " and is_aa(r,standard=True) for r in c)]


def residues(model, chain):
    return [r for r in model[chain] if r.id[0]==" " and is_aa(r,standard=True)]


def correspondence(ref, mobile):
    a,b = ["".join(seq1(r.resname) for r in rs) for rs in (ref,mobile)]
    if not a or not b: raise ValueError("Selected chain has no canonical residues")
    if a==b:
        mapping=dict(enumerate(range(len(a))))
    else:
        aligner=PairwiseAligner(mode="global")
        aligner.substitution_matrix=substitution_matrices.load("BLOSUM62")
        aligner.open_gap_score=-10
        aligner.extend_gap_score=-0.5
        aligns=aligner.align(a,b)
        best=aligns[0]
        # Reject ambiguous optimal correspondence rather than selecting arbitrary gaps.
        try:
            another=aligns[1]
        except IndexError:
            another=None
        if another is not None and not np.array_equal(best.indices,another.indices):
            raise ValueError("Ambiguous optimal sequence alignment; inspect sequence or choose another chain")
        mapping={int(i):int(j) for i,j in best.indices.T if i>=0 and j>=0}
    return mapping


def rigid_fit(fixed, moving):
    fixed,moving=np.asarray(fixed,float),np.asarray(moving,float)
    if fixed.shape!=moving.shape or fixed.ndim!=2 or fixed.shape[1]!=3 or len(fixed)<3:
        raise ValueError("At least three corresponding C-alpha atoms are required")
    fc,mc=fixed.mean(0),moving.mean(0)
    x,y=moving-mc,fixed-fc
    if min(np.linalg.matrix_rank(x),np.linalg.matrix_rank(y))<2:
        raise ValueError("Collinear coordinates cannot define a unique rigid fit")
    u,_,vt=np.linalg.svd(x.T@y)
    d=np.eye(3);d[-1,-1]=np.linalg.det(u@vt)
    rot=u@d@vt
    shift=fc-mc@rot
    delta=np.linalg.norm(moving@rot+shift-fixed,axis=1)
    return rot,shift,float(np.sqrt(np.mean(delta**2))),delta


def compare(inputs):
    """Inputs are (unique display name, PDB bytes, explicit chain ID). First is reference."""
    if not 2<=len(inputs)<=6: raise ValueError("Select 2–6 structures")
    if len(set(x[0] for x in inputs))!=len(inputs): raise ValueError("Model names must be unique")
    models=[parse_model(data) for _,data,_ in inputs]
    seqs=[residues(m,c) for m,(_,_,c) in zip(models,inputs)]
    maps=[dict(enumerate(range(len(seqs[0]))))]+[correspondence(seqs[0],rs) for rs in seqs[1:]]
    common=[i for i in range(len(seqs[0])) if all(i in mp and atom(rs[mp[i]],"CA") is not None for mp,rs in zip(maps,seqs))]
    if len(common)<3: raise ValueError("Fewer than three common unambiguous C-alpha atoms")
    coords=[np.array([atom(rs[mp[i]],"CA").coord for i in common],float) for mp,rs in zip(maps,seqs)]
    names=[x[0] for x in inputs]
    pairs=[]
    for i,j in combinations(range(len(inputs)),2):
        _,_,rms,_=rigid_fit(coords[i],coords[j])
        pairs.append(dict(model_a=names[i],model_b=names[j],common_CA=len(common),RMSD_A=rms))
    summaries=[]; deviations=[]; aligned=[]; mapping=[]; transforms=[]
    for j,(name,rs,mp,m) in enumerate(zip(names,seqs,maps,models)):
        rot,shift,rms,delta=rigid_fit(coords[0],coords[j])
        transforms.append(dict(model=name,rotation=rot.tolist(),translation_A=shift.tolist()))
        summaries.append(dict(model=name,chain=inputs[j][2],canonical_residues=len(rs),
            aligned_residue_pairs=len(mp),sequence_identity_pct=100*sum(seqs[0][i].resname==rs[k].resname for i,k in mp.items())/max(1,len(mp)),
            common_CA=len(common),reference_coverage_pct=100*len(common)/len(seqs[0]),RMSD_to_reference_A=rms))
        for i,k in mp.items():
            mapping.append(dict(model=name,reference_residue=residue_label(seqs[0][i]),reference_aa=seqs[0][i].resname,
                model_residue=residue_label(rs[k]),model_aa=rs[k].resname,used_in_fit=i in common))
        for i,v in zip(common,delta):
            deviations.append(dict(model=name,reference_position=i+1,reference_residue=residue_label(seqs[0][i]),
                model_residue=residue_label(rs[mp[i]]),CA_deviation_A=float(v)))
        for r in m.get_residues():
            for a in r.get_unpacked_list():
                a.set_coord(a.coord@rot+shift)
        io=PDBIO();io.set_structure(m);stream=StringIO();io.save(stream)
        aligned.append(stream.getvalue())
    return dict(names=names,summary=summaries,pairs=pairs,deviations=deviations,mapping=mapping,aligned=aligned,
                transforms=transforms,reference_residues=[residue_label(r) for r in seqs[0]])


def site_distances(result, residue_a, atom_a, residue_b, atom_b):
    """User-specified atom pair mapped from the reference sequence to each model."""
    out=[]
    for name,pdb in zip(result["names"],result["aligned"]):
        mp={r["reference_residue"]:r for r in result["mapping"] if r["model"]==name}
        ma,mb=mp.get(residue_a),mp.get(residue_b)
        m=parse_model(pdb.encode())
        lookup={residue_label(r):r for r in m.get_residues() if r.id[0]==" "}
        a=atom(lookup.get(ma["model_residue"]) if ma else None,atom_a)
        b=atom(lookup.get(mb["model_residue"]) if mb else None,atom_b)
        out.append(dict(model=name,residue_a=ma["model_residue"] if ma else None,
            residue_b=mb["model_residue"] if mb else None,aa_a=ma["model_aa"] if ma else None,
            aa_b=mb["model_aa"] if mb else None,atom_a=atom_a,atom_b=atom_b,
            distance_A=float(np.linalg.norm(a.coord-b.coord)) if a is not None and b is not None else None))
    return out


def overlay_html(result,height=520):
    template="""<!doctype html><html><head><script src="https://cdn.jsdelivr.net/npm/3dmol@2.5.5/build/3Dmol-min.js"></script></head>
<body style="margin:0;font:14px Arial"><div id="legend"></div><div id="view" style="position:relative;width:100%;height:HEIGHTpx"></div>
<script>try{const v=$3Dmol.createViewer(document.getElementById('view'),{backgroundColor:'white'});
const names=NAMES, pdbs=PDBS, colors=['#184E77','#D1495B','#21867A','#E09522','#7556A6','#626262'];
pdbs.forEach((p,i)=>{let m=v.addModel(p,'pdb');m.setStyle({},{cartoon:{color:colors[i]}});
let s=document.createElement('span');s.style.color=colors[i];s.style.marginRight='16px';s.textContent=names[i];document.getElementById('legend').appendChild(s);});
v.zoomTo();v.render();}catch(e){document.getElementById('legend').textContent=String(e)}</script></body></html>"""
    import re
    values={"NAMES":js(result["names"]),"PDBS":js(result["aligned"]),"HEIGHT":str(int(height))}
    return re.sub(r"\b(?:NAMES|PDBS)\b|HEIGHT(?=px)",lambda m:values[m.group()],template)


def comparison_zip(result,site,settings,*,network=None):
    a=Archive({"scope":"Common sequence-mapped C-alpha positions; first model per file; selected chains",
               "reference":result["names"][0],"figure_settings":settings,
               "limitations":["Sequence alignment is global BLOSUM62, not TM-align.",
                 "Catalytic atom pairs are user specified, not automatically assigned.",
                 "Pocket, rotamer and clashscore are not calculated."]})
    for key in ("summary","pairs","mapping","deviations"):
        a.table(key+".csv",result[key])
    if site: a.table("site_distances.csv",site)
    if network is not None:
        a.manifest["active_site_reference_residues"]=network["selected"]
        a.manifest["active_site_common_CA"]=network["common_CA"]
        a.manifest["limitations"].append("Active-site interactions are geometric candidates; no protonation or rotamer probabilities inferred.")
        for key in ("coverage","torsions","distances","interactions","rmsd"):
            a.table("active_site/"+key+".csv",network[key])
    import json
    a.put("rigid_transforms.json",json.dumps(result["transforms"],indent=2))
    for j,(name,pdb) in enumerate(zip(result["names"],result["aligned"])):
        a.put(f"aligned/model_{j+1:02d}.pdb",pdb)
        if j:
            rows=[r for r in result["deviations"] if r["model"]==name]
            a.section("Deviation plot "+name,lambda: a.figure(f"figures/model_{j+1:02d}_deviation",
                xy_svg([r["reference_position"] for r in rows],[r["CA_deviation_A"] for r in rows],
                       "C-alpha deviation","Reference sequence position","Å")))
    return a.finish()
