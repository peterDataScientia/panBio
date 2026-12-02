"""Geometry-only active-site comparison; no inferred protonation or bonds."""
from itertools import combinations, product
import numpy as np
from .comparison import parse_model, rigid_fit
from .structure import residue_label
from .stereochemistry import atom, dihedral
from .viewer import js
import re

# Standard heavy-atom torsion definitions; no rotamer probability assignment.
CHI={
 "ARG":[("N","CA","CB","CG"),("CA","CB","CG","CD"),("CB","CG","CD","NE"),("CG","CD","NE","CZ")],
 "LYS":[("N","CA","CB","CG"),("CA","CB","CG","CD"),("CB","CG","CD","CE"),("CG","CD","CE","NZ")],
 "GLU":[("N","CA","CB","CG"),("CA","CB","CG","CD"),("CB","CG","CD","OE1")],
 "GLN":[("N","CA","CB","CG"),("CA","CB","CG","CD"),("CB","CG","CD","OE1")],
 "ASP":[("N","CA","CB","CG"),("CA","CB","CG","OD1")],
 "ASN":[("N","CA","CB","CG"),("CA","CB","CG","OD1")],
 "MET":[("N","CA","CB","CG"),("CA","CB","CG","SD"),("CB","CG","SD","CE")],
 "ILE":[("N","CA","CB","CG1"),("CA","CB","CG1","CD1")],
 "LEU":[("N","CA","CB","CG"),("CA","CB","CG","CD1")],
 "VAL":[("N","CA","CB","CG1")],"THR":[("N","CA","CB","OG1")],
 "SER":[("N","CA","CB","OG")],"CYS":[("N","CA","CB","SG")],
 "PHE":[("N","CA","CB","CG"),("CA","CB","CG","CD1")],
 "TYR":[("N","CA","CB","CG"),("CA","CB","CG","CD1")],
 "TRP":[("N","CA","CB","CG"),("CA","CB","CG","CD1")],
 "HIS":[("N","CA","CB","CG"),("CA","CB","CG","ND1")],
 "PRO":[("N","CA","CB","CG"),("CA","CB","CG","CD")]
}
POS={"ARG":("NE","NH1","NH2"),"LYS":("NZ",)}
NEG={"GLU":("OE1","OE2"),"ASP":("OD1","OD2")}
DONORS={"ARG":("NE","NH1","NH2"),"LYS":("NZ",),"ASN":("ND2",),"GLN":("NE2",),
 "TRP":("NE1",),"SER":("OG",),"THR":("OG1",),"TYR":("OH",)}
ACCEPTORS={"GLU":("OE1","OE2"),"ASP":("OD1","OD2"),"ASN":("OD1",),"GLN":("OE1",),
 "SER":("OG",),"THR":("OG1",),"TYR":("OH",),"MET":("SD",)}
# Histidine and cysteine deliberately excluded from side-chain H-bond screen:
# protonation/tautomer assignment is not available.

def norm(a,b):
    return float(np.linalg.norm(a.coord-b.coord))

def atoms(r,names):
    return [a for n in names if (a:=atom(r,n)) is not None]

def closest(a,b):
    return min(((norm(x,y),x.name,y.name) for x,y in product(a,b)),default=(None,None,None))

def heavy(r):
    if r is None:return []
    return [a for n in r.child_dict if (a:=atom(r,n)) is not None and a.element.upper() not in ("H","D")]

def h_angle(d,h,a):
    x,y=d.coord-h.coord,a.coord-h.coord
    den=np.linalg.norm(x)*np.linalg.norm(y)
    return float(np.degrees(np.arccos(np.clip(np.dot(x,y)/den,-1,1)))) if den>0 else None

def screen_hb(donor,acceptor):
    if donor is None or acceptor is None:return []
    dn=DONORS.get(donor.resname,())+(() if donor.resname=="PRO" else ("N",))
    an=ACCEPTORS.get(acceptor.resname,())+("O",)
    hs=[a for n in donor.child_dict if (a:=atom(donor,n)) is not None and a.element.upper() in ("H","D")]
    out=[]
    for d,a in product(atoms(donor,dn),atoms(acceptor,an)):
        dist=norm(d,a)
        if dist>3.5:continue
        attached=[h for h in hs if 0.7<=norm(d,h)<=1.25]
        angles=[(h_angle(d,h,a),norm(h,a),h.name) for h in attached]
        good=[x for x in angles if x[0] is not None and x[0]>=120 and x[1]<=2.6]
        best=max(good or [x for x in angles if x[0] is not None],default=(None,None,None))
        out.append(dict(donor_atom=d.name,acceptor_atom=a.name,DA_A=dist,
                        DHA_deg=best[0],HA_A=best[1],hydrogen=best[2],
                        status="Explicit-H geometry candidate" if good else
                        "Explicit-H geometry not satisfied" if attached else "Distance-only candidate"))
    return out

def analyze_site(result, selected):
    selected=list(dict.fromkeys(selected))
    if not 2<=len(selected)<=30:raise ValueError("Choose 2–30 reference residues")
    if any(k not in result["reference_residues"] for k in selected):raise ValueError("Unknown reference residue")
    models=[]; mappings=[]; coverage=[]; torsions=[]; distances=[]; interactions=[]
    for name,pdb in zip(result["names"],result["aligned"]):
        m=parse_model(pdb.encode())
        lookup={residue_label(r):r for r in m.get_residues() if r.id[0]==" "}
        mp={r["reference_residue"]:r for r in result["mapping"] if r["model"]==name}
        rs={k:lookup.get(mp[k]["model_residue"]) if k in mp else None for k in selected}
        models.append(rs)
        mappings.append({k:mp[k]["model_residue"] for k in selected if k in mp})
        for k,r in rs.items():
            coverage.append(dict(model=name,reference_residue=k,model_residue=residue_label(r) if r is not None else None,
                                 aa=r.resname if r is not None else None,CA_available=atom(r,"CA") is not None))
            if r is not None:
                for i,ns in enumerate(CHI.get(r.resname,()),1):
                    torsions.append(dict(model=name,reference_residue=k,model_residue=residue_label(r),aa=r.resname,
                         chi=i,atoms="-".join(ns),angle_deg=dihedral(*(atom(r,n) for n in ns))))
        for ka,kb in combinations(selected,2):
            a,b=rs[ka],rs[kb]
            ca,cb=atom(a,"CA"),atom(b,"CA")
            d,na,nb=closest(heavy(a),heavy(b))
            distances.append(dict(model=name,residue_a=ka,residue_b=kb,CA_A=norm(ca,cb) if ca is not None and cb is not None else None,
                                  min_heavy_A=d,atom_a=na,atom_b=nb))
            if a is None or b is None:continue
            for kd,ke,r,s in ((ka,kb,a,b),(kb,ka,b,a)):
                nd,p,q=closest(atoms(r,POS.get(r.resname,())),atoms(s,NEG.get(s.resname,())))
                if nd is not None and nd<=4.0:
                    interactions.append(dict(model=name,residue_a=kd,residue_b=ke,type="Salt bridge candidate",
                        atom_a=p,atom_b=q,DA_A=nd,DHA_deg=None,HA_A=None,hydrogen=None,status="Assumed standard ionisation"))
                for h in screen_hb(r,s):
                    interactions.append(dict(model=name,residue_a=kd,residue_b=ke,type="H-bond screen",
                        atom_a=h["donor_atom"],atom_b=h["acceptor_atom"],**{k:h[k] for k in ("DA_A","DHA_deg","HA_A","hydrogen","status")}))
    common=[k for k in selected if all(atom(rs[k],"CA") is not None for rs in models)]
    coords=[np.array([atom(rs[k],"CA").coord for k in common],float) for rs in models]
    rms=[]
    for name,x in zip(result["names"],coords):
        global_rms=float(np.sqrt(np.mean(np.sum((x-coords[0])**2,axis=1)))) if common else None
        local=None
        if len(common)>=3:
            try: _,_,local,_=rigid_fit(coords[0],x)
            except ValueError:pass
        rms.append(dict(model=name,selected_residues=len(selected),common_CA=len(common),
                        global_fit_site_RMSD_A=global_rms,local_refit_site_RMSD_A=local))
    return dict(selected=selected,coverage=coverage,torsions=torsions,distances=distances,interactions=interactions,
                rmsd=rms,common_CA=common,mappings=mappings)

def site_overlay(result,site,height=520):
    from .structure import selection
    sels=[[selection(k) for k in mp.values()] for mp in site["mappings"]]
    template="""<!doctype html><html><head><script src="https://cdn.jsdelivr.net/npm/3dmol@2.5.5/build/3Dmol-min.js"></script></head>
<body style="margin:0;font:14px Arial"><div id="legend"></div><div id="view" style="position:relative;width:100%;height:HEIGHTpx"></div><script>
try{const v=$3Dmol.createViewer(document.getElementById('view'),{backgroundColor:'white'});
const names=NAMES,pdbs=PDBS,sels=SELS,colors=['#184E77','#D1495B','#21867A','#E09522','#7556A6','#626262'];
pdbs.forEach((p,i)=>{let m=v.addModel(p,'pdb');m.setStyle({},{cartoon:{color:colors[i],opacity:0.18}});
for(const sel of sels[i])m.addStyle(sel,{stick:{color:colors[i],radius:0.16}});
let s=document.createElement('span');s.style.color=colors[i];s.style.marginRight='16px';s.textContent=names[i];document.getElementById('legend').appendChild(s);});
const focus=sels.flatMap((ss,i)=>ss.map(s=>Object.assign({model:i},s)));
if(focus.length)v.zoomTo({or:focus});else v.zoomTo();v.render();
}catch(e){document.getElementById('legend').textContent=String(e)}</script></body></html>"""
    values={"NAMES":js(result["names"]),"PDBS":js(result["aligned"]),"SELS":js(sels),"HEIGHT":str(int(height))}
    return re.sub(r"\b(?:NAMES|PDBS|SELS)\b|HEIGHT(?=px)",lambda m:values[m.group()],template)


def parse_residue_selection(text, options):
    """Accept comma, semicolon or whitespace-delimited reference residue IDs.
    Bare numbers/insertion codes resolve only when unique in the reference.
    Reject unknown or ambiguous entries rather than partially selecting a site.
    """
    tokens = [t for t in re.split(r"[,;\s]+", text.strip()) if t]
    selected, errors = [], []
    for token in tokens:
        if token in options:
            matches = [token]
        elif re.fullmatch(r"-?\d+[A-Za-z]?", token):
            matches = [k for k in options if k.split(":", 1)[-1] == token]
        else:
            matches = []
        if len(matches) != 1:
            errors.append(f"{token}: " + ("ambiguous; use chain:residue" if matches else "not found in reference"))
        elif matches[0] not in selected:
            selected.append(matches[0])
    if errors:
        raise ValueError("; ".join(errors))
    if len(selected) > 30:
        raise ValueError("Choose at most 30 unique reference residues")
    return selected
