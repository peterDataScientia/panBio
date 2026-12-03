"""Publication plots from native validation outputs; no surrogate statistics."""
import json
import math
import re
from collections import Counter
from .figure_style import _render
from .archive import Archive
from .molprobity import native_report

CLASSES=("Favored","Allowed","Outlier")
COLORS={"Allowed":"#D99A23","Outlier":"#C43E4D"}
FIGURES={
    "ramachandran":"Ramachandran scatter (native classes)",
    "rotamer_scores":"Rotamer score distribution",
    "clash_overlaps":"Serious clash overlap distribution",
    "cbeta_deviation":"Cβ deviation profile",
}
COMPARISONS={
    "rama_classes":"Ramachandran classification (%)",
    "rotamer_classes":"Rotamer classification (%)",
    "rama_outlier_pct":"Ramachandran outliers (%)",
    "rotamer_outlier_pct":"Rotamer outliers (%)",
    "clashscore":"All-atom clashscore",
    "cbeta_outliers":"Cβ outlier count",
}

def number(value):
    v=float(value)
    if not math.isfinite(v):
        raise ValueError("Nonfinite native value")
    return v

def classification(value):
    v=str(value).strip().capitalize()
    if v not in CLASSES: raise ValueError("Unknown native classification: "+v)
    return v

def completed(results,key):
    r=results.get(key,{})
    if r.get("status")!="Completed":
        raise ValueError(key+" did not complete")
    return r

def rama_rows(results):
    r=completed(results,"ramalyze")
    rows=[]
    for line in r["stdout"].splitlines():
        p=line.split(":")
        if len(p)!=6 or p[4].strip().capitalize() not in CLASSES: continue
        rows.append(dict(residue=p[0].strip(),score_pct=number(p[1]),phi_deg=number(p[2]),
                         psi_deg=number(p[3]),evaluation=classification(p[4]),category=p[5].strip()))
    m=re.search(r"SUMMARY:\s*(\d+) Favored,\s*(\d+) Allowed,\s*(\d+) Outlier out of (\d+) residues",r["stdout"])
    if not m: raise ValueError("Native Ramachandran summary missing")
    counts=tuple(map(int,m.groups()))
    observed=Counter(x["evaluation"] for x in rows)
    if not rows or tuple(observed[c] for c in CLASSES)+(len(rows),)!=counts:
        raise ValueError("Ramachandran rows do not reconcile with native summary (possibly alternate conformers)")
    return rows

def json_report(results,key):
    r=completed(results,key)
    raw=r.get("files",{}).get("scientific_report.json")
    if raw is None: raise ValueError("Native JSON missing: "+key)
    report=native_report(key,raw, {})
    if len(report["summary_results"])!=1:
        raise ValueError("Expected a single coordinate model")
    return report,next(iter(report["summary_results"].values()))

def rotamer_rows(results):
    report,summary=json_report(results,"rotalyze")
    rows=[]
    for x in report["flat_results"]:
        if x.get("evaluation") is None: continue
        rows.append(dict(chain=x["chain_id"],resseq=x["resseq"].strip(),icode=x["icode"],
                         resname=x["resname"],altloc=x["altloc"],score_pct=number(x["score"]),
                         evaluation=classification(x["evaluation"]),rotamer=x.get("rotamer_name")))
    return rows

def clash_rows(results):
    report,summary=json_report(results,"clashscore")
    rows=[]
    for x in report["flat_results"]:
        v=-number(x["overlap"])
        if v<0.4: continue
        def atom(prefix):
            return " ".join(str(x.get(prefix+k,"")).strip() for k in ("chain_id","resseq","icode","resname","altloc","name"))
        rows.append(dict(atom_1=atom(""),atom_2=atom("target_"),overlap_A=v))
    if len(rows)!=summary["num_clashes"]:
        raise ValueError("Serious-clash rows do not reconcile with native summary")
    return rows

def cbeta_rows(results):
    r=completed(results,"cbetadev")
    rows=[]
    for line in r["stdout"].splitlines():
        p=line.split(":")
        if len(p)!=10 or p[0].strip()=="pdb" or not re.fullmatch("[a-zA-Z]{3}",p[2].strip()): continue
        rows.append(dict(chain=p[3].strip(),residue=p[4].strip(),resname=p[2].strip().upper(),
                         altloc=p[1].strip(),deviation_A=number(p[5]),dihedral_deg=number(p[6]),occupancy=number(p[7])))
    m=re.search(r"SUMMARY:\s*(\d+) C-beta deviations\s*>=\s*0.25 Angstrom",r["stdout"])
    if not m or not rows: raise ValueError("Native Cβ deviation data missing")
    # Native text rounds distances; use native summary for exact outlier count.
    return rows,int(m.group(1))

def metrics(batch):
    rows=[]
    for i,(name,_,results) in enumerate(batch,1):
        row=dict(model=f"M{i:02d}",structure=name,rama_n=None,rama_favored_pct=None,rama_allowed_pct=None,
                 rama_outlier_pct=None,rotamer_n=None,rotamer_favored_pct=None,rotamer_allowed_pct=None,
                 rotamer_outlier_pct=None,clashscore=None,serious_clashes=None,cbeta_outliers=None,molprobity_score=None,issues="")
        issues=[]
        def classes(prefix,counts):
            n=sum(counts)
            if n<=0: raise ValueError("No assessed residues")
            row[prefix+"_n"]=n
            for label,value in zip(("favored","allowed","outlier"),counts):
                row[prefix+"_"+label+"_pct"]=100*value/n
        for key in ("ramalyze","rotalyze","clashscore","cbetadev"):
            try:
                if key=="ramalyze":
                    c=Counter(r["evaluation"] for r in rama_rows(results))
                    classes("rama",[c[x] for x in CLASSES])
                elif key=="rotalyze":
                    _,s=json_report(results,key)
                    classes("rotamer",[s[k] for k in ("num_favored","num_allowed","num_outliers")])
                elif key=="clashscore":
                    _,s=json_report(results,key)
                    row.update(clashscore=number(s["clashscore"]),serious_clashes=int(s["num_clashes"]))
                else:
                    _,row["cbeta_outliers"]=cbeta_rows(results)
            except (ValueError,KeyError,TypeError) as exc:
                issues.append(key+": "+str(exc))
        if results.get("molprobity_score",{}).get("status")=="Completed":
            from .molprobity import composite_score
            try: row["molprobity_score"]=composite_score(results)["molprobity_score"]
            except (ValueError,KeyError,TypeError) as exc: issues.append("molprobity_score: "+str(exc))
        row["issues"]="; ".join(issues)
        rows.append(row)
    return rows

def model_figure(results,kind):
    """Return image, exact plotted records and a methods caption."""
    if kind=="ramachandran":
        rows=rama_rows(results)
        def draw(ax,color):
            for c in CLASSES:
                rr=[r for r in rows if r["evaluation"]==c]
                if rr: ax.scatter([r["phi_deg"] for r in rr],[r["psi_deg"] for r in rr],s=14,
                                  c=COLORS.get(c,color),label=c,alpha=.85,edgecolors="none")
            ax.set(xlim=(-180,180),ylim=(-180,180),xticks=[-180,-90,0,90,180],yticks=[-180,-90,0,90,180])
            ax.legend(loc="best",frameon=False)
        image=_render(draw,"Phi [°]","Psi [°]",equal=True)
        caption="Native Ramalyze angles and residue-specific classifications; no reference-density contours are implied."
    elif kind=="rotamer_scores":
        rows=rotamer_rows(results)
        if not rows: raise ValueError("No native rotamer records")
        def draw(ax,color):
            ax.hist([r["score_pct"] for r in rows],bins=20,range=(0,100),color=color,edgecolor="white")
            ax.set_xlim(0,100)
        image=_render(draw,"Native rotamer score [%]","Residue-conformer records")
        caption="Native Rotalyze scores; includes reported alternate conformers, if present. Scores are not binding probabilities."
    elif kind=="clash_overlaps":
        rows=clash_rows(results)
        def draw(ax,color):
            if rows:
                vals=sorted((r["overlap_A"] for r in rows),reverse=True)
                ax.scatter(range(1,len(vals)+1),vals,s=18,c=color)
            else: ax.text(.5,.5,"No reported serious clashes",ha="center",transform=ax.transAxes)
            ax.axhline(.4,color=COLORS["Outlier"],linestyle="--",linewidth=1.2)
            ax.set_ylim(bottom=0)
        image=_render(draw,"Clash rank","Overlap [Å]")
        caption="Native Clashscore2 serious atom-pair overlaps, sorted by decreasing overlap. Dashed line: 0.4 Å."
    elif kind=="cbeta_deviation":
        rows,_=cbeta_rows(results)
        def draw(ax,color):
            vals=[r["deviation_A"] for r in rows]
            ax.scatter(range(1,len(vals)+1),vals,s=12,c=[COLORS["Outlier"] if x>=.25 else color for x in vals])
            ax.axhline(.25,color=COLORS["Outlier"],linestyle="--",linewidth=1.2)
            ax.set_ylim(bottom=0)
        image=_render(draw,"Assessed residue-conformer index","Cβ deviation [Å]")
        caption="Native Cβ deviations in report order; dashed line: 0.25 Å. Text values are rounded; exact outlier count is from the native summary."
    else: raise ValueError("Unknown figure")
    return image,rows,caption

def comparison_figure(rows,kind):
    if kind in ("rama_classes","rotamer_classes"):
        prefix=kind.split("_")[0]
        usable=[r for r in rows if r[prefix+"_n"] is not None]
        if not usable: raise ValueError("No completed native classification summaries")
        def draw(ax,color):
            bottom=[0.0]*len(usable)
            for c in CLASSES:
                vals=[r[prefix+"_"+c.lower()+"_pct"] for r in usable]
                ax.bar([r["model"] for r in usable],vals,bottom=bottom,color=COLORS.get(c,color),label=c,width=.65)
                bottom=[a+b for a,b in zip(bottom,vals)]
            ax.set_ylim(0,100)
            ax.legend(loc="lower center",bbox_to_anchor=(.5,1.01),ncol=3,frameon=False)
        ylabel="Classified residues [%]"
    elif kind in ("clashscore","cbeta_outliers","rama_outlier_pct","rotamer_outlier_pct"):
        usable=[r for r in rows if r[kind] is not None]
        if not usable: raise ValueError("No completed native summaries")
        def draw(ax,color):
            ax.bar([r["model"] for r in usable],[r[kind] for r in usable],color=color,width=.65)
            if kind in ("rama_outlier_pct","rotamer_outlier_pct"):
                ax.axhline(.2 if kind=="rama_outlier_pct" else .3,color=COLORS["Outlier"],linestyle="--",linewidth=1.2)
            ax.set_ylim(bottom=0)
        ylabel={"clashscore":"Clashscore","cbeta_outliers":"Cβ outliers","rama_outlier_pct":"Ramachandran outliers [%]","rotamer_outlier_pct":"Rotamer outliers [%]"}[kind]
    else: raise ValueError("Unknown comparison")
    caption="Whole-model native statistics; coverage and missing reports are recorded in the CSV. No common-residue normalization is implied."
    if kind in ("rama_outlier_pct","rotamer_outlier_pct"):
        caption+=" Dashed line: native reference goal boundary ("+("0.2%" if kind=="rama_outlier_pct" else "0.3%")+")."
    return _render(draw,"Structure",ylabel),usable,caption

def publication_zip(batch, model_indices, *, settings):
    a=Archive(dict(scope="Native all-atom validation publication figures",figure_settings=settings,
                   limitations=["Whole-model comparisons; see assessed counts.","Missing reports are excluded, never replaced with zero.",
                                "Model IDs map to filenames in validation_summary.csv."]))
    summary=metrics(batch)
    a.table("validation_summary.csv",summary)
    captions=[]
    def add(stem,fn):
        def build():
            image,rows,caption=fn()
            a.figure(stem,image)
            a.table(stem+".csv",rows)
            captions.append(stem+": "+caption)
        a.section(stem,build)
    for kind in COMPARISONS:
        add("comparison/"+kind,lambda k=kind:comparison_figure(summary,k))
    for i in model_indices:
        for kind in FIGURES:
            add(f"models/M{i+1:02d}/"+kind,lambda k=kind,j=i:model_figure(batch[j][2],k))
    a.put("figure_captions.txt","\n\n".join(captions))
    return a.finish()
