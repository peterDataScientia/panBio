import base64
import csv
from collections import Counter
from io import StringIO
from pathlib import Path
import re
import requests
import streamlit as st
import streamlit.components.v1 as components
from panbio import __version__
from panbio.analysis import run_dssp, contact_screen, dssp_info, SS, label
from panbio.svg import sequence_svg, bridge_svg
from panbio.structure import elements, element_bridges, structure_geometry, EXPLANATIONS, coordinate_map, contact_atom
from panbio.plots import topology_svg, sheet_svg, rama_svg, xy_svg
from panbio.viewer import viewer_html
from panbio.dynamics import analyse_trajectory
from panbio.figure_style import configure_figures
from panbio.archive import structure_zip, trajectory_zip, archive_name, annotation_field
from panbio.comparison import chains as comparison_chains, compare, site_distances, overlay_html, comparison_zip
from panbio.active_site import analyze_site, site_overlay, parse_residue_selection
from panbio import pockets, molprobity
from panbio.stereochemistry import backbone_records, reference_grid, assess, reference_svg, TABLES, torsion_atoms

st.set_page_config(page_title="PanBio",layout="wide")
st.title("PanBio")
st.caption(f"Molecular Structure Intelligence | v{__version__}")
st.write("Explore molecular structure, structural geometry, interactions and molecular dynamics.")
LIMIT=15*1024*1024

def fetch_pdb(pid):
    if not re.fullmatch(r"[0-9][A-Za-z0-9]{3}",pid): raise ValueError("Enter a four-character PDB ID.")
    with requests.get(f"https://files.rcsb.org/download/{pid.upper()}.pdb",stream=True,timeout=(10,30),allow_redirects=False) as res:
        res.raise_for_status()
        if res.status_code!=200: raise ValueError("Unexpected RCSB response")
        data=bytearray()
        for chunk in res.iter_content(65536):
            data.extend(chunk)
            if len(data)>LIMIT: raise ValueError("Structure exceeds 15 MB.")
    return bytes(data)

def csv_bytes(rows):
    if not rows: return b""
    s=StringIO()
    writer=csv.DictWriter(s,fieldnames=list(rows[0]))
    writer.writeheader();writer.writerows(rows)
    return s.getvalue().encode("utf-8")

def export(rows,name):
    if rows: st.download_button("Download CSV",csv_bytes(rows),name,"text/csv",key=name)

def show_svg(svg,name):
    if isinstance(svg, bytes):
        st.image(svg,use_container_width=True)
        st.download_button("Download PNG",svg,file_name=Path(name).with_suffix(".png").name,mime="image/png",key=name)
        return
    st.image("data:image/svg+xml;base64,"+base64.b64encode(svg.encode()).decode(),use_container_width=True)
    st.download_button("Download SVG",svg,file_name=name,mime="image/svg+xml",key=name)

def clean(rows):
    return [{k:v for k,v in r.items() if k!="indices"} for r in rows]

@st.cache_data(ttl=300,show_spinner=False)
def installed_dssp():
    try: return dssp_info()[1]
    except Exception as e: return f"Unavailable: {e}"

with st.sidebar:
    st.header("Analysis workspace")
    page=st.radio("Module",["Structure explorer","Secondary structure","Beta-sheet topology","Loops & beta turns","Interactions","Structural geometry","Multi-structure comparison","Binding pocket detection","All-atom validation","MD trajectories","Methods & learning"])
    st.divider()
    if page not in ("Multi-structure comparison","Binding pocket detection","All-atom validation","MD trajectories","Methods & learning"):
        st.header("Structure input")
        source=st.radio("Source",["RCSB PDB ID","Upload PDB"])
        pid=st.text_input("PDB ID","1HCK") if source=="RCSB PDB ID" else ""
        upload=st.file_uploader("Coordinate file",type=["pdb","ent"]) if source=="Upload PDB" else None
        go=st.button("Analyse structure",type="primary")
        st.caption("First model; legacy PDB. DSSP 4 recommended.")
        st.caption(f"DSSP engine: {installed_dssp()}")
    else:
        go=False
    st.divider()
    with st.expander("Figentra figure settings"):
        fw=st.number_input("Width [mm]",min_value=90,max_value=300,value=130,step=10)
        fh=st.number_input("Height [mm]",min_value=80,max_value=300,value=100,step=10)
        fs=st.slider("Font scale",0.8,1.5,1.0,0.1)
        fc=st.color_picker("Data colour","#184E77")
        st.caption("Applies to quantitative PNG plots (600 dpi). Topology diagrams retain their semantic SVG layout and colours.")
    configure_figures(fw,fh,fs,fc,output_format="png")
    st.header("3D display")
    mode=st.selectbox("Representation",["Cartoon","Sticks","C-alpha trace"])
    height=st.slider("Viewer height (px)",360,820,520,40)
    ligands=st.checkbox("Show non-water hetero atoms",value=True)
    st.caption("3D viewer requires WebGL and access to the 3Dmol.js CDN.")

def figure_settings():
    return dict(width_mm=fw,height_mm=fh,font_scale=fs,color=fc,format="png",dpi=600)

def full_zip_control(key,name,builder):
    settings=figure_settings()
    current=st.session_state.get(key)
    if current is not None and current[0]!=settings:
        st.session_state.pop(key,None)
    if st.button("Prepare full ZIP",key=key+"_prepare"):
        st.session_state.pop(key,None)
        try:
            with st.spinner("Building full results archive…"):
                archive=builder(settings)
            st.session_state[key]=(settings,archive)
        except Exception as e:
            st.error(f"ZIP export failed: {e}")
    current=st.session_state.get(key)
    if current is not None:
        from zipfile import ZipFile
        from io import BytesIO
        import json
        with ZipFile(BytesIO(current[1])) as z:
            manifest=json.loads(z.read("manifest.json"))
        incomplete=[f"{k}: {v}" for k,v in manifest["sections"].items() if v.startswith("Incomplete:")]
        if incomplete:
            st.warning("Some sections could not be generated. See manifest.json: "+"; ".join(incomplete))
        st.download_button("Download full ZIP",current[1],archive_name(name),"application/zip",key=key+"_download")
        st.caption(f"{len(manifest['files'])+1} files · {len(current[1])/1048576:.2f} MB")

if go:
    for k in ("result","contacts","geom","coords","chain_filter","static_full_zip"):
        st.session_state.pop(k,None)
    try:
        if source=="Upload PDB" and not upload: raise ValueError("Select a PDB file.")
        data=fetch_pdb(pid.strip()) if source=="RCSB PDB ID" else upload.getvalue()
        if len(data)>LIMIT: raise ValueError("Structure exceeds 15 MB.")
        if not any(line.startswith(b"ATOM  ") for line in data.splitlines()): raise ValueError("No PDB ATOM records found.")
        with st.spinner("Running DSSP..."):
            rows,bridges,hb,raw=run_dssp(data)
        st.session_state["result"]=(pid.strip().upper() if source=="RCSB PDB ID" else upload.name,rows,bridges,hb,raw,data)
    except Exception as e: st.error(str(e))

def render(data,rows,focus=(),links=(),highlight_atoms=()):
    try:
        html=viewer_html(data,rows,focus,links,height,mode,ligands,highlight_atoms)
        components.html(html,height=height+70,scrolling=False)
    except Exception as e:
        st.error(f"3D viewer: {e}")

def get_geometry(data,rows):
    if "geom" not in st.session_state:
        st.session_state["geom"]=structure_geometry(data,rows)
    return st.session_state["geom"]

def get_coords(data):
    if "coords" not in st.session_state: st.session_state["coords"]=coordinate_map(data)
    return st.session_state["coords"]

def link_for(data,a,b):
    coords=get_coords(data)
    return [(coords[a],coords[b])] if a in coords and b in coords else []

def choose_element(groups,key):
    return st.selectbox("Select structural element",groups,key=key,
                         format_func=lambda g:f'{g["element"]} | {g["assignment"]} | {g["start"]}–{g["end"]} ({g["length"]} residues)')

def element_detail(g,rows,hb):
    selected=[r for r in rows if r["index"] in set(g["indices"])]
    labels={label(r) for r in selected}
    bonds=[b for b in hb if b["donor"] in labels or b["acceptor"] in labels]
    st.markdown(f'**{g["assignment"]} — {g["chain"]}:{g["start"]}–{g["end"]}**')
    st.write(EXPLANATIONS[g["code"]])
    a,b,c=st.columns(3)
    a.metric("Residues",g["length"])
    b.metric("DSSP ASA sum (Å²)",g["asa_A2"])
    c.metric("H-bond candidates",len(bonds))
    if g["orientation"]: st.write("Bridge orientation:",g["orientation"])
    with st.expander("Residue assignments and backbone H-bond candidates"):
        st.dataframe(selected,hide_index=True,use_container_width=True)
        st.dataframe(bonds,hide_index=True,use_container_width=True)

def md_page():
    st.header("Molecular dynamics trajectories")
    st.write("Analyse existing GROMACS or other compatible trajectories. This module does not run a simulation.")
    st.warning("Make the protein whole and remove periodic-boundary jumps before analysis. Topology and trajectory must have identical atom order. Verify your input externally; PanBio does not infer PBC corrections.")
    a,b=st.columns(2)
    top=a.file_uploader("Matching topology / coordinates (PDB or GRO)",type=["pdb","gro"],key="mdtop")
    traj=b.file_uploader("Trajectory (XTC, TRR or DCD)",type=["xtc","trr","dcd"],key="mdtraj")
    a,b,c=st.columns(3)
    stride=a.number_input("Frame stride",min_value=1,max_value=10000,value=1,step=1)
    cap=b.number_input("Maximum sampled frames",min_value=1,max_value=500,value=200,step=10)
    sec=c.checkbox("Secondary structure per frame",value=True)
    st.caption("Cloud limits: 15 MB topology, 200 MB trajectory, 100,000 total atoms, 20,000 protein atoms, 500 sampled frames.")
    if st.button("Analyse trajectory",type="primary"):
        st.session_state.pop("md_result",None)
        st.session_state.pop("md_full_zip",None)
        if not top or not traj: st.error("Select both files.")
        else:
            try:
                with st.spinner("Reading sampled protein frames and calculating observables..."):
                    result=analyse_trajectory(top.getvalue(),Path(top.name).suffix.lower(),
                                              traj.getvalue(),Path(traj.name).suffix.lower(),
                                              stride=int(stride),max_frames=int(cap),secondary=sec)
                st.session_state["md_result"]=(top.name,traj.name,result)
            except Exception as e: st.error(str(e))
    if "md_result" not in st.session_state: return
    tn,fn,result=st.session_state["md_result"]
    st.subheader(f"Results: {fn}")
    st.caption("Full ZIP contains all computed MD tables and plots; original trajectory and topology are excluded.")
    full_zip_control("md_full_zip",fn,lambda settings:trajectory_zip(tn,fn,result,settings=settings))
    st.caption(f"Topology: {tn} · stride {result['stride']} · C-alpha fit to first sampled frame")
    a,b,c=st.columns(3)
    a.metric("Sampled frames",result["n_frames"]);b.metric("Protein atoms",result["n_protein_atoms"]);c.metric("C-alpha atoms",result["n_ca"])
    if result["cap_reached"]: st.info("Sampled-frame cap reached. The trajectory may contain additional frames.")
    frames=result["frames"]; residues=result["residues"]
    if len(frames)<2: st.warning("RMSF from one frame is zero by definition; it is not a measure of flexibility.")
    x=[r["sampled_frame"] for r in frames]
    for key,title in [("RMSD_nm","C-alpha RMSD"),("Rg_nm","Protein radius of gyration")]:
        show_svg(xy_svg(x,[r[key] for r in frames],title,"Sampled source frame","nm"),key+".svg")
    show_svg(xy_svg([r["residue_index"] for r in residues],[r["RMSF_nm"] for r in residues],
                    "C-alpha RMSF","Protein topology residue index (0-based)","nm"),"RMSF_nm.svg")
    if "helix_pct" in frames[0]:
        st.subheader("Secondary structure composition")
        import pandas as pd
        st.line_chart(pd.DataFrame(frames),x="sampled_frame",y=["helix_pct","strand_pct","coil_pct"])
        for key,title in [("helix_pct","Helical fraction"),("strand_pct","Beta-strand fraction"),("coil_pct","Coil fraction")]:
            if any(r["DSSP_assigned_residues"] for r in frames):
                with st.expander(f"{title} — PNG"):
                    show_svg(xy_svg(x,[r[key] for r in frames],title,"Sampled source frame","%"),key+".svg")
        st.caption("MDTraj simplified DSSP (H/E/C); non-assigned NA residues excluded from percentages. Not the external mkdssp output.")
    st.dataframe(frames,hide_index=True,use_container_width=True);export(frames,"trajectory_frames.csv")
    st.dataframe(residues,hide_index=True,use_container_width=True);export(residues,"trajectory_rmsf.csv")
    st.caption("RMSD relative to first sampled frame; RMSF about the fitted mean; Rg mass-weighted across protein atoms. Units: nm; XTC/TRR time in ps when present. DCD uses frame index. Neither a plateau nor low RMSD alone proves equilibrium.")

def comparison_page():
    st.header("Multi-structure comparison")
    st.caption("First model in each PDB; choose one homologous chain per file. Global BLOSUM62 alignment defines residue correspondence; all RMSDs use the same common C-alpha positions. The first selected reference defines the overlay frame.")
    uploads=st.file_uploader("Upload 2–6 PDB models",type=["pdb","ent"],accept_multiple_files=True,key="compare_upload")
    if not 2<=len(uploads)<=6:
        st.info("Upload two to six structures to compare.")
        return
    import hashlib
    payloads=[(u.name,u.getvalue()) for u in uploads]
    if any(len(data)>LIMIT for _,data in payloads):
        st.error("Each structure must be at most 15 MB.")
        return
    names=[name for name,_ in payloads]
    if len(set(names))!=len(names):
        st.error("Use unique file names.")
        return
    reference=st.selectbox("Reference structure",names)
    inputs=[]
    try:
        for i,(name,data) in enumerate(payloads):
            options=comparison_chains(data)
            if not options: raise ValueError(name+": no canonical protein chain")
            chain=st.selectbox("Chain — "+name,options,format_func=lambda c:c.strip() or "(blank)",key="compare_chain_"+str(i))
            inputs.append((name,data,chain))
    except Exception as e:
        st.error(str(e));return
    inputs.sort(key=lambda x:x[0]!=reference)
    fingerprint=tuple((n,hashlib.sha256(d).hexdigest(),c) for n,d,c in inputs)
    previous=st.session_state.get("comparison_result")
    if previous and previous[0]!=fingerprint:
        st.session_state.pop("comparison_result",None)
        st.session_state.pop("comparison_archive",None)
    if st.button("Compare structures",type="primary"):
        st.session_state.pop("comparison_result",None)
        st.session_state.pop("comparison_archive",None)
        try:
            with st.spinner("Aligning sequences and fitting the common C-alpha core…"):
                result=compare(inputs)
            st.session_state["comparison_result"]=(fingerprint,result)
        except Exception as e:
            st.error(str(e))
    if "comparison_result" not in st.session_state:return
    result=st.session_state["comparison_result"][1]
    st.metric("Common C-alpha positions",result["summary"][0]["common_CA"])
    st.dataframe(result["summary"],hide_index=True,use_container_width=True)
    import pandas as pd
    matrix=pd.DataFrame(0.,index=result["names"],columns=result["names"])
    for r in result["pairs"]:
        matrix.loc[r["model_a"],r["model_b"]]=matrix.loc[r["model_b"],r["model_a"]]=r["RMSD_A"]
    st.subheader("Pairwise C-alpha RMSD [Å]")
    st.dataframe(matrix.round(3),use_container_width=True)
    components.html(overlay_html(result,height),height=height+55)
    model=st.selectbox("Deviation profile",result["names"][1:])
    dev=[r for r in result["deviations"] if r["model"]==model]
    show_svg(xy_svg([r["reference_position"] for r in dev],[r["CA_deviation_A"] for r in dev],"C-alpha deviation","Reference sequence position","Å"),"comparison_deviation.png")
    with st.expander("Inspect residue correspondence"):
        st.dataframe(result["mapping"],hide_index=True,use_container_width=True)
        export(result["mapping"],"comparison_residue_mapping.csv")
    st.subheader("Catalytic-site geometry / atom-pair distance")
    st.caption("Select literature-supported residue IDs and atom names yourself. Mapped residues and substitutions are shown; missing or ambiguous atoms are not measured. This is not automatic catalytic-site identification.")
    options=result["reference_residues"]
    a,b=st.columns(2)
    ra=a.selectbox("Reference residue A",options)
    rb=b.selectbox("Reference residue B",options,index=min(1,len(options)-1))
    aa=a.text_input("Atom A","CA").strip().upper()
    ab=b.text_input("Atom B","CA").strip().upper()
    site=site_distances(result,ra,aa,rb,ab)
    st.dataframe(site,hide_index=True,use_container_width=True)
    st.subheader("Active-site interaction network")
    st.caption("Choose literature-supported reference residues. Geometry is evaluated on mapped residues in every model; no catalytic identity, protonation or hydrogen positions are inferred.")
    selection_mode=st.radio("Active-site selection method",["Paste residue IDs","Select individually"],horizontal=True)
    selection_valid=True
    if selection_mode=="Paste residue IDs":
        text=st.text_area("Paste reference residue IDs",placeholder="106, 198, 201, 269, 339, 413",help="Use comma, semicolon, space or newline separators. For explicit chain IDs use A:106, A:198. Insertion codes are supported, e.g. A:198A.")
        try:
            chosen=parse_residue_selection(text,options)
        except ValueError as e:
            chosen=[]
            selection_valid=False
            st.error(str(e))
    else:
        chosen=st.multiselect("Active-site reference residues",options,max_selections=30,key="active_site_residues")
    if chosen:
        identities={r["reference_residue"]:r["reference_aa"] for r in result["mapping"] if r["model"]==result["names"][0]}
        st.write(f"Selected {len(chosen)} unique reference residues:",", ".join(f"{k} ({identities.get(k,'?')})" for k in chosen))
        common={r["reference_residue"] for r in result["mapping"] if r["model"]==result["names"][0] and r["used_in_fit"]}
        n_common=sum(k in common for k in chosen)
        st.caption(f"Common C-alpha coverage: {n_common}/{len(chosen)} selected positions.")
        if n_common<len(chosen):
            st.warning("Some selected residues lack a matched C-alpha atom across models. Inspect coverage before interpretation.")
        if n_common<3:
            st.warning("Fewer than three common C-alpha positions: local rigid-fit RMSD cannot be calculated.")
    network=None
    if len(chosen)>=2:
        try:
            network=analyze_site(result,chosen)
            st.write("Common active-site C-alpha positions:",len(network["common_CA"]))
            st.dataframe(network["rmsd"],hide_index=True,use_container_width=True)
            st.caption("Global-fit site RMSD retains the whole-protein fit; local-refit RMSD measures internal site geometry after a separate site fit (at least three noncollinear C-alpha atoms).")
            components.html(site_overlay(result,network,height),height=height+55)
            for key,label_text in (("coverage","Residue mapping and coverage"),("distances","Pairwise minimum heavy-atom and C-alpha distances"),("torsions","Side-chain chi torsions"),("interactions","Hydrogen-bond and salt-bridge candidates")):
                with st.expander(label_text,expanded=key=="interactions"):
                    records=network[key]
                    if records:
                        st.dataframe(records,hide_index=True,use_container_width=True)
                        export(records,"active_site_"+key+".csv")
                    else:
                        st.info("No records meet the available geometry criteria.")
            st.caption("Hydrogen-bond screen: donor–acceptor distance ≤3.5 Å; explicit attached H, when present, must also give D–H···A angle ≥120° and H···A distance ≤2.6 Å. Without hydrogen coordinates only distance candidates are reported. Salt bridges use standard Arg/Lys–Asp/Glu ionisation assumptions and ≤4 Å. Side-chain torsions are not rotamer validation; symmetry-equivalent atom labels can differ.")
        except Exception as e:
            st.error("Active-site analysis: "+str(e))
    else:
        st.info("Select at least two reference residues for network analysis.")
    site_key=(ra,aa,rb,ab,tuple(chosen),selection_valid)
    if st.session_state.get("comparison_site_key")!=site_key:
        st.session_state.pop("comparison_archive",None)
        st.session_state["comparison_site_key"]=site_key
    if selection_valid and (not chosen or network is not None):
        full_zip_control("comparison_archive","structure_comparison",lambda settings:comparison_zip(result,site,settings,network=network))
    else:
        st.session_state.pop("comparison_archive",None)
        st.warning("Correct the active-site selection before preparing a full ZIP.")
    st.info("Pocket detection, rotamer validation and clashscore require separately validated engines; they are not calculated in this module.")

def castpfold_page():
    from panbio import castpfold
    st.caption("CASTpFold — remote geometric cavity prediction.")
    st.markdown("[CASTpFold server](https://cfold.bme.uic.edu/castpfold/)")
    upload=st.file_uploader("Protein coordinate file",type=["pdb","ent"],key="castp_input")
    radius=st.number_input("Probe radius (Å)",min_value=0.5,max_value=3.0,value=1.4,step=0.1)
    st.warning("The structure will be transmitted to the external CASTpFold server. Submit only authorized structures.")
    consent=st.checkbox("I authorize sending this structure to CASTpFold")
    import hashlib
    key=(hashlib.sha256(upload.getvalue()).hexdigest(),radius) if upload else None
    previous=st.session_state.get("castp_result")
    if previous and previous[0]!=key:
        st.session_state.pop("castp_result",None)
    if st.button("Submit CASTpFold prediction",disabled=not(upload and consent),type="primary"):
        st.session_state.pop("castp_result",None)
        try:
            with st.spinner("Submitting and retrieving CASTpFold results…"):
                result=castpfold.predict(upload.getvalue(),radius)
            st.session_state["castp_result"]=(key,result)
        except Exception as e:
            st.error(str(e))
    saved=st.session_state.get("castp_result")
    if not saved or saved[0]!=key:return
    table,groups,archive=saved[1]
    st.success(f"Retrieved {len(table)} pocket geometry records")
    st.dataframe(table,hide_index=True,use_container_width=True)
    st.download_button("Download geometry CSV",table.to_csv(index=False),"castpfold_geometry.csv","text/csv")
    pid=st.selectbox("Inspect pocket",sorted(groups),format_func=lambda p:f"Pocket {p}")
    group=groups[pid]
    st.write("Pocket-lining residue IDs:",", ".join(sorted(group["residues"])))
    raw=("\n".join(group["atoms"])+"\nEND\n").encode("ascii")
    st.download_button("Download pocket atoms PDB",raw,f"castpfold_pocket_{pid}.pdb","chemical/x-pdb")
    try:
        components.html(viewer_html(raw,[],height=height,mode="Sticks"),height=height+70)
    except Exception as e:st.warning(str(e))
    target=st.text_area("Functional residue IDs",placeholder="A:198, A:413",key="castp_targets")
    essential=st.text_input("Essential residue IDs",placeholder="A:198, A:413",key="castp_essential")
    if target.strip():
        try:
            rank=castpfold.rank_pockets(groups,pockets.parse_targets(target),pockets.parse_targets(essential) if essential.strip() else [])
            st.dataframe(rank,hide_index=True,use_container_width=True)
            st.download_button("Download functional ranking",rank.to_csv(index=False),"castpfold_ranking.csv","text/csv")
        except ValueError as e:st.error(str(e))
    st.caption("Grid bounds use pocket-lining atoms; inspect and validate before docking.")
    padding=st.number_input("Grid padding (Å)",min_value=0.0,max_value=20.0,value=5.0)
    import pandas as pd
    box=castpfold.grid(group,padding)
    grid=pd.DataFrame([dict(receptor=upload.name.rsplit(".",1)[0]+".pdbqt",**box)])
    st.dataframe(grid,hide_index=True)
    st.download_button("Download docking grid",grid.to_csv(index=False),"castpfold_grid.csv","text/csv")
    st.download_button("Download original CASTpFold ZIP",archive,"castpfold_results.zip","application/zip")


def pocket_page():
    st.header("Binding pocket detection")
    engine=st.radio("Prediction engine",["DoGSite3","CASTpFold"],horizontal=True)
    if engine=="CASTpFold":
        castpfold_page()
        return
    st.caption("ProteinsPlus DoGSite3 — remote geometric cavity prediction and druggability descriptors.")
    st.markdown("[API documentation](https://proteins.plus/help/dogsite3_rest) · [Service privacy policy](https://proteins.plus/)")
    source=st.radio("Pocket input",["Public PDB ID","Custom PDB file"],horizontal=True)
    upload=None
    if source=="Public PDB ID":
        pid=st.text_input("Public PDB identifier","1HCK",key="pocket_pid").strip().lower()
        allowed=bool(re.fullmatch(r"[0-9][a-z0-9]{3}",pid))
    else:
        upload=st.file_uploader("Protein coordinate file",type=["pdb","ent"],key="pocket_input")
        st.warning("Custom structures are transmitted to the external ProteinsPlus server. Do not submit confidential or unpublished structures without authorization.")
        consent=st.checkbox("I authorize sending this structure to ProteinsPlus")
        allowed=upload is not None and consent
        pid=""
    chain=st.text_input("Chain ID (blank for all chains)",key="pocket_chain").strip()
    sub=st.checkbox("Include subpockets",value=False,key="pocket_sub")
    if st.button("Submit pocket prediction",disabled=not allowed,type="primary"):
        for k in ("pocket_job","pocket_upload","pocket_result","pocket_zip","pocket_selected","pocket_ranking"):
            st.session_state.pop(k,None)
        try:
            name=upload.name if upload is not None else pid
            if upload is not None:
                code,obj=pockets.upload_pdb(upload.getvalue())
                if code==202:
                    st.session_state["pocket_upload"]=(name,obj,chain,sub)
                else:
                    job,_=pockets.submit(pockets.upload_id(obj),chain,sub)
                    st.session_state["pocket_job"]=(name,job)
            else:
                job,_=pockets.submit(pid,chain,sub)
                st.session_state["pocket_job"]=(name,job)
        except Exception as e:st.error(str(e))
    if "pocket_upload" in st.session_state:
        name,obj,c,sp=st.session_state["pocket_upload"]
        st.info("Custom structure registration is pending.")
        if st.button("Check upload status"):
            try:
                location=obj.get("location")
                if not location:
                    raise ValueError("No upload-status URL returned; inspect response before submitting again.")
                code,response=pockets.request_json("GET",location)
                if code==200:
                    identifier=pockets.upload_id(response if any(k in response for k in ("id","pdbCode","pdb_id")) else obj)
                    job,_=pockets.submit(identifier,c,sp)
                    st.session_state["pocket_job"]=(name,job)
                    st.session_state.pop("pocket_upload",None)
                else:
                    st.info("Registration still processing.")
            except Exception as e:st.error(str(e))
        with st.expander("Upload API response"):st.json(obj)
    if "pocket_job" not in st.session_state:return
    name,job=st.session_state["pocket_job"]
    st.write("Submitted structure:",name)
    st.code(job)
    if st.button("Check pocket prediction status"):
        try:
            code,meta=pockets.status(job)
            if code==202:st.info("Prediction still processing on ProteinsPlus.")
            else:
                table=pockets.fetch_file(meta["result_table"])
                st.session_state["pocket_result"]=(meta,table)
                st.session_state.pop("pocket_zip",None)
                st.session_state.pop("pocket_ranking",None)
        except Exception as e:st.error(str(e))
    if "pocket_result" not in st.session_state:return
    meta,table=st.session_state["pocket_result"]
    st.success("Pocket prediction results retrieved.")
    try:
        df=pockets.pocket_table(table)
        st.dataframe(df,use_container_width=True,hide_index=True)
        st.download_button("Download pocket descriptors CSV",df.to_csv(index=False),"pocket_descriptors.csv","text/csv")
    except Exception as e:st.warning(str(e))
    st.download_button("Download original descriptor table",table,"descriptors.tsv","text/plain")
    urls=meta.get("residues") or []
    if urls:
        selected=st.selectbox("Pocket residue file",urls,format_func=lambda u:u.rsplit("/",1)[-1])
        if st.button("Inspect pocket residues"):
            try:
                raw=pockets.fetch_file(selected)
                st.session_state["pocket_selected"]=(selected,raw)
            except Exception as e:st.error(str(e))
        current=st.session_state.get("pocket_selected")
        if current and current[0]==selected:
            st.write("Predicted pocket residue IDs:",", ".join(pockets.residue_ids(current[1])))
            st.download_button("Download pocket residues PDB",current[1],"pocket_residues.pdb","chemical/x-pdb")
            try:
                components.html(viewer_html(current[1],[],height=height,mode="Sticks"),height=height+70)
            except Exception as e:st.warning(str(e))
    st.subheader("Functional pocket ranking")
    st.caption("Enter known functional residues using explicit chain:residue IDs in this submitted structure. Ranking prioritises essential residue hits, then total target hits. This is not a druggability score.")
    target_text=st.text_area("Functional residue IDs",placeholder="A:106, A:198, A:201, A:269, A:339, A:413",key="pocket_targets")
    essential_text=st.text_input("Essential residue IDs (optional)",placeholder="A:198, A:413",key="pocket_essential")
    ranking_key=(job,target_text,essential_text)
    previous=st.session_state.get("pocket_ranking")
    if previous is not None and previous[0]!=ranking_key:
        st.session_state.pop("pocket_ranking",None)
        st.session_state.pop("pocket_zip",None)
    valid=True
    targets=[]; essential=[]
    if target_text.strip() or essential_text.strip():
        try:
            targets=pockets.parse_targets(target_text)
            essential=pockets.parse_targets(essential_text) if essential_text.strip() else []
            if not set(essential)<=set(targets):raise ValueError("Essential residues must also appear in the functional residue list.")
        except ValueError as e:
            st.error(str(e));valid=False
    if st.button("Rank pockets by functional coverage",disabled=not(valid and targets)):
        st.session_state.pop("pocket_ranking",None)
        st.session_state.pop("pocket_zip",None)
        try:
            with st.spinner("Matching pocket-lining residues…"):
                ranking=pockets.functional_ranking(meta,table,targets,essential)
            st.session_state["pocket_ranking"]=(ranking_key,ranking)
        except Exception as e:st.error(str(e))
    current=st.session_state.get("pocket_ranking")
    ranking=current[1] if current and current[0]==ranking_key else None
    if ranking is not None:
        st.dataframe(ranking["rows"],hide_index=True,use_container_width=True)
        export(ranking["rows"],"functional_pocket_ranking.csv")
        with st.expander("Residue membership matrix"):
            import pandas as pd
            membership=pd.DataFrame(ranking["membership"])
            st.dataframe(membership.pivot(index="pocket",columns="residue",values="present"),use_container_width=True)
            export(ranking["membership"],"functional_residue_membership.csv")
        if not ranking["complete"]:
            st.warning("Incomplete pocket files: final ranks withheld. "+ "; ".join(ranking["errors"]))
        else:
            leaders=[r["pocket"] for r in ranking["rows"] if r["functional_rank"]==1 and r["target_hits"]>0]
            if leaders:st.write("Highest functional coverage:",", ".join(leaders))
            else:st.info("No detected pocket contains a selected functional residue.")
    try:
        descriptors=pockets.pocket_table(table)
        if not any(re.sub(r"[^a-z]","",str(c).lower()) in ("drugscore","druggability","druggabilityscore") for c in descriptors.columns):
            st.info("This API result does not contain an explicit druggability score. No score has been inferred.")
    except Exception:pass
    if valid and (not targets or ranking is not None):
        full_zip_control("pocket_zip",name+"_DoGSite3",lambda settings:pockets.pocket_archive(name,job,meta,table,ranking=ranking))
    else:
        st.session_state.pop("pocket_zip",None)
        st.info("Complete functional ranking before preparing a ZIP, or clear the residue inputs to export descriptors only.")
    st.caption("Predicted cavities are not confirmed catalytic sites. Drug scores are model predictions, not measured binding affinities.")

def molprobity_page():
    st.header("All-atom structural validation")
    st.caption("Native CCTBX/MolProbity reports; no approximate clashscore or rotamer classifications.")
    paths=molprobity.availability()
    if not paths["rotalyze"] or not paths["clashscore"]:
        from panbio import packed_runtime
        st.info("Native CCTBX is available as a prebuilt GitHub release. First-time setup downloads a large archive; no Conda solver is required.")
        if st.button("Install verified native runtime",key="mp_runtime_install"):
            status=st.empty()
            try:
                with st.spinner("Preparing GitHub CCTBX runtime"):
                    packed_runtime.install(status.info)
                st.rerun()
            except Exception as exc:
                st.error(f"Native runtime installation unavailable: {exc}")
    st.dataframe([{"Engine":k,"Availability":("Ready (derived score)" if k=="molprobity_score" else "Installed") if v else "Unavailable"} for k,v in paths.items()],hide_index=True)
    if not all(paths.values()):
        st.warning("Some native CCTBX dispatchers are unavailable. Use the CCTBX-enabled deployment; installing Python bindings alone is not sufficient.")
    uploads=st.file_uploader("Upload PDB structures (1–20 files)",type=["pdb","ent"],accept_multiple_files=True,key="mp_upload")
    total_bytes=sum(u.size for u in uploads)
    batch_ok=0<len(uploads)<=molprobity.MAX_BATCH_MODELS and total_bytes<=molprobity.MAX_BATCH_BYTES
    st.caption(f"{len(uploads)} selected · {total_bytes/1024**2:.2f} MiB · sequential processing · one coordinate model per file")
    if uploads and not batch_ok:
        st.error("Maximum 20 structures and 60 MiB combined input per batch.")
    selected=st.multiselect("Validation engines",list(paths),default=[k for k in ("rotalyze","clashscore","ramalyze","cbetadev","molprobity_score") if paths[k]],format_func=lambda k:"MolProbity composite score (Clashscore2)" if k=="molprobity_score" else k,key="mp_engines_v2")
    st.caption("MolProbity composite score uses the published CCTBX formula and native Ramalyze, Rotalyze and Clashscore2 results; it is not the full legacy MolProbity command. Required components run automatically.")
    import hashlib
    signature=(tuple((u.name,hashlib.sha256(u.getvalue()).hexdigest()) for u in uploads),tuple(selected))
    saved=st.session_state.get("mp_results")
    if saved and saved[0]!=signature:
        st.session_state.pop("mp_results",None)
        saved=None
    if st.button("Run native structural validation",disabled=not(batch_ok and selected and any(paths[k] for k in selected))):
        st.session_state.pop("mp_results",None)
        saved=None
        try:
            bar=st.progress(0.0,text="Preparing batch")
            def batch_progress(done,total,name):
                bar.progress(done/total,text=f"{done}/{total} processed · {name}")
            with st.spinner("Running native validation engines sequentially"):
                results=molprobity.validate_batch([(u.name,u.getvalue()) for u in uploads],selected,progress=batch_progress)
            bar.progress(1.0,text="Batch finished; review individual engine statuses.")
            saved=(signature,results)
            st.session_state["mp_results"]=saved
        except Exception as e:
            st.error(str(e))
    if not saved:return
    summary=[]
    st.subheader("Publication figures")
    from panbio import validation_figures as vf
    from io import BytesIO
    from zipfile import ZipFile
    import json
    metric_rows=vf.metrics(saved[1])
    st.dataframe(metric_rows,hide_index=True)
    export(metric_rows,"native_validation_summary.csv")
    st.caption("Native whole-model statistics; assessed counts may differ. Missing reports are not zero. Model IDs map to filenames above.")
    options=list(range(len(saved[1])))
    chosen=st.multiselect("Models for individual publication figures",options,
        default=options if len(options)<=3 else options[:1],
        format_func=lambda i:f"M{i+1:02d} — {saved[1][i][0]}",key="mp_figure_models")
    settings=figure_settings()
    figure_key=(signature,tuple(chosen),tuple(sorted(settings.items())))
    current=st.session_state.get("mp_publication")
    if current and current[0]!=figure_key:
        st.session_state.pop("mp_publication",None)
        current=None
    if current is None:
        try:
            with st.spinner("Preparing publication figures"):
                bundle=vf.publication_zip(saved[1],chosen,settings=settings)
            current=(figure_key,bundle)
            st.session_state["mp_publication"]=current
        except Exception as exc:
            st.error(f"Figure generation failed: {exc}")
    if current:
        with ZipFile(BytesIO(current[1])) as z:
            manifest=json.loads(z.read("manifest.json"))
            files=set(z.namelist())
            def display_figures(folder,definitions):
                for offset in range(0,len(definitions),2):
                    columns=st.columns(2)
                    for col,(kind,title) in zip(columns,list(definitions.items())[offset:offset+2]):
                        stem=f"{folder}/{kind}"
                        png=stem+".png"
                        with col:
                            st.markdown("**"+title+"**")
                            if png not in files:
                                st.caption(manifest["sections"].get(stem,"Native data unavailable"))
                                continue
                            image=z.read(png)
                            st.image(image,use_container_width=True)
                            name=stem.replace("/","_")
                            st.download_button("Download PNG",image,name+".png","image/png",key="mp_fig_"+name)
                            csvname=stem+".csv"
                            if csvname in files:
                                st.download_button("Download CSV",z.read(csvname),name+".csv","text/csv",key="mp_data_"+name)
            st.markdown("#### Comparative structural validation")
            display_figures("comparison",vf.COMPARISONS)
            for i in chosen:
                st.markdown(f"#### M{i+1:02d} — {saved[1][i][0]}")
                display_figures(f"models/M{i+1:02d}",vf.FIGURES)
            st.download_button("Download publication figures (ZIP)",current[1],"PanBio_Validation_Figures.zip","application/zip",key="mp_publication_zip")
            st.caption("600 dpi PNG · Figentra styling · CSV source data · figure captions · manifest")
    st.subheader("Batch results")
    st.download_button("Download all validation reports (ZIP)",molprobity.batch_validation_zip(saved[1]),"PanBio_MolProbity_Batch.zip","application/zip",key="mp_batch_zip")
    for idx,(name,data,results) in enumerate(saved[1]):
        st.subheader(name)
        for key,r in results.items():
            summary.append({"Structure":name,"Engine":key,"Execution status":r["status"]})
            with st.expander(key+" — "+r["status"]):
                st.code(r["stdout"] or "No native output",language="text")
                if r["stderr"]:st.code(r["stderr"],language="text")
                st.download_button("Download native report",r["stdout"],key+".txt","text/plain",key=f"mp_report_{idx}_{key}")
        st.download_button("Download validation ZIP",molprobity.validation_zip(name,data,results),archive_name(name+"_MolProbity"),"application/zip",key=f"mp_zip_{idx}")
    st.dataframe(summary,hide_index=True)
    st.caption("Execution completed means a native report was returned, not that the structure passed quality thresholds. Review native hydrogen handling, warnings and model coverage.")

def methods_page():
    st.header("Methods & learning")
    st.markdown("""
**Secondary structure:** DSSP derives assignments from coordinates and empirical backbone hydrogen bonds. Beta-bridge orientation follows the case of the DSSP bridge label. Topology SVG arrows indicate N-to-C sequence direction; sheet links are derived from reported residue bridge pairs, not from sequence proximity.

**Beta-turn candidates:** Four peptide-connected residues; Cα(i)–Cα(i+3) < 7 Å; central residues non-helical, at least one not a beta strand/bridge. Ideal central phi/psi angles identify I, II, I′, II′ and VIII using three angles within 30° and the fourth within 45°. Closest matching angular template wins. Cis peptide candidates and unmatched geometries remain unclassified; this is a restricted classification, not a complete BetaTurnLib implementation.

**Geometry:** Phi/psi are computed from backbone coordinates; incomplete termini and chain breaks are omitted. DSSP ASA is absolute accessible surface area, not an MD SASA time series. B-factors are coordinate-file annotations, not direct flexibility or stability measurements. The Ramachandran plot is not a validation/outlier model.

**Interactions:** DSSP backbone donor/acceptor candidates use its empirical energy threshold < −0.5 kcal/mol. Salt bridge, disulfide and nonpolar contact screens use distance cutoffs of 4.0, 2.3 and 4.5 Å respectively. These are candidate geometries, not binding energies. Side-chain hydrogen-bond chemistry, protonation, solvent and ligand bonding are not fully resolved.

**Dynamics:** Protein atoms are retained, C-alpha atoms are used for least-squares fitting to the first sampled frame; RMSF is measured about the fitted mean. Rg uses atomic masses. MDTraj simplified DSSP is optional. Correct periodic-boundary conditions and verify atom order before upload.

**Scientific limits:** No thermodynamic stability, binding affinity, causal biological effect or convergence is inferred automatically. All static analyses use the supplied first coordinate model. No fabricated fallback data.
""")
    st.write("DSSP code explanations")
    st.table([{"Code":code,"Assignment":SS[code],"Interpretation":EXPLANATIONS[code]} for code in SS])
    st.markdown("[Kabsch & Sander, 1983](https://doi.org/10.1002/bip.360221211) · [DSSP](https://github.com/PDB-REDO/dssp) · [Beta-turn classification](https://pmc.ncbi.nlm.nih.gov/articles/PMC3357447/) · [MDTraj analysis reference](https://mdtraj.readthedocs.io/en/stable/analysis.html) · [3Dmol.js](https://3dmol.org/)")

if page=="All-atom validation":
    molprobity_page()
elif page=="Binding pocket detection":
    pocket_page()
elif page=="Multi-structure comparison":
    comparison_page()
elif page=="MD trajectories":
    md_page()
elif page=="Methods & learning":
    methods_page()
elif "result" not in st.session_state:
    st.info("Enter a PDB ID or upload a PDB coordinate file, then select Analyse structure. The MD module is independently accessible.")
else:
    name,rows,bridges,hb,raw,data=st.session_state["result"]
    st.subheader(name)
    st.caption("Full ZIP analyses all chains across static modules, regardless of the current chain filter. Includes the original PDB and raw DSSP.")
    full_zip_control("static_full_zip",name,lambda settings:structure_zip(name,rows,bridges,hb,raw,data,engine=installed_dssp(),settings=settings))
    chains=sorted({r["chain"] for r in rows})
    chain=st.selectbox("Chain filter",["All chains"]+chains,key="chain_filter")
    selected=[r for r in rows if chain=="All chains" or r["chain"]==chain]
    ids={r["index"] for r in selected}
    labs={label(r) for r in selected}
    all_groups=elements(rows)
    groups=[g for g in all_groups if g["chain"]==chain or chain=="All chains"]
    subset=[b for b in bridges if b["a"] in ids or b["b"] in ids]
    group_pairs=element_bridges(all_groups,subset)
    a,b,c,d=st.columns(4)
    a.metric("Assigned records",len(selected))
    b.metric("Alpha-helical residues",sum(r["code"]=="H" for r in selected))
    c.metric("Beta-bridge pairs",len(subset))
    d.metric("Structural elements",len(groups))

    if page=="Structure explorer":
        st.header("Interactive structure explorer")
        a,b=st.columns([3,2])
        with b:
            codes=st.multiselect("DSSP classes to highlight",list(SS),format_func=lambda k:SS[k])
            filtered=[g for g in groups if not codes or g["code"] in codes]
            options=["Entire selected structure"]+[g["element"] for g in filtered]
            pick=st.selectbox("Focus element",options)
            g=next((g for g in filtered if g["element"]==pick),None)
            if g: element_detail(g,rows,hb)
            else:
                st.caption("Select a class or element to highlight it in the 3D viewer.")
                st.dataframe([{"Assignment":SS[k],"Residues":sum(r["code"]==k for r in selected)} for k in SS],hide_index=True)
        with a:
            focus=g["indices"] if g else [r["index"] for r in selected if not codes or r["code"] in codes]
            if not focus: st.warning("No matching residues in this chain.")
            if focus:
                render(data,rows,() if len(focus)==len(rows) else focus)
        st.caption("Cartoon geometry is rendered by 3Dmol; colours follow actual DSSP assignments. Non-selected protein residues are grey.")
        show_svg(topology_svg(selected),"panbio_topology.svg")

    elif page=="Secondary structure":
        st.header("Secondary structure and residue topology")
        show_svg(topology_svg(selected),"panbio_topology.svg")
        st.dataframe(clean(groups),hide_index=True,use_container_width=True);export(clean(groups),"elements.csv")
        g=choose_element(groups,"ss_element")
        a,b=st.columns([3,2])
        with a: render(data,rows,g["indices"])
        with b: element_detail(g,rows,hb)
        with st.expander("Full residue assignment map and raw DSSP"):
            show_svg(sequence_svg(selected),"panbio_sequence.svg")
            st.dataframe(selected,hide_index=True,use_container_width=True);export(selected,"residues.csv")
            st.download_button("Download raw DSSP",raw,"structure.dssp","text/plain")

    elif page=="Beta-sheet topology":
        st.header("Parallel and antiparallel beta-strand relationships")
        if not group_pairs:
            st.info("No DSSP beta bridges associated with this chain.")
        else:
            show_svg(sheet_svg(group_pairs),"panbio_sheet_relationships.svg")
            st.dataframe(group_pairs,hide_index=True,use_container_width=True);export(group_pairs,"strand_relationships.csv")
            gp=st.selectbox("Select strand relationship",group_pairs,format_func=lambda r:f'{r["element_a"]} ↔ {r["element_b"]} | {r["orientation"]}')
            selected_groups=[g for g in all_groups if g["element"] in (gp["element_a"],gp["element_b"])]
            focus={i for g in selected_groups for i in g["indices"]}
            a,b=st.columns([3,2])
            with a: render(data,rows,focus)
            with b:
                st.write("**Orientation:**",gp["orientation"])
                st.write("Parallel: same N→C direction. Antiparallel: opposite N→C directions.")
                st.metric("Reported residue bridge pairs",gp["bridge_pairs"])
                st.dataframe(clean(selected_groups),hide_index=True)
                st.dataframe([v for v in subset if v["a"] in focus and v["b"] in focus and v["orientation"]==gp["orientation"]],hide_index=True)
            with st.expander("Individual DSSP bridge pairs"):
                show_svg(bridge_svg(subset),"panbio_beta_pairs.svg")
                st.dataframe(subset,hide_index=True,use_container_width=True);export(subset,"beta_pairs.csv")
        st.caption("Pairwise bridge evidence does not imply a single orientation for an entire sheet; both directions may coexist.")

    elif page=="Loops & beta turns":
        st.header("Loops, bends and geometric beta-turn candidates")
        loops=[g for g in groups if g["code"] in "-STP"]
        if loops:
            st.dataframe(clean(loops),hide_index=True,use_container_width=True);export(clean(loops),"nonhelical_elements.csv")
        else: st.info("No loop-like DSSP elements in this chain.")
        try:
            geometry,turns=get_geometry(data,rows)
            turns=[t for t in turns if t["start"] in labs]
            if turns:
                st.write("**Candidate beta-turn types**")
                counts=Counter(t["type"] for t in turns)
                st.dataframe([{"Type":k,"Candidates":v} for k,v in sorted(counts.items())],hide_index=True)
                st.dataframe(clean(turns),hide_index=True,use_container_width=True);export(clean(turns),"beta_turn_candidates.csv")
                t=st.selectbox("Select a four-residue turn",turns,format_func=lambda r:f'{r["start"]} → {r["end"]} | {r["type"]}')
                a,b=st.columns([3,2])
                with a: render(data,rows,t["indices"])
                with b:
                    st.metric("C-alpha end distance (Å)",t["CA_distance_A"])
                    st.write("**Candidate type:**",t["type"])
                    st.table([{"Position":"i+1","Phi (°)":t["phi_i1"],"Psi (°)":t["psi_i1"]},{"Position":"i+2","Phi (°)":t["phi_i2"],"Psi (°)":t["psi_i2"]}])
                    st.write("Candidates can overlap. This is a geometric classification, not a stability estimate.")
            else: st.info("No candidates satisfied the stated beta-turn geometry criteria.")
        except Exception as e: st.error(f"Geometry analysis: {e}")
        if loops:
            g=choose_element(loops,"loop_element")
            with st.expander("Inspect an individual loop-like element"):
                render(data,rows,g["indices"]);element_detail(g,rows,hb)

    elif page=="Interactions":
        st.header("Intramolecular interaction explorer")
        bonds=[b for b in hb if b["donor"] in labs or b["acceptor"] in labs]
        kind=st.radio("Interaction type",["Backbone hydrogen bonds","Geometric contacts"],horizontal=True)
        if kind=="Backbone hydrogen bonds":
            st.dataframe(bonds,hide_index=True,use_container_width=True);export(bonds,"backbone_hbonds.csv")
            if bonds:
                bond=st.selectbox("Select donor → acceptor",bonds,format_func=lambda b:f'{b["donor"]} → {b["acceptor"]} | {b["dssp_energy_kcal_mol"]} kcal/mol')
                a,b=(bond["donor"],"N"),(bond["acceptor"],"O")
                focus=[r["index"] for r in rows if label(r) in (a[0],b[0])]
                render(data,rows,focus,link_for(data,a,b))
                st.caption("Gold connector represents donor N to acceptor O, not an explicit hydrogen atom. DSSP energy is empirical, not binding energy.")
            else: st.info("No DSSP backbone H-bond candidates for this selection.")
        else:
            if st.button("Calculate protein geometric contacts"):
                try:
                    with st.spinner("Screening contacts..."): st.session_state["contacts"]=contact_screen(data)
                except Exception as e: st.error(str(e))
            if "contacts" in st.session_state:
                contacts=[r for r in st.session_state["contacts"] if contact_atom(r["atom_a"])[0] in labs or contact_atom(r["atom_b"])[0] in labs]
                kinds=sorted({r["type"] for r in contacts})
                if kinds:
                    types=st.multiselect("Contact classes",kinds,default=kinds)
                    contacts=[r for r in contacts if r["type"] in types]
                st.dataframe(contacts,hide_index=True,use_container_width=True);export(contacts,"contacts.csv")
                if contacts:
                    i=st.number_input("Inspect contact row (1-based)",min_value=1,max_value=len(contacts),value=1,step=1)
                    contact=contacts[int(i)-1];a,b=contact_atom(contact["atom_a"]),contact_atom(contact["atom_b"])
                    focus=[r["index"] for r in rows if label(r) in (a[0],b[0])]
                    st.write("**",contact["type"],"**",f' — {contact["distance_A"]} Å')
                    render(data,rows,focus,link_for(data,a,b))
            st.caption("Geometric candidates only: salt bridge ≤4 Å; nonpolar carbon ≤4.5 Å; S–S ≤2.3 Å. No thermodynamic stability is inferred.")

    elif page=="Structural geometry":
        st.header("Backbone geometry and exposure")
        st.subheader("Backbone stereochemistry — experimental preview")
        st.caption("First model, canonical residues; explicit TER and distance-screened peptide links. Missing or ambiguous defining atoms are not assessed. Omega is assigned to the following residue.")
        try:
            bb=[r for r in backbone_records(data) if chain=="All chains" or r["chain"]==(chain.strip() or "_")]
            if bb:
                pc=Counter(r["peptide_class"] for r in bb)
                st.write("Peptide bond counts:",dict(pc))
                st.dataframe(bb,hide_index=True,use_container_width=True)
                export(bb,"complete_backbone_torsions.csv")
                st.caption("Cis: |omega| < 30°; trans: |omega| > 150°; other measured values: twisted. These flags are not proof of modelling errors.")
                inspect=st.selectbox("Inspect residue backbone",bb,format_func=lambda r:r["residue"]+" "+r["aa"])
                kind=st.radio("Torsion",["phi","psi","omega"],horizontal=True)
                atom_refs=torsion_atoms(inspect,kind)
                if atom_refs:
                    angle=inspect["omega_in_deg" if kind=="omega" else kind+"_deg"]
                    st.metric(kind.capitalize()+" (degrees)",f"{angle:.2f}")
                    st.write(" → ".join(key+" "+name for key,name in atom_refs))
                    st.caption("Orange spheres: four defining atoms. Dashed line: central bond. Omega uses the preceding peptide bond.")
                    focus_keys={key for key,name in atom_refs}
                    render(data,rows,[r["index"] for r in rows if label(r) in focus_keys],
                           link_for(data,atom_refs[1],atom_refs[2]),highlight_atoms=atom_refs)
                else:
                    st.info("This torsion is undefined or unavailable from unambiguous coordinates.")
                if st.checkbox("Enable Top8000 reference assessment (downloads pinned reference grids)",value=True):
                    try:
                        grids={k:reference_grid(k) for k in TABLES}
                        evaluated=assess(bb,grids)
                        counts=Counter(r["rama_class"] for r in evaluated)
                        n=sum(counts[k] for k in ("Favored","Allowed","Outlier"))
                        st.write("Assessment coverage:",f"{n}/{len(bb)} residues")
                        if n:
                            st.write({k:f"{counts[k]} ({100*counts[k]/n:.2f}%)" for k in ("Favored","Allowed","Outlier")})
                        st.dataframe(evaluated,hide_index=True,use_container_width=True)
                        export(evaluated,"top8000_ramachandran_assessment.csv")
                        cat=st.selectbox("Reference residue category",list(TABLES))
                        show_svg(reference_svg(cat,grids[cat],evaluated),"top8000_ramachandran.svg")
                        st.caption("Top8000: Richardson Laboratory, CC BY 4.0. Classification thresholds follow CCTBX; independently matched CCTBX results have not yet been established. No synthetic fallback.")
                        st.markdown("[Reference data and licence](https://github.com/rlabduke/reference_data) · [Williams et al. (2018)](https://doi.org/10.1002/pro.3330)")
                    except Exception as e:
                        st.warning(f"Reference assessment unavailable; no classifications produced: {e}")
            else:
                st.info("No canonical residues in selected chain.")
        except Exception as e:
            st.error(f"Backbone stereochemistry: {e}")
        st.subheader("DSSP-linked geometry and exposure")
        try:
            geometry,_=get_geometry(data,rows)
            geometry=[r for r in geometry if r["residue"] in labs]
            if geometry:
                show_svg(rama_svg(geometry),"panbio_ramachandran.svg")
                field,quantity=annotation_field(data,geometry)
                quality=field=="CA_local_quality_score"
                display_geometry=[{**{k:v for k,v in r.items() if k!="CA_B_factor_A2"},field:r["CA_B_factor_A2"]} for r in geometry]
                st.dataframe(display_geometry,hide_index=True,use_container_width=True);export(display_geometry,"backbone_geometry.csv")
                pick=st.selectbox("Inspect backbone torsion",geometry,format_func=lambda r:f'{r["residue"]} {r["aa"]} | phi {r["phi_deg"]}°, psi {r["psi_deg"]}°')
                render(data,rows,[r["index"] for r in selected if label(r)==pick["residue"]])
                finite_b=[r for r in geometry if r["CA_B_factor_A2"] is not None]
                if finite_b:
                    axis=quantity
                    show_svg(xy_svg(range(1,len(finite_b)+1),[r["CA_B_factor_A2"] for r in finite_b],quantity,"Selected geometry record",axis),field+".png")
                    if quality:
                        st.caption("SWISS-MODEL stores local quality estimates (0–1) in the PDB B-factor column. These are dimensionless, not atomic displacement parameters. Confirm the specific score method in the original model report.")
                    elif field!="CA_B_factor_A2":
                        st.caption("The B-factor field has unspecified semantics for this input; values are shown as stored, without physical units.")
            else: st.info("No complete phi/psi pairs for the selected chain.")
        except Exception as e: st.error(str(e))
        show_svg(xy_svg([r["index"] for r in selected],[r["asa_A2"] for r in selected],"DSSP solvent-accessible area","DSSP residue index","Å²"),"DSSP_ASA.svg")
        st.caption("Absolute ASA is a coordinate-derived quantity. The interpretation of the coordinate-file B-factor field depends on model provenance. Neither quantity is a folding free energy. The original DSSP-linked scatter plot has no reference regions; the separate Top8000 preview above uses empirical grids.")
