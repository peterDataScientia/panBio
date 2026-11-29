import base64
import csv
from io import StringIO
import re
import requests
import streamlit as st
from panbio.analysis import run_dssp, contact_screen, dssp_info, SS
from panbio import __version__
from panbio.svg import sequence_svg, bridge_svg

st.set_page_config(page_title="PanBio",layout="wide")
st.title("PanBio")
st.caption(f"Molecular Structure Intelligence | v{__version__}")
st.write("Explore coordinate-derived secondary structures and molecular contacts.")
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
    s=StringIO(); writer=csv.DictWriter(s,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows);return s.getvalue().encode("utf-8")

def show_svg(svg,name):
    st.image("data:image/svg+xml;base64,"+base64.b64encode(svg.encode()).decode(),use_container_width=True)
    st.download_button("Download SVG",svg,file_name=name,mime="image/svg+xml",key=name)

with st.sidebar:
    st.header("Structure input")
    source=st.radio("Source",["RCSB PDB ID","Upload PDB"])
    pid=st.text_input("PDB ID","1HCK") if source=="RCSB PDB ID" else ""
    upload=st.file_uploader("Coordinate file",type=["pdb","ent"]) if source=="Upload PDB" else None
    go=st.button("Analyse structure",type="primary")
    st.caption("First model; legacy PDB. DSSP 4 recommended.")
    @st.cache_data(ttl=300, show_spinner=False)
    def installed_dssp():
        try:
            return dssp_info()[1]
        except Exception as e:
            return f"Unavailable: {e}"
    st.caption(f"DSSP engine: {installed_dssp()}")
if go:
    st.session_state.pop("result",None)
    st.session_state.pop("contacts",None)
    try:
        if source=="Upload PDB" and not upload: raise ValueError("Select a PDB file.")
        data=fetch_pdb(pid.strip()) if source=="RCSB PDB ID" else upload.getvalue()
        if len(data)>LIMIT: raise ValueError("Structure exceeds 15 MB.")
        if not any(line.startswith(b"ATOM  ") for line in data.splitlines()): raise ValueError("No PDB ATOM records found.")
        with st.spinner("Running DSSP..."):
            rows,bridges,hb,raw=run_dssp(data)
        st.session_state["result"]=(pid.upper() if source=="RCSB PDB ID" else upload.name,rows,bridges,hb,raw,data)
    except Exception as e: st.error(str(e))
if "result" not in st.session_state:
    st.info("Enter a PDB ID or upload coordinates to start. No demonstration values are substituted for actual results.")
else:
    name,rows,bridges,hb,raw,data=st.session_state["result"]
    st.subheader(name)
    chains=sorted({r["chain"] for r in rows})
    chain=st.selectbox("Chain",["All chains"]+chains)
    selected=[r for r in rows if chain=="All chains" or r["chain"]==chain]
    ids={r["index"] for r in selected}
    subset=[b for b in bridges if b["a"] in ids or b["b"] in ids]
    a,b,c=st.columns(3);a.metric("Assigned records",len(selected));b.metric("Alpha-helical residues",sum(r["code"]=="H" for r in selected));c.metric("Beta-bridge pairs",len(subset))
    tab1,tab2,tab3,tab4=st.tabs(["Secondary structure","Beta orientation","Interactions","Methods & learning"])
    with tab1:
        show_svg(sequence_svg(selected),"panbio_sequence.svg")
        st.dataframe(selected,hide_index=True,use_container_width=True)
        st.download_button("Residues CSV",csv_bytes(selected),"residues.csv","text/csv")
        st.download_button("Raw DSSP",raw,"structure.dssp","text/plain")
        pick=st.selectbox("Explore residue",selected,format_func=lambda r:f'{r["chain"]}:{r["residue"]} {r["aa"]}')
        st.write(pick["assignment"],"•",pick["orientation"] or "No orientation assigned")
        st.caption("Unassigned does not establish flexibility; DSSP T is not a beta-turn subtype.")
    with tab2:
        if subset:
            show_svg(bridge_svg(subset),"panbio_beta_pairs.svg")
            st.dataframe(subset,hide_index=True)
            st.download_button("Beta pairs CSV",csv_bytes(subset),"beta_pairs.csv","text/csv")
        else: st.info("No beta bridges reported for the selected chain.")
        st.caption("Pair orientation is read from DSSP bridge labels. A mixed strand can participate in both kinds of relationship.")
    with tab3:
        st.subheader("DSSP backbone hydrogen-bond candidates (all chains)")
        st.dataframe(hb,hide_index=True)
        st.download_button("Backbone H-bond CSV",csv_bytes(hb),"backbone_hbonds.csv","text/csv")
        st.caption("DSSP empirical energy threshold < −0.5 kcal/mol; not a measured binding energy.")
        if st.button("Calculate protein geometric contacts"):
            try:
                with st.spinner("Screening contacts..."): st.session_state["contacts"]=(name,contact_screen(data))
            except Exception as e: st.error(str(e))
        if st.session_state.get("contacts",(None,))[0]==name:
            contacts=st.session_state["contacts"][1]
            st.dataframe(contacts,hide_index=True)
            st.download_button("Contacts CSV",csv_bytes(contacts),"contacts.csv","text/csv")
        st.caption("Candidate geometry only: salt bridge ≤4 Å; nonpolar carbon ≤4.5 Å; S–S ≤2.3 Å. All chains, first model.")
    with tab4:
        st.markdown("**Interpretation**\n\nDSSP assignments describe a coordinate model, not a trajectory. Helix and sheet patterns reflect backbone geometry and hydrogen bonding. Bridge orientation is pairwise, not a claim that every strand in a sheet shares one direction. Contacts do not establish thermodynamic stability or biological causation.\n\n[Original DSSP paper](https://doi.org/10.1002/bip.360221211) · [DSSP engine](https://github.com/PDB-REDO/dssp)")
        st.write(SS)
