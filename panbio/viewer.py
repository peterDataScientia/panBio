"""3Dmol viewer linked to actual DSSP residue selections."""
import json
import re
from .analysis import COLORS,label
from .structure import selection

def js(value):
    # Do not allow untrusted coordinate text to close an inline script tag.
    return json.dumps(value, ensure_ascii=True).replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")

def first_model(data):
    lines=[]
    seen=False
    for line in data.decode("ascii",errors="replace").splitlines():
        if line.startswith("MODEL"):
            if seen: break
            seen=True
        if line.startswith("ENDMDL"): break
        if line.startswith(("ATOM  ","HETATM","TER   ","HELIX ","SHEET ","CONECT","SSBOND","HEADER")):
            lines.append(line)
    return "\n".join(lines)+"\nEND\n"

def viewer_html(data,rows,focus=(),links=(),height=520,mode="Cartoon",show_ligands=True,highlight_atoms=()):
    focus=set(focus)
    styles=[]
    for r in rows:
        sel=selection(label(r))
        color=COLORS[r["code"]] if not focus or r["index"] in focus else "#c9d1da"
        styles.append([sel,color,r["index"] in focus])
    highlights=[dict(selection(key),atom=name) for key,name in highlight_atoms]
    template = """<!doctype html><html><head><meta charset="utf-8">
<script src="https://cdn.jsdelivr.net/npm/3dmol@2.5.5/build/3Dmol-min.js"></script>
<style>body{margin:0;font:13px Arial;color:#162638}#view{position:relative;width:100%;height:HEIGHTpx;background:white;border:1px solid #d5dee7;box-sizing:border-box}#tools{padding:6px}button{padding:5px 10px;margin-right:6px;cursor:pointer}</style></head>
<body><div id="tools"><button id="fit">Fit structure</button><button id="reset">Reset view</button><button id="save">Save PNG</button><span>Drag: rotate · scroll: zoom · right drag: pan</span></div><div id="view"></div><div id="msg" role="status"></div>
<script>
try {
 if(!window.$3Dmol) throw Error("3Dmol.js unavailable. Check CDN/network access.");
 const v=$3Dmol.createViewer(document.getElementById('view'),{backgroundColor:'white'});
 v.addModel(PDBDATA,'pdb',{keepH:true});
 const styles=STYLES, mode=MODE, showLigands=LIGANDS, links=LINKS; const focusCount=styles.filter(s=>s[2]).length;
 v.setStyle({}, {cartoon:{color:'#c9d1da'}});
 for(const [sel,color,selected] of styles){
   const style=mode==='Sticks'?{stick:{color,radius:0.14}}:mode==='C-alpha trace'?{cartoon:{style:'trace',color}}:{cartoon:{color}};
   if(selected && (links.length || focusCount<=4) && mode!=='Sticks') style.stick={radius:0.17,colorscheme:'Jmol'};
   v.setStyle(sel,style);
 }
 if(showLigands) v.addStyle({and:[{hetflag:true},{resn:['HOH','WAT'],invert:true}]},{stick:{colorscheme:'Jmol',radius:0.17}});
 for(const sel of HIGHLIGHTS) v.addStyle(sel,{sphere:{radius:0.32,color:"#d97706"}});
 for(const link of links) v.addCylinder({start:link[0],end:link[1],radius:0.09,color:'#c17b17',dashed:true,fromCap:1,toCap:1});
 v.zoomTo();v.render(); const original=v.getView();
 document.getElementById('fit').onclick=()=>{v.zoomTo();v.render()};
 document.getElementById('reset').onclick=()=>{v.setView(original);v.render()};
 document.getElementById('save').onclick=()=>{const a=document.createElement('a');a.href=v.pngURI();a.download='panbio_structure.png';a.click()};
 v.setHoverable({},true,(a)=>{document.getElementById('msg').textContent=a.resn+' '+a.chain+':'+a.resi+' '+a.atom},()=>{document.getElementById('msg').textContent=''});
} catch(e){document.getElementById('msg').textContent=String(e)}
</script></body></html>"""
    values={"HEIGHT":str(int(height)),"PDBDATA":js(first_model(data)),
            "STYLES":js(styles),"MODE":js(mode),"LIGANDS":js(bool(show_ligands)),
            "LINKS":js(list(links)), "HIGHLIGHTS":js(highlights)}
    return re.sub(r"\b(?:PDBDATA|STYLES|MODE|LIGANDS|LINKS|HIGHLIGHTS)\b|HEIGHT(?=px)",lambda m:values[m.group()],template)
