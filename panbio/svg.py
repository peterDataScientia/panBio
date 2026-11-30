"""Editable vector plots based on parsed residue assignments."""
from html import escape
from .analysis import SS,COLORS,label
def esc(v): return escape(str(v),quote=True)
def sequence_svg(rows,columns=40):
    w=1000; cell=22; left=45; dy=66
    h=72+dy*((len(rows)+columns-1)//columns)+70
    parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">','<rect width="100%" height="100%" fill="white"/>','<g font-family="DejaVu Sans,sans-serif" font-weight="bold" fill="#111111">','<text x="20" y="30" font-size="20" font-weight="bold">PanBio | DSSP residue map</text>','<text x="20" y="50" font-size="12">Observed assignments; PDB residue numbers in tooltips and selected labels</text>']
    for j,r in enumerate(rows):
        x=left+(j%columns)*cell; y=70+(j//columns)*dy
        if j%columns==0: parts.append(f'<text x="{x}" y="{y-5}" font-size="11">{esc(label(r))}</text>')
        color=COLORS[r["code"]]
        desc=f'{label(r)} {r["aa"]} {r["assignment"]} {r["orientation"]}'
        parts.append(f'<g><title>{esc(desc)}</title><rect x="{x}" y="{y}" width="20" height="22" rx="2" fill="{color}"/><text x="{x+10}" y="{y+15}" font-size="13" text-anchor="middle" fill="white">{esc(r["aa"])}</text><text x="{x+10}" y="{y+36}" font-size="10" text-anchor="middle">{esc(r["code"])}</text></g>')
        if r["orientation"]: parts.append(f'<circle cx="{x+10}" cy="{y+45}" r="3" fill="{ {"parallel":"#167655","antiparallel":"#8444b4","mixed":"#ce8426"}[r["orientation"]] }"/>')
        if j and (r["segment"]!=rows[j-1]["segment"] or r["chain"]!=rows[j-1]["chain"]):
            parts.append(f'<path d="M{x-1} {y-1} v49" stroke="#152433" stroke-width="2"/>')
    y=h-47
    for i,(k,name) in enumerate(SS.items()):
        x=20+(i%5)*195; yy=y+(i//5)*21
        parts.append(f'<rect x="{x}" y="{yy}" width="12" height="12" fill="{COLORS[k]}"/><text x="{x+17}" y="{yy+10}" font-size="11">{esc(k+" "+name)}</text>')
    parts.append('</g></svg>')
    return "".join(parts)

def bridge_svg(bridges):
    # Each row represents an actual bridge pair, not inferred sheet topology.
    h=66+30*len(bridges)
    out=[f'<svg xmlns="http://www.w3.org/2000/svg" width="700" height="{h}" viewBox="0 0 700 {h}"><rect width="100%" height="100%" fill="white"/><g font-family="DejaVu Sans,sans-serif" font-weight="bold" fill="#111111"><text x="20" y="28" font-size="19" font-weight="bold">DSSP beta-bridge pairs</text>']
    for i,b in enumerate(bridges):
        y=52+i*30
        color="#167655" if b["orientation"]=="parallel" else "#8444b4"
        out.append(f'<text x="20" y="{y+12}" font-size="13">{esc(b["residue_a"])}</text><path d="M160 {y} h65 l12 7 -12 7 h-65 z" fill="{color}"/>')
        if b["orientation"]=="parallel": path=f'M260 {y} h65 l12 7 -12 7 h-65 z'
        else: path=f'M337 {y} h-65 l-12 7 12 7 h65 z'
        out.append(f'<path d="{path}" fill="{color}"/><text x="360" y="{y+12}" font-size="13">{esc(b["residue_b"])}</text><text x="490" y="{y+12}" font-size="13">{esc(b["orientation"])}</text>')
    out.append('</g></svg>')
    return "".join(out)
