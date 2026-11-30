"""Standalone vector figures: observed assignments, not invented coordinates."""
from math import ceil
from .analysis import COLORS, SS, label
from .svg import esc

def start(w,h,title,subtitle):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><rect width="100%" height="100%" fill="white"/><g font-family="DejaVu Sans,sans-serif" font-weight="bold" fill="#111111"><text x="24" y="28" font-size="21" font-weight="bold">{esc(title)}</text><text x="24" y="49" font-size="13">{esc(subtitle)}</text>']

def topology_svg(rows, columns=48):
    w=1060; cell=20; left=53; blocks=[]
    for r in rows:
        if not blocks or len(blocks[-1])>=columns or (r["chain"],r["segment"])!=(blocks[-1][-1]["chain"],blocks[-1][-1]["segment"]):
            blocks.append([])
        blocks[-1].append(r)
    h=95+76*len(blocks)+50
    p=start(w,h,"PanBio | Secondary structure topology","N → C sequence order; arrows indicate strand direction, not sheet pairing.")
    for n,block in enumerate(blocks):
        y=82+n*76
        p.append(f'<text x="{left}" y="{y-13}" font-size="12" font-weight="bold">{esc(label(block[0]))} → {esc(label(block[-1]))}</text>')
        j=0
        while j<len(block):
            k=j+1; code=block[j]["code"]; color=COLORS[code]
            while k<len(block) and block[k]["code"]==code and block[k]["index"]==block[k-1]["index"]+1: k+=1
            x=left+j*cell; width=(k-j)*cell-2
            title=esc(f'{label(block[j])}–{label(block[k-1])}: {SS[code]}')
            p.append(f'<g><title>{title}</title>')
            if code in "HGI":
                path=f'M{x} {y+9}'
                for t in range(j,k):
                    xx=left+t*cell
                    path+=f' Q{xx+5} {y-8} {xx+10} {y+9} Q{xx+15} {y+26} {xx+20} {y+9}'
                p.append(f'<path d="{path}" stroke="{color}" stroke-width="6" stroke-linecap="round" fill="none"/>')
            elif code in "EB":
                tip=min(12,width/2)
                p.append(f'<path d="M{x} {y+3} H{x+width-tip} V{y-3} L{x+width} {y+9} L{x+width-tip} {y+21} V{y+15} H{x} Z" fill="{color}"/>')
            else:
                p.append(f'<path d="M{x} {y+9} Q{x+width/2} {y+24} {x+width} {y+9}" stroke="{color}" stroke-width="3" fill="none"/>')
            p.append('</g>');j=k
        for j,r in enumerate(block):
            x=left+j*cell+cell/2
            p.append(f'<text x="{x}" y="{y+32}" font-size="11" text-anchor="middle">{esc(r["aa"])}</text>')
            if j%10==0 or j==len(block)-1:
                p.append(f'<text x="{x}" y="{y+45}" font-size="9" text-anchor="middle">{esc(r["residue"])}</text>')
    for i,(code,name) in enumerate(SS.items()):
        x=24+(i%5)*205; y=h-46+(i//5)*20
        p.append(f'<rect x="{x}" y="{y-10}" width="11" height="11" fill="{COLORS[code]}"/><text x="{x+16}" y="{y}" font-size="11">{esc(code+" "+name)}</text>')
    return "".join(p)+ "</g></svg>"

def sheet_svg(pairs):
    w=840;h=83+54*len(pairs)
    p=start(w,h,"PanBio | Strand relationships","DSSP residue bridge evidence grouped by secondary-structure elements.")
    for i,r in enumerate(pairs):
        y=74+54*i; col="#186c5c" if r["orientation"]=="parallel" else "#62459c"
        p.append(f'<text x="24" y="{y+8}" font-size="14">{esc(r["element_a"])}</text><path d="M160 {y} h120 l14 8 -14 8 h-120 z" fill="{col}"/>')
        path=f'M330 {y} h120 l14 8 -14 8 h-120 z' if r["orientation"]=="parallel" else f'M464 {y} h-120 l-14 8 14 8 h120 z'
        p.append(f'<path d="{path}" fill="{col}"/><text x="490" y="{y+8}" font-size="14">{esc(r["element_b"])}</text><text x="625" y="{y+8}" font-size="13">{esc(r["orientation"])} · {r["bridge_pairs"]}</text>')
    return "".join(p)+"</g></svg>"

def xy_svg(x,y,title,xlabel,ylabel):
    from .figure_style import line_svg
    return line_svg(x,y,title,xlabel,ylabel)

def rama_svg(rows):
    from .figure_style import rama_plot
    return rama_plot(rows)
