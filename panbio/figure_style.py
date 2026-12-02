"""Publication plots using the actual Figentra 0.2.0 style API."""
from contextvars import ContextVar
from threading import RLock
from io import StringIO, BytesIO
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from figentra import APPROVED_STYLE, style_context, style_axes, legend_bold
from matplotlib.collections import PolyCollection
import numpy as np

_OPTIONS=ContextVar("figure_options",default=None)
_LOCK=RLock()

def configure_figures(width=130,height=100,scale=1.0,color="#184E77",output_format="svg"):
    if output_format not in ("svg","png"): raise ValueError("Unsupported figure format")
    _OPTIONS.set((float(width),float(height),float(scale),color,output_format))

def _label(text):
    # Figentra normalizes its known units; PanBio additionally uses ns and ps.
    text=str(text)
    for unit in ("degrees","°","ns","ps","Å²","A²","nm²"):
        if text.endswith(" ("+unit+")"):
            text=text[:-(len(unit)+3)]+" ["+("°" if unit=="degrees" else unit)+"]"
    return text

def _render(draw,xlabel,ylabel,equal=False):
    w,h,scale,color,fmt=_OPTIONS.get() or (*APPROVED_STYLE["size_mm"],1.0,"#184E77","svg")
    with _LOCK, style_context():
        fig,ax=plt.subplots(figsize=(w/25.4,h/25.4))
        try:
            draw(ax,color)
            style_axes(ax,xlabel=_label(xlabel),ylabel=_label(ylabel))
            if equal: ax.set_aspect("equal",adjustable="box")
            ax.xaxis.label.set_fontsize(APPROVED_STYLE["axis_label_pt"]*scale)
            ax.yaxis.label.set_fontsize(APPROVED_STYLE["axis_label_pt"]*scale)
            for label in ax.get_xticklabels()+ax.get_yticklabels():
                label.set_fontsize(APPROVED_STYLE["tick_label_pt"]*scale)
            legend=ax.get_legend()
            if legend:
                for label in legend.get_texts(): label.set_fontsize(APPROVED_STYLE["legend_pt"]*scale)
            ax.set_title("")
            for label in (ax.xaxis.label, ax.yaxis.label, *ax.get_xticklabels(), *ax.get_yticklabels()):
                label.set_fontweight("bold")
            ax.tick_params(axis="both",width=2,length=6,direction="out")
            for side in ("left","bottom"): ax.spines[side].set_linewidth(2)
            fig.tight_layout(pad=1.2)
            buf=BytesIO() if fmt=="png" else StringIO()
            fig.savefig(buf,format=fmt,facecolor="white",dpi=600 if fmt=="png" else APPROVED_STYLE["dpi"])
            return buf.getvalue() if fmt=="png" else buf.getvalue().strip()
        finally:
            plt.close(fig)

def line_svg(x,y,title,xlabel,ylabel):
    x,y=np.asarray(x,float),np.asarray(y,float)
    ok=np.isfinite(x)&np.isfinite(y)
    if not ok.any(): raise ValueError("No finite plot values")
    def draw(ax,color):
        ax.plot(np.where(ok,x,np.nan),np.where(ok,y,np.nan),color=color,linewidth=1.8,
                marker="o" if ok.sum()==1 else None,markersize=6)
    # Preserve the measured quantity in standalone exports, not merely its unit.
    if ylabel in ('nm','Å²','%','ps','ns','Å'):
        ylabel=f'{title} [{ylabel}]'
    return _render(draw,xlabel,ylabel)

def rama_plot(rows,category=None,grid=None,threshold=None):
    def draw(ax,color):
        if grid is not None:
            polygons={1:[],2:[]}
            for j in range(180):
                i=0
                while i<180:
                    def kind(k):
                        return 2 if grid[k,j]>=0.02 else 1 if grid[k,j]>=threshold else 0
                    k=i+1
                    while k<180 and kind(k)==kind(i): k+=1
                    if kind(i):
                        x0,x1=-180+2*i,-180+2*k
                        y0,y1=-180+2*j,-178+2*j
                        polygons[kind(i)].append([(x0,y0),(x1,y0),(x1,y1),(x0,y1)])
                    i=k
            for k,fill,label in [(1,"#C4DDCD","Allowed grid"),(2,"#70AB88","Favored grid")]:
                ax.add_collection(PolyCollection(polygons[k],facecolors=fill,edgecolors="none",label=label))
        filtered=[r for r in rows if category is None or r.get("rama_category")==category]
        normal=[r for r in filtered if r.get("rama_class")!="Outlier"]
        outliers=[r for r in filtered if r.get("rama_class")=="Outlier"]
        for items,col,label in [(normal,color,"Other residues"),(outliers,"#D1495B","Outliers")]:
            if items:
                ax.scatter([r["phi_deg"] for r in items],[r["psi_deg"] for r in items],
                           s=13,c=col,edgecolors="none",label=label,zorder=3)
        ax.set(xlim=(-180,180),ylim=(-180,180),xticks=[-180,-90,0,90,180],yticks=[-180,-90,0,90,180])
        if grid is not None: legend_bold(ax,loc="upper left",bbox_to_anchor=(1.02,1),borderaxespad=0)
    return _render(draw,"Phi [°]","Psi [°]",equal=True)
