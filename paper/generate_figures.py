#!/usr/bin/env python3
"""Regenerate the archive architecture figure."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

HERE=Path(__file__).resolve().parent
FIG=HERE/"figures";FIG.mkdir(exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.labelsize":10.5,"xtick.labelsize":9.5,"ytick.labelsize":9.5,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42})
BLUE="#1e5682";TEAL="#1a776d";ORANGE="#b25b27";GRAY="#6b7280";INK="#172e41"
def save(fig,n):
    fig.savefig(FIG/(n+".pdf"),bbox_inches="tight")
    fig.savefig(FIG/(n+".png"),dpi=220,bbox_inches="tight")
    plt.close(fig)
def architecture():
    fig,ax=plt.subplots(figsize=(9.5,4.6));ax.set_xlim(0,10);ax.set_ylim(0,5);ax.axis("off")
    def box(x,y,w,h,t,fc,fs=9):
        ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.07,rounding_size=0.10",facecolor=fc,edgecolor=INK,linewidth=.9))
        ax.text(x+w/2,y+h/2,t,ha="center",va="center",fontsize=fs,color=INK,linespacing=1.35)
    def arrow(a,b,c=GRAY):
        ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=12,color=c,linewidth=1.2))
    box(.15,2.1,1.35,.8,"Ordered\nFASTA", "#edf2f6",10)
    box(2,3.55,2.2,.9,"Mode 1\nBounded arena parse", "#dce9f5",10)
    box(2,2.1,2.2,.9,"Mode 2\nAligned carrier groups", "#d9eee9",10)
    box(2,.65,2.2,.9,"Mode 3\nNative FASTA metadata", "#f7e8d7",10)
    arrow((1.5,2.5),(2,4));arrow((1.5,2.5),(2,2.55));arrow((1.5,2.5),(2,1.1))
    ax.text(3.12,.41,"Structural or carrier core",ha="center",fontsize=7.8,color=ORANGE)
    box(4.85,3.95,2.25,.78,"Ops, deltas,\nSNPs and lengths","#dce9f5")
    box(4.85,2.98,2.25,.7,"Isolated literals\nO6 / integer mixer","#f5e1d7")
    box(4.85,1.91,2.25,.78,"One root +\ncarrier patches","#d9eee9")
    arrow((4.2,4.02),(4.85,4.32),BLUE);arrow((4.2,3.82),(4.85,3.35),ORANGE);arrow((4.2,2.55),(4.85,2.3),TEAL)
    box(7.7,3.92,2.1,.85,"Tier-0 structural\nand rooted-core queries","#edf2f6")
    box(7.7,2.88,2.1,.72,"Sequence decoder\nwhen needed","#f5e1d7")
    box(7.7,1.87,2.1,.82,"Aligned analytics\nwithout full panel","#edf2f6")
    box(7.7,.64,2.1,.82,"Certified prefix or\nvirtual stream","#d9eee9")
    arrow((7.1,4.33),(7.7,4.33),BLUE);arrow((7.1,3.33),(7.7,3.25),ORANGE)
    arrow((7.1,2.3),(7.7,2.3),TEAL);arrow((6.0,1.91),(7.7,1.05),TEAL)
    ax.text(8.76,.36,"Exact bottom-s sketch",ha="center",fontsize=8,color=TEAL,fontweight="bold")
    save(fig,"architecture")


if __name__ == "__main__":
    architecture()
