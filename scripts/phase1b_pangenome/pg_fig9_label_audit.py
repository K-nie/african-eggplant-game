#!/usr/bin/env python3
"""Fig 9 — annotation-label audit summary (A5/A5b/A5c/A5d). Serif font (as Fig 7), Okabe-Ito colours.
Lowercase bold panel letters, no in-panel titles; <=7.5x8.75 in; TIFF RGB LZW 300 dpi + source-data CSV.
 a) histogram of block Ks on a log x-axis (labelled in Ks) + 2 Gaussian-mixture components scaled to counts + cutoff.
 b) P(best != syntenic) per genome, 95% CI, ORTHOLOGOUS blocks only; x labels italic species names.
 c) bitscore-margin distribution for mismatches (log x); GAME4 marked.
 d) paired silent status (ORTHOLOGOUS-block mismatches); GAME4's category labelled above its bar.
Seed 20261115. No manuscript text."""
import warnings; warnings.filterwarnings("ignore")
import re,csv,json,collections,math,pathlib
import numpy as np
from sklearn.mixture import GaussianMixture
from scipy.stats import norm
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
from PIL import Image
rcParams["font.family"]="serif"; rcParams["font.serif"]=["DejaVu Serif"]; rcParams["mathtext.fontset"]="dejavuserif"
ROOT=pathlib.Path(__file__).resolve().parents[2]; RES=ROOT/"results/phase1b_pangenome"
SC=ROOT/"results/phase1b_pangenome/_label_audit_inputs"   # inputs of the 2026-12-07 rebuild (see results/phase1b_pangenome/README_label_audit_fix.md)
FIG=ROOT/"results/figures"; CUT=0.3665
# Okabe-Ito
OI_SKY,OI_ORANGE,OI_GREEN,OI_BLUE,OI_VERM,OI_YELL,OI_BLACK,OI_GREY="#56B4E9","#E69F00","#009E73","#0072B2","#D55E00","#F0E442","#000000","#999999"
PANEL_KW=dict(fontsize=12,fontweight="bold",va="top",ha="left")
# ---- data ----
bks=np.array([float(l.split("\t")[2]) for l in open(RES/"Table_A5d_block_ks.tsv") if not l.startswith(("#","block\t"))])
bks=bks[bks>0]; logb=np.log10(bks)
gm=GaussianMixture(2,random_state=0).fit(logb.reshape(-1,1))
a5d=json.load(open(RES/"a5d_block_ks.json"))["c_P_best_ne_syntenic_orthologonly"]
order=["aethiopicum","anguivi","macrocarpon","torvum"]
sp_names=["S. aethiopicum","S. anguivi","S. macrocarpon","S. torvum"]  # drawn in a real italic font (not mathtext)
margins=[];g4m=None
for l in open(RES/"Table_A5c_margins.tsv"):
    if l.startswith(("#","label\t")): continue
    f=l.rstrip("\n").split("\t")
    if f[6]=="True":
        m=float(f[5]); margins.append(m)
        if f[0]=="Solyc12g006460": g4m=m
# panel d: paired silent (ortholog-block mismatches) from Table_A6
quad=collections.Counter(); g4cell=None
for l in open(RES/"Table_A6_copy_choice.tsv"):
    if l.startswith(("#","label\t")): continue
    f=l.rstrip("\n").split("\t")
    try: bs=float(f[10]); ss=float(f[11])
    except: continue
    cell=("bsil" if bs<1 else "bexp")+"_"+("ssil" if ss<1 else "sexp")
    quad[cell]+=1
    if f[0]=="Solyc12g006460": g4cell=cell
# ---- figure ----
fig,axs=plt.subplots(2,2,figsize=(7.5,8.0)); (axA,axB),(axC,axD)=axs
# a) log-x histogram + mixture components scaled to counts
edges_log=np.linspace(logb.min(),logb.max(),55); binw=edges_log[1]-edges_log[0]
counts,_=np.histogram(logb,bins=edges_log)
axA.bar(10**edges_log[:-1],counts,width=np.diff(10**edges_log),align="edge",color=OI_SKY,edgecolor="white",linewidth=0.3,zorder=1)
xs=np.linspace(logb.min(),logb.max(),500)
for k,c in zip(range(2),(OI_ORANGE,OI_BLUE)):
    w=gm.weights_[k];mu=gm.means_[k,0];sd=math.sqrt(gm.covariances_[k,0,0])
    axA.plot(10**xs, w*norm.pdf(xs,mu,sd)*len(bks)*binw, color=c, lw=2.2, zorder=3)
axA.axvline(CUT,color=OI_VERM,ls="--",lw=1.6,zorder=4,label=f"cutoff $K_S$ = {CUT:.2f}")
axA.set_xscale("log"); axA.set_xlim(0.05,3.5)
axA.set_xlabel(r"Median $K_S$ of block ($\mathit{S.\,aethiopicum}$ vs tomato)",fontsize=8)   # thin space after "S."
axA.set_ylabel("Number of blocks",fontsize=8); axA.legend(fontsize=7.5,frameon=False); axA.tick_params(labelsize=7.5)
# b) per-genome P, italic species
P=[a5d[g]["P"] for g in order];lo=[a5d[g]["CI"][0] for g in order];hi=[a5d[g]["CI"][1] for g in order]
axB.errorbar(range(4),P,yerr=[np.array(P)-lo,np.array(hi)-P],fmt="o",ms=7,color=OI_BLUE,ecolor=OI_BLUE,capsize=4,lw=1.6,zorder=3)
axB.set_xticks(range(4));axB.set_xticklabels(sp_names,fontsize=7.5,rotation=20,ha="right",fontstyle="italic")
axB.set_ylabel(r"$P$(best hit $\neq$ syntenic copy),"+"\northologous blocks",fontsize=8);axB.set_ylim(0,0.4);axB.tick_params(labelsize=7.5)
axB.set_xlim(-0.5,3.5)
# c) margins log x
axC.hist(margins,bins=np.logspace(math.log10(max(min(margins),1e-4)),0,40),color=OI_SKY,edgecolor="white",linewidth=0.3)
axC.set_xscale("log")
if g4m: axC.axvline(g4m,color=OI_VERM,ls="--",lw=1.6,label=f"GAME4 ({g4m:.3f})")
axC.set_xlabel("Bitscore margin (best hit $-$ syntenic) / best hit",fontsize=8);axC.set_ylabel("Number of mismatches",fontsize=8)
axC.set_ylim(top=axC.get_ylim()[1]*1.25); axC.legend(fontsize=7.5,frameon=False,loc="upper right")   # headroom keeps the legend above the tallest bars;axC.tick_params(labelsize=7.5)
# d) paired silent, full category names, GAME4 label above its bar
cells=["bsil_ssil","bsil_sexp","bexp_ssil","bexp_sexp"]
labs=["Both\nsilent","Best hit\nsilent,\nsyntenic\nexpressed","Best hit\nexpressed,\nsyntenic\nsilent","Both\nexpressed"]
vals=[quad.get(c,0) for c in cells]
cols=[OI_GREY,OI_SKY,OI_ORANGE,OI_GREEN]
bars=axD.bar(range(4),vals,color=cols,edgecolor="white")
axD.set_xticks(range(4));axD.set_xticklabels(labs,fontsize=7,linespacing=1.1)
axD.set_ylabel("Orthologous-block mismatches",fontsize=8);axD.tick_params(labelsize=7.5)
for b,v in zip(bars,vals): axD.text(b.get_x()+b.get_width()/2,v+2,str(v),ha="center",fontsize=7.5)
if g4cell:
    gi=cells.index(g4cell)
    # label directly above the bar's count, no arrow
    axD.text(gi,quad.get(g4cell,0)+max(vals)*0.085,"GAME4",ha="center",va="bottom",
        fontsize=8,color=OI_VERM,fontweight="bold")
for ax,lab in ((axA,"a"),(axB,"b"),(axC,"c"),(axD,"d")):
    ax.text(-0.15,1.07,lab,transform=ax.transAxes,**PANEL_KW)
    for s in ("right","top"): ax.spines[s].set_visible(False)
fig.tight_layout(w_pad=2.8,h_pad=3.2)
fig.savefig(FIG/"Fig9_label_audit.pdf");fig.savefig(FIG/"Fig9_label_audit.png",dpi=300)
_t=FIG/"Fig9_label_audit.tiff";fig.savefig(_t,dpi=300,pil_kwargs={"compression":"tiff_lzw"})
im=Image.open(_t)
if im.mode=="RGBA":
    bg=Image.new("RGB",im.size,(255,255,255));bg.paste(im,mask=im.split()[3]);im=bg
else: im=im.convert("RGB")
im.save(_t,compression="tiff_lzw",dpi=(300,300))
with open(ROOT/"results/source_data/Fig9_label_audit.csv","w",newline="") as fh:
    w=csv.writer(fh)
    w.writerow(["panel_a_block_median_Ks"]); [w.writerow([v]) for v in bks]
    w.writerow(["panel_b_genome","P","CI_lo","CI_hi"]); [w.writerow([g,a5d[g]["P"],a5d[g]["CI"][0],a5d[g]["CI"][1]]) for g in order]
    w.writerow(["panel_c_mismatch_margin"]); [w.writerow([m]) for m in margins]
    w.writerow(["panel_d_category","count"]); [w.writerow([labs[i].replace(chr(10),' '),vals[i]]) for i in range(4)]
print("Fig9 redrawn. panel d:",dict(zip(labs,vals)),"| GAME4 cell:",g4cell)
print("TIFF:",Image.open(_t).mode,Image.open(_t).info.get("compression"),Image.open(_t).info.get("dpi"),"size",Image.open(_t).size)
print("inches:",7.5,"x",8.0)
