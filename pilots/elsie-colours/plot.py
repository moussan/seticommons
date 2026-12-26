"""Render the optical degeneracy and the infrared prediction. Run analyze.py first."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import FixedLocator
from analyze import shape, B, R, I, K, LCO

out=Path(__file__).resolve().parent
with (out/"models.csv").open() as f:
    models={r["model"]:r for r in csv.DictReader(f)}
teal,rus,ink="#007871","#a0421e","#152f46"
plt.rcParams.update({"font.family":"DejaVu Sans","svg.fonttype":"none",
                     "svg.hashsalt":"elsie", "font.size":11,"text.color":ink,
                     "axes.labelcolor":ink,"xtick.color":ink,"ytick.color":ink})
fig,ax=plt.subplots(figsize=(9,3.9))
fig.subplots_adjust(left=.085,right=.965,top=.83,bottom=.18)
ax.set_xscale('log')
ax.set(xlim=(386,2610),ylim=(0,2.32),yticks=[0,.5,1,1.5,2])
ax.grid(axis='y',lw=.75,color="#d8e2e4")
ax.tick_params(which="both",length=0,pad=6)
ax.xaxis.set_major_locator(FixedLocator([B,R,I,1250,K]))
ax.set_xticklabels(["436","622","755","1,250","2,200"])
ax.minorticks_off()
for s in ax.spines.values():
    s.set_visible(False)
ax.axvspan(865,2600,color="#f0f5f6",zorder=-1)
ax.text(1240,1.88,"Infrared extrapolation",ha="center",fontsize=10,color="#506776")
ax.text(1240,1.67,"No measurement used",ha="center",fontsize=9,color="#506776")
ax.set_xlabel("Wavelength (nm, logarithmic scale)",labelpad=7)
ax.set_ylabel("Dip depth / i′ depth")
w=np.geomspace(B,K,500)
for name,color,style,title in [('dust',teal,'-','Dust only'),('half',rus,'--','Half grey')]:
    pars=[float(models[name][k]) for k in ('grey_i','beta','tau_i')]
    ax.plot(w,shape(w,*pars),style,lw=2.65,color=color,label=title)
    v=shape(K,*pars)
    ax.plot(K,v,'o',ms=6,color=color)
    ax.text(2280,v,f"{v:.3f}",color=color,va="center",fontsize=10,fontweight="bold")
b,m,sb,sm=LCO['original']
ax.errorbar([B,R,I],[b,m,1],yerr=[sb,sm,0],fmt='o',color=ink,capsize=4,
            label="Elsie ratios (i′ fixed)",zorder=4,mfc='white',mew=1.7,ms=6)
ax.legend(frameon=False,loc="lower left",ncol=3,bbox_to_anchor=(0,1.02),borderaxespad=0)
fig.savefig(out/"elsie.svg",metadata={"Date":None})

