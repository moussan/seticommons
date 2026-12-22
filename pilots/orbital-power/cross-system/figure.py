"""Generate original comparison figure from numeric summaries only."""
import csv, math
from pathlib import Path
from statistics import NormalDist
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
H=Path(__file__).resolve().parent
base={r["quantity"]:r["value"] for r in csv.DictReader((H/"comparison-budget.csv").open())}
# Fixed published earlier pilot outputs budget.csv and stress.csv.
k0=.03232513669; s0=63.; k1=float(base["GR_gain_per_unit_f"]); s1=float(base["reported_measurement_sigma_ppm"])
x0=1e6*.005*k0; x1=1e6*.005*k1
z=NormalDist().inv_cdf(.95)
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"svg.hashsalt":"orbital-20261222","axes.spines.top":False,"axes.spines.right":False})
fig,ax=plt.subplots(1,2,figsize=(9.2,3.45),gridspec_kw={"width_ratios":[1.04,1.36]},layout="constrained")
blue="#174F75"; orange="#BA6C20"; grey="#687886"
ax[0].barh([2.22,1.02],[x0,x1],height=.27,color=[blue,orange],label="0.5% brake prediction")
ax[0].barh([1.89,.69],[s0,s1],height=.27,color="#A5B5C0",label="Timing standard error")
for y,v in zip([2.22,1.02,1.89,.69],[x0,x1,s0,s1]):
    ax[0].text(v+7,y,f"{v:.0f}",va="center",fontsize=9)
ax[0].set_yticks([2.06,.86],["J0737–3039","J1757–1854"])
ax[0].set_xlim(0,450); ax[0].set_ylim(.38,2.55)
ax[0].set_xlabel("Fractional decay (ppm)")
ax[0].legend(loc="upper center",bbox_to_anchor=(.5,1.30),frameon=False,fontsize=8,ncol=1)
ax[0].set_title("a. Signal vs. timing uncertainty",loc="left",fontsize=11,fontweight="bold",pad=7)
fractions=np.linspace(0,.03,301)
n=NormalDist()
for k,s,label,color in [(k0,s0,"J0737–3039",blue),(k1,s1,"J1757–1854 (formal only)",orange)]:
    power=[100*(1-n.cdf(z-k*f*1e6/s)) for f in fractions]
    ax[1].plot(100*fractions,power,label=label,color=color,lw=2.3)
    pp=100*(1-n.cdf(z-k*.005*1e6/s));ax[1].scatter([.5],[pp],color=color,zorder=5)
    ax[1].annotate(f"{pp:.1f}%",(.5,pp),xytext=(8,7),textcoords="offset points",color=color,fontsize=9)
ax[1].axhline(5,ls=":",lw=1,color=grey)
ax[1].axhline(90,ls="--",lw=1,color=grey)
ax[1].axvline(.5,ls=":",lw=1,color=grey)
ax[1].set_ylim(0,103);ax[1].set_xlim(0,3)
ax[1].set_xlabel("Forward beam fraction of spin-down (%)")
ax[1].set_ylabel("Conditional detection power (%)")
ax[1].set_title("b. One-sided, nominal 5% false flag",loc="left",fontsize=11,fontweight="bold",pad=7)
ax[1].legend(loc="lower right",frameon=False,fontsize=8)
fig.savefig(H/"recoil-comparison.svg",metadata={"Date":None})
