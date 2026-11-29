"""Compare two distinct same-galaxy histories using their own target and time origin."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, PercentFormatter
import numpy as np

HERE=Path(__file__).resolve().parent
blue,orange="#17678a","#a04c24"
fig,axes=plt.subplots(1,2,figsize=(10.4,4.0),sharey=True,layout="constrained")
left,right=axes
for ax,title in zip(axes,("Collapse of one closed galaxy patch","Live gravity with growing polarization")):
    ax.set_title(title,loc="left",fontsize=12,pad=10,fontweight="semibold")
    ax.spines[["top","right","left"]].set_visible(False)
    ax.spines["bottom"].set_color("#839098")
    ax.tick_params(axis="y",length=0)
    ax.grid(axis="y",color="#e0e5e6",lw=.8)
    ax.axhline(1,color="#333a3e",lw=1.15,ls="--",zorder=2)
    ax.set_ylim(0,1.8)
    ax.yaxis.set_major_locator(MultipleLocator(.25))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.xaxis.set_major_locator(MultipleLocator(2))

c=json.loads((HERE/"growing_patch/closed_resolution/result.json").read_bytes())
assert c["foot"]=="canonical" and c["N"]==4000 and c["closed_stock"]
v=np.asarray(c["series"])
time=v[:,1]
left.plot(time,v[:,3]/v[:,5],lw=1.85,color=blue,label="Pressureless, compact target")
left.plot(time,v[:,3]/v[:,6],lw=1.55,color="#68767f",ls=":",label="Pressureless, all-baryon trial")
onset=json.loads((HERE/"polarization_onset/early_fine/result.json").read_bytes())
history=[h for h in onset["history"] if h["ratio"] is not None and v[-1,0]<=h["z"]<=v[0,0]]
tz=np.interp([h["z"] for h in history],v[::-1,0],time[::-1])
assert len(history)>=2 and np.all(np.diff(tz)>0)
left.plot(tz,[h["ratio"] for h in history],lw=1.85,color=orange,label="Early polarization, compact target")
left.set(xlim=(0,time[-1]),xlabel="Gyr since entry into the slow-galaxy regime",
         ylabel="Enclosed cold mass / target at the halo edge")
left.legend(frameon=False,fontsize=9,loc="upper left")
data=json.loads((HERE/"live/fine.json").read_bytes())
rows=[np.array(c["curve"]) for c in data["rows"] if c["cohort"]=="full" and c["foot"]=="canonical"]
assert len(rows)==7
curves=np.asarray(rows)
t=curves[0,:,0]
np.testing.assert_allclose(curves[:,:,0],np.tile(t,(7,1)))
m=curves[:,:,3]
right.fill_between(t,m.min(axis=0),m.max(axis=0),color=blue,alpha=.18,label="Range across seven galaxies")
right.plot(t,np.median(m,axis=0),lw=2,color=blue,label="Median, compact-source target")
right.set(xlim=(0,t[-1]),xlabel="Gyr since the launch at redshift 0.3")
right.legend(frameon=False,fontsize=9,loc="upper right")
fig.savefig(HERE/"mass_histories.png",dpi=165,facecolor="white")
