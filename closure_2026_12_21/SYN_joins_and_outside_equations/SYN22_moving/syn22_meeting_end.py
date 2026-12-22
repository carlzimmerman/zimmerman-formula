"""SYN22 C, after the runs: have the two galaxies merged at 3 Gyr? The rules ask to report it, no word hangs on it.
The program's own distance is between the middles (medians) of each galaxy's stars, which misleads once one is torn apart.
Here: the densest place of each galaxy's own stars, found by shrinking a ball. Needs the end states in SYN22_SCRATCH."""
import os,numpy as np
from scipy.ndimage import gaussian_filter,maximum_filter
S=os.environ["SYN22_SCRATCH"]; out=[]
def centre(X):
    c=np.median(X,0); r=30.
    while r>.6:
        for _ in range(5):
            k=((X-c)**2).sum(1)<r*r
            if k.sum()<50: break
            c=X[k].mean(0)
        r*=.8
    return c
say=lambda t:(print(t),out.append(t))
say("SYN22 C at 3 Gyr. Galaxy 1: disc in the plane of the orbit, turning the same way. Galaxy 2: tilted by 60 degrees.")
for ft in ("canonical","alt"):
    z=np.load(f"{S}/live_C_{ft}.npz"); X,W=z["X"].astype(float),z["W"]; p=[centre(X[W==j]) for j in (0,1)]
    say(f"{ft}: densest places {np.linalg.norm(p[0]-p[1]):.1f} kpc apart")
    for j in (0,1):
        r=np.sqrt(((X[W==j]-p[j])**2).sum(1)); say(f"   galaxy {j+1}: half of its stars within {np.median(r):.1f} kpc of its densest place (2.5 at the start), {100*(r<3).mean():.0f} per cent within 3 kpc")
    c=centre(X); n,_=np.histogramdd(X-c,bins=[60]*3,range=[(-15,15)]*3)
    for s in (1,2,3): g=gaussian_filter(n,s); say(f"   blurred by {.5*s} kpc: {int(((g==maximum_filter(g,5))&(g>.2*g.max())).sum())} peaks above a fifth of the highest")
open(os.path.dirname(os.path.abspath(__file__))+"/syn22_meeting_end.out","w").write("\n".join(out)+"\n")
