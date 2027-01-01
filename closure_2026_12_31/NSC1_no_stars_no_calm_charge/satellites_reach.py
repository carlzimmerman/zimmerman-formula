"""NSC1, small satellites on paper: how much of each small satellite's calm halo lies where its own stars still pull with y0 a0? Halos as in LBL1's test C."""
import sys, io, os, contextlib
sys.dont_write_bytecode=True; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","LBL1_the_label_from_fields")); sys.argv=["x"]
with contextlib.redirect_stdout(io.StringIO()): import test_c as T
import numpy as np
V7=T.V7; y0=T.E1-(T.E1/(1+T.E1)+T.EPS*T.E1); n1=n2=0
print(f"y0 {y0:.6f}\n name               stars Msun   half-light r   reach / half-light r   stars' pull at half-light r, a0   share of its calm charge within reach (halo out to 5 half-light radii or the law's edge)")
for i,nm in enumerate(V7.name):
    a=V7.Rh[i]/1.8153; r=np.geomspace(1e-3*V7.Rh[i],300*V7.Rh[i],8000); ms=V7.Ms[i]*(r/(r+a))**2; S=T.Halo(r,ms,5*V7.Rh[i]); y=T.G*ms/(r*r*T.A0); k=np.flatnonzero(y>=y0); R=r[k[-1]] if k.size else 0
    sh=S.mc[k[-1]]/S.N if k.size else 0; n1+=sh>.9; n2+=sh<.5
    print(f" {nm:17s} {V7.Ms[i]:10.3g} {V7.Rh[i]*1000:8.0f} pc {R/V7.Rh[i]:8.2f} {np.interp(V7.Rh[i],r,y):12.5f} {sh:10.3f}")
print("more than nine tenths within reach:",n1,"; less than half:",n2,"of",len(V7.name))
