#!/usr/bin/env python3
"""NWT31R step 3d: share of the clustering matter that the mock's hosts above 1e10 Msun/h carry, sum(m b(m)) / rho_m, b = Tinker et al. as in the harness; and the harness's linear two-halo
excess surface density for bias 1 at both sets of radii. -> cache/bias.npz. Information only."""
import os, sys, math
HERE0=os.path.dirname(os.path.abspath(__file__)); N14=os.path.join(HERE0,"..","NWT14_inverse_profile"); sys.dont_write_bytecode=True; sys.path.insert(0,N14)
from nwt14_response import *
H=np.load(os.path.join(HERE0,"cache","um_host.npz"))["H"][:,3].astype(float); H=H[H>1e10]; g=np.arange(10,15.6,.1); b=np.array([NS["tinker_b"]("canonical",10**x/.678,.1865) for x in g]); w=np.histogram(np.log10(H),np.r_[g-.05,g[-1]+.05],weights=H)[0]; rm=.307*2.7754e11*250.**3
print("share of mass %.3f, bias-weighted share %.3f"%(w.sum()/rm,(w*b).sum()/rm)); li=np.load(os.path.join(HERE0,"..","NWT29_joint_lenses","cache","li.npz")); old=NS["RR"]; o={}
for nm,R in (("li",li["Rl"]),("kids",old)):
    NS["RR"]=R
    for rx in (0.,.3,.6,1.): o[f"{nm}_{rx}"]=NS["esd_2h"]("canonical",.19 if nm=="li" else .3,1.,rx); print(nm,rx,np.round(o[f"{nm}_{rx}"],3))
NS["RR"]=old; np.savez(os.path.join(HERE0,"cache","bias.npz"),fb=(w*b).sum()/rm,low=(H[H<1e11]*np.interp(np.log10(H[H<1e11]),g,b)).sum()/rm,g=g,b=b,**o)   # low = the share of hosts below 1e11 Msun/h, bias-weighted
