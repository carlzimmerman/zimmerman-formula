"""HFL5: how heavy is the cold lump that Euclid's round signal leaves over in reading U? Share of the cold part in the mass inside 70 kpc/h (104.5 kpc) at z 0.5; the scale is corrected once if it is not 0.25 to 0.45. python3 -B hfl5_lump.py names..."""
import sys,json,numpy as np, hfl5_shape as H
for n in sys.argv[1:] or H.ARG[1:]:
    Q=np.load(f"{H.C}/{n}.npz"); ft=n.split("_")[1]; r=np.sqrt(((Q["x"][1]-Q["xg"][1])**2).sum(1)); Mc=(r<104.5).sum()*float(Q["mp"]); mb=10**10.8; gn=H.G*mb/(104.5+4.5/1.815)**2; ML=.5*(gn+np.sqrt(gn*gn+4*gn*H.A0[ft]))*104.5**2/H.G; print(n,"cold inside 104.5 kpc %.2e, law with stars %.2e, cold share %.2f"%(Mc,ML,Mc/(Mc+ML)))
