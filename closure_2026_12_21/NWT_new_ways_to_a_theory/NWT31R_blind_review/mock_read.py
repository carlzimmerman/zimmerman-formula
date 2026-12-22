#!/usr/bin/env python3
"""NWT31R step 3a: the simulated universe LIP3 used (UniverseMachine on Bolshoi-Planck, z 0.1865; read only), reduced to every host halo (position, mass) and the
galaxies above 10^8.8 suns of stars. -> cache/um_host.npz, cache/um_gal.npz (not committed). Masses in the file are Msun/h (checked below on the particle mass)."""
import os, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); F=os.path.join(HERE,"..","..","..","_external_data","universemachine_dr1_bolshoip","sfr_catalog_0.842842.bin")
DT=np.dtype([("id","i8"),("descid","i8"),("upid","i8"),("flags","i4"),("uparent_dist","f4"),("pos","f4",(6,)),("vmp","f4"),("lvmp","f4"),("mp","f4"),("m","f4"),("v","f4"),("r","f4"),("rank1","f4"),("rank2","f4"),("ra","f4"),("rarank","f4"),("A_UV","f4"),("sm","f4"),("icl","f4"),("sfr","f4"),("obs_sm","f4"),("obs_sfr","f4"),("obs_uv","f4"),("empty","f4")],align=True)
mm=np.memmap(F,dtype=DT,mode="r"); H=[]; Gx=[]
for i in range(0,len(mm),2000000):
    b=np.array(mm[i:i+2000000]); c=b["upid"]==-1; H.append(np.c_[b["pos"][c,:3],b["m"][c]].astype("f4")); g=b["obs_sm"]>10**8.8; Gx.append(np.c_[b["pos"][g],np.log10(b["obs_sm"][g]),b["m"][g],c[g]].astype("f4"))
H=np.concatenate(H); Gx=np.concatenate(Gx); np.savez(os.path.join(HERE,"cache","um_host.npz"),H=H); np.savez(os.path.join(HERE,"cache","um_gal.npz"),G=Gx)
m=H[:,3].astype(float); mp=1.55e8; print("hosts",len(H),"least mass",m.min(),"galaxies",len(Gx)); lo=np.unique(np.round(m[m<3e9],-4)); print("steps between the lightest masses / 1.55e8:",np.round(np.diff(lo)[:8]/mp,3))
V=250.**3; print("mass in hosts / all matter:",m.sum()/V/(.307*2.7754e11)); 
for t in (1e10,1e11,1e12,1e13): print(f"  above {t:.0e}: {m[m>t].sum()/V/(.307*2.7754e11):.3f}")
