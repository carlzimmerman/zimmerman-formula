"""equation H: more heat steps on ideal discs; and gain over its own scatter from galaxy to galaxy, set A"""
import sys,numpy as np, r6_make as K, s39_ideal as I
S=K.S; G=S.G; a0=I.A0
for Rd in (1.,3.,8.):
    g=S.Grid(.005*Rd,2000*Rd,160,48); M=g.mass(lambda R,z:.1*a0*Rd**2/G/(4*np.pi*Rd**2*.2*Rd)*np.exp(-R/Rd-z/.2/Rd)); R=np.array([.5,1,2,3,5])*Rd; o=K.Ops(g); K.NS=12; p=K.pulls(g,o,M,R,a0); q=p["heat_s_2"]; K.NS=60; o.h={}; u=K.pulls(g,o,M,R,a0)["heat_s_2"]; rd=S.nu_s(p["gN"]/a0)*p["gN"]; f=lambda e:" ".join(f"{v:+.4f}" for v in .5*np.log((p["gN"]+e)/rd))
    print(f"Rd {Rd:g} kpc, ln V over round at .5 1 2 3 5 Rd, l = 2 kpc: 12 steps {f(q)} | 60 steps {f(u)}",flush=True)
import r6_score as Q
for k in ("heat_s_1.4","heat_s_2","vecF_1"):
    for z in ("clean","clean inside","beyond"): e=np.array(list(Q.Y.one(z,Q.tab(Q.make(k)[2]))["each"].values())); print(f"{k:11s} {z:13s} gain {e.sum():+.1f} = {e.sum()/e.std()/len(e)**.5:+.1f} errors, {int((e>0).sum())} of {len(e)} gain",flush=True)
