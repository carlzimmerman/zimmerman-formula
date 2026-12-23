"""BREAKER on ROOM. 1: the outer charge is put outside R1 only. If its orbits go in every direction it must also fill the core: with density at R1 rho1, inside at least rho1 (a spread f(E) that depends on energy only, every energy above the potential at R1: rho(r) = 4 pi int f sqrt(2(E - Phi)) dE grows inwards). Extra pull over the law's at r <= R1, and where it passes 5 per cent.
2: pairs, (b) at 100 kpc, when the core drags its own ordinary outskirts along (push on the core shared by the whole mass of the galaxy inside the pair's distance). python3 -B brk_room.py 1 | 2"""
import sys, json, os; W = sys.argv[1]; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x"]; sys.path.insert(0, HERE + "/../ROOM"); X_ = HERE + "/../../../_external_data"; os.environ.setdefault("MGP1_SCRATCH", os.path.abspath(X_ + "/ktp1/sc")); os.environ.setdefault("WGH1_TREE", os.path.abspath(X_ + "/kwh1/tree/closure_2026_12_22/MGP1_many_galaxy_pairs"))
import numpy as np
if W == "1":
    G=6.6743e-11; MS=1.98847e30; KPC=3.0856776e19; J=json.load(open(HERE+"/../ROOM/room_light_real.json"))["rows"]; mid=(10.5,10.85,11.1,11.35)
    for f,a0 in (("canonical",9.3603e-11),("alt",1.1312e-10)):
        for R in (50.,100.):
            for g in (2.,2.5):
                q=J[f]["main"]["R"][f"FIXED|{R:g}|{g:g}"]; o=[]
                for l,N,Y in zip(mid,q["N"],q["Y"]):
                    b=N*10**l; rm=np.sqrt(G*b*MS/a0)/KPC; E=1000*(b/5e10)**(1/3); e=3-g; dM=Y*e*R**(e-1)/(E**e-R**e); law=lambda r:.5+np.sqrt(.25+(r/rm)**2); ex=lambda r:dM*r**3/(3*R**2)/law(r)      # masses in units of b
                    r=np.linspace(1,R,4000); i=ex(r)>.05; o.append(f"{100*ex(R):.0f}% ({r[i][0]:.0f} kpc)" if i.any() else f"{100*ex(R):.0f}% (all)")
                print(f"{f} R1 {R:g} slope {g:g}: least extra pull at R1 (law held to 5 per cent out to), four mass bins: "+", ".join(o))
    sys.exit()
from room_pairs import *
def runD(T,t,f,R,ton,dt=.004,eps=5.):
    b1,b2=1.3*10**T["l1"],1.3*10**T["l2"]; r,v=T["r"].copy(),T["v"].copy(); n=int(round(t/dt)); h=t/n*GYR; L1,L2=b1*lawX(x1(b1,R,"FIXED",f)),b2*lawX(x1(b2,R,"FIXED",f))
    def acc(r,i):
        d=np.sqrt((r*r).sum(1)); m1,m2=np.maximum(menc(T["M1"],T["Rv1"],d),b1),np.maximum(menc(T["M2"],T["Rv2"],d),b2); p=m1+m2
        if i*t/n>=ton-1e-9: Q1,Q2=np.minimum(m1-b1,L1),np.minimum(m2-b2,L2); p=p-Q1*Q2/m2-Q2*Q1/m1
        return r*(-G*p/(d*d+eps*eps)/d+ML.OL*ML.H0**2)[:,None]
    a=acc(r,0)
    for i in range(n): v+=.5*h*a; r+=h*v; a=acc(r,i+1); v+=.5*h*a
    return dict(T,r=r,v=v)
O=stored(); T=ML.truepairs()
for f in FT:
    for R in (100.,300.):
        for n,ton in (("main",0.),("lag 0.5 Gyr",.5)): O[f,n,"DRAG",R,1.,1.]=[ML.widths(ML.project(runD(T,T8,f,R,ton),seed=5 if k==0 else 4+k))[0][0].tolist() for k in WS.SD]
        print(f"{f} core {R:g} kpc, core drags its outskirts: {grade(O,(f,'DRAG',R,1.),part=True)[0][0]:.2f} errors beyond no slow fall",flush=True)
