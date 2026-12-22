"""E4: per-galaxy ingredients on SHO23's mass model (set A, no speeds used), stored in ../cache/e4_GALAXY.npz. Arrays (5,5,n) unless said.
gN Newton pull; act the action's pull (stored T); msph baryon mass inside the sphere r=R; mph extra mass inside that sphere of the quasi-linear field (its flux); Mb total baryons (5,5);
iso_K pull of a cloud of 1 M_b with density exp(-Phi/s2), s2 = k sqrt(G M_b a0), Phi the galaxy's own (quasi-linear) potential, its own weight left out.
nice -n 10 python3 -B e4_make.py PART OF [SETS]   (SETS other than A only after ADDENDUM_A13.md is committed; no speed is used in any case)"""
import os,sys,time; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path.insert(0,L); sys.dont_write_bytecode=True
import numpy as np, s39_try as Y, s39_fit as F
import sho23_solver as S, sho23_field as SF
KS=dict(i22=2/9,i10=.1,i05=.05,i30=.3); a,b=int(sys.argv[1]),int(sys.argv[2]); t0=time.time(); n0=0
sets=sys.argv[3] if len(sys.argv)>3 else "A"
if sets!="A":
    import s39_final as Z
    if not Z.frozen(): sys.exit("refused: ADDENDUM_A13.md is not committed")
for n in F.names(sets)[a::b]:
    f=os.path.join(L,"cache","e4_"+n+".npz")
    if os.path.exists(f): continue
    m=Y.model(n)
    if m is None: print("no model",n); continue
    g=m.g; R=m.R; x=F.NM[n]; T=x["T"]; nR=len(R); o={k:np.zeros((5,5,nR)) for k in ["gN","act","msph","mph"]+list(KS)}; Mb=np.zeros((5,5)); cum=lambda M:np.interp(R,g.rf,np.concatenate([[0],2*M.sum(1).cumsum()]))
    for i,U in enumerate(SF.UN):
        M=m.Mg+U*m.Md+1.4*U*m.Mb; gN=m.gc[0]+U*m.gc[1]+1.4*U*m.gc[2]; ms=cum(M); PN=g.newton(M); fa,fc=g.grads(PN)
        for j,q in enumerate(SF.AN):
            a0=q/S.ACC; src=(g.op(S.nu_s(fa/a0),S.nu_s(fc/a0))@PN.ravel()); P=g.lu.solve(src).reshape(g.nr,g.nt); src=src.reshape(g.nr,g.nt)/(4*np.pi*S.G); Mt=2*M.sum(); Mb[i,j]=Mt; r=S.nu_s(np.maximum(gN,1e-9)/a0)*gN
            o["gN"][i,j]=gN; o["act"][i,j]=r*np.exp(T[i,j]); o["msph"][i,j]=ms; o["mph"][i,j]=cum(src)-ms
            for k,kk in KS.items():
                e=-(P-P.min())/(kk*np.sqrt(S.G*Mt*a0)); d=np.exp(np.maximum(e,-600))*g.w.sum((2,3)); d*=Mt/(2*d.sum()); o[k][i,j]=g.gplane(g.newton(d),R)
    np.savez(f+f".{os.getpid()}.npz",Mb=Mb,R=R,**o); os.replace(f+f".{os.getpid()}.npz",f); n0+=1
print(f"{n0} galaxies {time.time()-t0:.0f} s")
