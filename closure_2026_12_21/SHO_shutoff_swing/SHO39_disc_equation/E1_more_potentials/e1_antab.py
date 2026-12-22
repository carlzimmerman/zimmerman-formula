"""set A: extra pull of the anisotropic members (p = 3/4, q = 0) per unit K over the round pull. The term is homogeneous (pull ~ sqrt(M a0)), so one solve per mass-to-light node serves all a0 nodes.
Stops after 100 s, run again until it says done. Run: python3 e1_antab.py C"""
import sys,time; from e1_aniso import *; import s39_try as Y, sho23_field as SF
np.seterr(all="ignore")
if __name__=="__main__":
    c=float(sys.argv[1]); t0=time.time(); N=[n for n in Y.F.names("A")]; left=0; worst=0
    for n in N:
        f=os.path.join(L,"cache",f"e1an_{c:g}_{n}.npz")
        if os.path.exists(f): continue
        if time.time()-t0>100: left+=1; continue
        m=Y.model(n)
        if m is None: print("no model",n); continue
        o=np.full((5,5,len(m.R)),np.nan); aa=SF.AN[2]/S.ACC
        for i,U in enumerate(SF.UN):
            M=m.Mg+U*m.Md+1.4*U*m.Mb; gN=m.gc[0]+U*m.gc[1]+1.4*U*m.gc[2]; P,it,e=extra_c(m.g,m.g.newton(M),aa,c,tol=1e-6,it=80); worst=max(worst,e); gx=m.g.gplane(P,m.R)
            for j,a in enumerate(SF.AN):
                a0=a/S.ACC; o[i,j]=np.where(gN>0,gx*np.sqrt(a0/aa)/(S.nu_s(np.maximum(gN,1e-9)/a0)*gN),np.nan)
        np.savez(f,t=o)
    print(f"c {c}: left {left}, worst residual this run {worst:.0e}, {time.time()-t0:.0f} s")
