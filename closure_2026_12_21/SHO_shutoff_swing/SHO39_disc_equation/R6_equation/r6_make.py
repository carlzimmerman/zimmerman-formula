"""R6 step 1: pulls in the plane of set-A galaxies for the time-dependent candidates, on SHO23's mass model (no speeds used). Stored in store/GALAXY.npz, arrays (5,5,n).
Equation H (heat): d psi/dt = D (lap psi - S), S = div[(nu-1) grad phi_N] = the quasi-linear source of the law's extra field. Start: round. Exact solution psi(t) = psi_static - K * (psi_static - psi_start), K = heat kernel exp(-r^2/l^2), l^2 = 4 D t.
Heat step: 12 backward Euler steps on SHO23's finite volumes.   nice -n 10 python3 -B r6_make.py PART OF"""
import os,sys,time; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path.insert(0,L); sys.dont_write_bytecode=True; os.chdir(L)
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, s39_try as Y, s39_fit as F, sho23_solver as S, sho23_field as SF
G=S.G; LS=(.5,1.,1.4,2.,2.8,4.,8.); NS=12
class Ops:
    """heat steps on one grid; g.op is +laplacian integrated over a cell"""
    def __init__(s,g):
        s.g=g; one=np.ones((g.nr,g.nt)); s.A=g.op(one,np.ones((g.nr,g.nt-1))); s.V=g.w.sum((2,3)).ravel(); s.h={}; g.newton(one*0)
    def heat(s,d,l):
        if l not in s.h: s.h[l]=sl.splu((sp.diags(s.V)-l*l/4/NS*s.A).tocsc())
        x=d.ravel()
        for _ in range(NS): x=s.h[l].solve(s.V*x)
        return x.reshape(d.shape)
def shells(g,Mr,flat=False):
    """cell masses (upper half) of a body with enclosed mass Mr at the radial faces: round, or all of it in the two layers of cells next to the plane"""
    m=np.diff(Mr)/2; q=np.zeros((g.nr,g.nt))
    if flat: q[:,-2:]=(m/2)[:,None]
    else: q[:]=m[:,None]*g.dc
    return q
def law(M,r,a0): y=np.maximum(G*M/r**2,1e-12); return (S.nu_s(y/a0)-1)*y*r*r/G      # law's extra mass for baryons M inside r
def pulls(g,o,M,R,a0,full=True):
    PN=g.newton(M); a,c=g.grads(PN); src=(g.op(S.nu_s(a/a0),S.nu_s(c/a0))@PN.ravel()).reshape(M.shape)/(4*np.pi*G); X=src-M; psi=g.newton(X)
    Mb=np.concatenate([[0],2*M.sum(1).cumsum()]); Mph=np.concatenate([[0],2*X.sum(1).cumsum()]); r=np.maximum(g.rf,1e-9); Ms=law(Mb,r,a0); Ms[0]=0; Mph[0]=0
    out=dict(gN=g.gplane(PN,R),ql=g.gplane(psi,R)); rs=dict(phi=Mph,s=Ms)
    for k,Mr in rs.items():
        P=g.newton(shells(g,Mr)); out["round_"+k]=g.gplane(P,R)
        for l in LS: out[f"heat_{k}_{l:g}"]=g.gplane(psi-o.heat(psi-P,l),R)
    out["flat_s"]=g.gplane(g.newton(shells(g,Ms,True)),R)                              # same enclosed mass, all in the plane
    for lam in (3,10):                                                                 # start: the same baryons, round, lam times larger
        Mp=np.interp(r/lam,r,Mb,left=0); Mq=law(np.maximum(Mp,1e-30),r,a0); Mq[0]=0; P=g.newton(shells(g,Mq))
        for l in (2.,8.,30.): out[f"prog{lam}_{l:g}"]=g.gplane(psi-o.heat(psi-P,l),R)
    return out
if __name__=="__main__":
    a,b=int(sys.argv[1]),int(sys.argv[2]); t0=time.time(); k=0
    for n in F.names("A")[a::b]:
        f=os.path.join(H,"store",n+".npz")
        if os.path.exists(f): continue
        m=Y.model(n)
        if m is None: print("no model",n); continue
        g=m.g; op=Ops(g); D={}
        for i,U in enumerate(SF.UN):
            M=m.Mg+U*m.Md+1.4*U*m.Mb
            for j,q in enumerate(SF.AN):
                for key,v in pulls(g,op,M,m.R,q/S.ACC).items(): D.setdefault(key,np.zeros((5,5,len(m.R))))[i,j]=v
        np.savez(f,**D); k+=1
        if k==1: print(n,f"{time.time()-t0:.0f} s, grid {g.rf[0]:.3g} to {g.rf[-1]:.3g} kpc {g.nr}x{g.nt}",flush=True)
    print(k,"galaxies",f"{time.time()-t0:.0f} s")
