"""R6, the vector field with a Gauss law: div g_x = 4 pi G rho_x always (g_x counted along the gradient), d g_x/dt = 4 pi G J_x - D curl curl g_x. The part with a curl is curl(A phi^), d A/dt = -D K A, K = -(lap - 1/R^2), A = 0 on the axis and in the plane.
Two closures for the current: P (J_x = d/dt of (nu-1) g_N: memory of the round relation's own vector) and F (sources slide along spheres while the disc forms, no rotation: start = round cloud).
r6_vector.py ideal | make PART OF     ideal: ln V minus round relation, exponential disc.  make: store/vec_GALAXY.npz with closure F, l = 1, 2, 4 kpc"""
import os,sys; import r6_make as Q, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
S=Q.S; G=S.G; H=Q.H; NS=Q.NS; g4=4*np.pi*G
class Curl:
    def __init__(s,g):
        s.g=g; one=np.ones((g.nr,g.nt)); s.V=g.w.sum((2,3)); r=g.rc[:,None]; d=s.V/(r*np.sin(g.tc))**2; s.dp=np.pi/2-g.tc[-1]; d[:,-1]+=2*np.pi*g.ar/s.dp
        s.K=(sp.diags(d.ravel())-g.op(one,np.ones((g.nr,g.nt-1)))).tocsc(); s.h={}
    def solve(s,j): return sl.spsolve(s.K,(s.V*j).ravel()).reshape(j.shape)
    def heat(s,A,l):
        if l not in s.h: s.h[l]=sl.splu((sp.diags(s.V.ravel())+l*l/4/NS*s.K).tocsc())
        x=A.ravel()
        for _ in range(NS): x=s.h[l].solve(s.V.ravel()*x)
        return x.reshape(A.shape)
    def plane(s,A,R): return np.interp(np.log(R),s.g.xc,-A[:,-1]/s.dp/s.g.rc)      # radial component in the plane
def static(g,M,a0):
    PN=g.newton(M); a,c=g.grads(PN); X=(g.op(S.nu_s(a/a0),S.nu_s(c/a0))@PN.ravel()).reshape(M.shape)/g4-M; return PN,X,g.newton(X)
def startF(g,X,psi):
    """A of (round cloud with the same mass on every sphere) minus the static field, from the radial component"""
    m=np.concatenate([[0],2*X.sum(1).cumsum()]); mc=(m[1:]+m[:-1])/2; f=G*mc/g.rc**2; d=np.empty_like(psi); d[1:-1]=(psi[2:]-psi[:-2])/(2*g.dx); d[0]=d[1]; d[-1]=d[-2]; pr=d/g.rc[:,None]; pr=pr+(f-(pr*g.dc).sum(1))[:,None]*0
    T=(pr*g.dc).sum(1)[:,None]-pr                                                    # its own mean over the sphere: no monopole
    F=np.concatenate([np.zeros((g.nr,1)),(T*g.dc).cumsum(1)],1); Fc=(F[:,1:]+F[:,:-1])/2; return Fc*g.rc[:,None]/np.sin(g.tc)
def startP(g,PN,a0,C):
    x,t=g.xc,g.tc; r=g.rc[:,None]; e=lambda A,s:np.concatenate([A[:,:1],A,s*A[:,-1:]],1); te=np.concatenate([[-t[0]],t,[np.pi-t[-1]]])
    dr=np.gradient(PN,x,axis=0)/r; dt=np.gradient(e(PN,1),te,axis=1)[:,1:-1]/r; w=S.nu_s(np.hypot(dr,dt)/a0)-1; Pr,Pt=w*dr,w*dt; j=(np.gradient(r*Pt,x,axis=0)/r-np.gradient(e(Pr,1),te,axis=1)[:,1:-1])/r; return C.solve(j)
if __name__=="__main__":
    if sys.argv[1]=="ideal":
        import s39_ideal as I
        a0=I.A0; Rd=3.; R=np.array([.5,1,1.5,2,3,5,8])*Rd; print("ln V minus round relation at R/Rd = .5 1 1.5 2 3 5 8; exponential disc; l = sqrt(4Dt) in disc lengths")
        for y in (.03,.3):
            for hz in (.1,.02):
                g=S.Grid(.01*Rd,400*Rd,200,130); M=g.mass(lambda RR,z:y*a0*Rd**2/G/(4*np.pi*Rd**2*hz*Rd)*np.exp(-RR/Rd-z/hz/Rd)); PN,X,psi=static(g,M,a0); C=Curl(g); gN=g.gplane(PN,R); rd=S.nu_s(gN/a0)*gN; ql=gN+g.gplane(psi,R); p=lambda q:" ".join(f"{v:+.3f}" for v in .5*np.log(np.maximum(q,1e-9)/rd))
                print(f"GM/(Rd^2 a0) {y}, height {hz} Rd\n   static (action)     {p(ql)}")
                AP=startP(g,PN,a0,C); AF=startF(g,X,psi); print(f"   closure P, l = 0    {p(ql+C.plane(AP,R))}   (check: must be 0)")
                for l in (.1,.3,1.,3.): print(f"   closure P, l = {l:<4g} {p(ql+C.plane(C.heat(AP,l*Rd),R))}")
                m=np.concatenate([[0],2*X.sum(1).cumsum()]); print(f"   closure F, l = 0    {p(ql+C.plane(AF,R))}\n   round cloud direct  {p(gN+G*np.interp(R,g.rf,m)/R**2)}")
                for l in (.3,1.,3.): print(f"   closure F, l = {l:<4g} {p(ql+C.plane(C.heat(AF,l*Rd),R))}",flush=True)
    else:
        a,b=int(sys.argv[2]),int(sys.argv[3])
        for n in Q.F.names("A")[a::b]:
            m=Q.Y.model(n); g=m.g; C=Curl(g); D={}
            for i,U in enumerate(Q.SF.UN):
                M=m.Mg+U*m.Md+1.4*U*m.Mb
                for j,q in enumerate(Q.SF.AN):
                    PN,X,psi=static(g,M,q/S.ACC); AF=startF(g,X,psi)
                    for l in (1.,2.,4.): D.setdefault(f"vecF_{l:g}",np.zeros((5,5,len(m.R))))[i,j]=C.plane(C.heat(AF,l),m.R)
            np.savez(os.path.join(H,"store","vec_"+n+".npz"),**D)
        print("done")
