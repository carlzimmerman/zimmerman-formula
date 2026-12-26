"""Form B (free flux) with the helper, lumpy moving box, all conditions together.  c = 4 pi G = 1, kappa = 4, box 2 pi.
Space h = psi^4 x flat; densities per flat volume.  Everything comes from ONE function G; the conditions are its stationary points:
 dG/dN = 0 energy condition | dG/dP = 0 flux equation | dG/dY = 0 charge condition | dG/dnu = 0 mean of Y | dG/dpsi = 0 lapse equation
 (what keeps k even, the consequence of the helper's condition) | c: multiplier of the even part (the helper has none).
Triangles (linear pieces), so that divergence and gradient are exact partners; the threshold is kept sharp:
 W' = 0 for D < D0 ("free"), W' = f a E(D) for D > D0 ("moving"), and at D = D0 anything in between ("stuck": the step filled in)."""
import numpy as np, torch, warnings
warnings.filterwarnings('ignore',message='.*matmul')      # false alarms of this machine's matrix library; results are checked by G's slopes
torch.set_num_threads(1); torch.set_default_dtype(torch.float64)
eps=.003; D0=.08/1.08; kap=4.
def EofD(D): B=1+eps-D; return (-B+(B*B+4*eps*D)**.5)/(2*eps)
E0=EofD(D0)
def w_(E,log=np.log): return log(1+E)+1/(1+E)+eps*E*E/2
class Box:
    def __init__(s,n,R,a,V,f=1.,k=0.,bg=None,true=False,rho_o=1.):
        s.n,s.a,s.f,s.k,s.bg,s.true=n,a,f,k,bg,true; s.rr=.4; d=s.d=2*np.pi/n; s.m=d*d; s.A=d*d/2
        x,z=np.meshgrid(np.arange(n)*d,np.arange(n)*d,indexing="ij"); s.x,s.z=x,z
        s.rc=R*(1+.5*np.cos(x+.3)*np.cos(z)+.4*np.sin(2*z-x)+.3*np.cos(2*x+z)); v=V*np.array([.3*np.sin(z)+.2*np.cos(x+z),0*x,.25*np.cos(x)-.2*np.sin(2*x+z)])
        s.u=v/np.sqrt(1-(v**2).sum(0)); J=s.rc*s.u; Jm=J.mean((1,2)); s.ro=rho_o*R+0*x; s.uo=(-Jm/(rho_o*R))[:,None,None]+0*s.u
        q=np.fft.fftfreq(n,1/n); q[n//2]=0; kx,kz=np.meshgrid(q,q,indexing="ij"); k2=kx**2+kz**2; ik=np.where(k2>0,1/np.where(k2>0,k2,1),0); kk=[kx,0*kx,kz]
        Jk=[np.fft.fft2(J[i]-Jm[i]) for i in range(3)]; kV=1.5*sum(kk[i]*Jk[i] for i in range(3))*ik; Vf=[(2*Jk[i]-kk[i]*kV/3)*ik for i in range(3)]; I=lambda t:np.fft.ifft2(t).real
        Ab=np.array([[I(1j*kk[i]*Vf[j]+1j*kk[j]*Vf[i])-(2/3 if i==j else 0)*I(1j*kV) for j in range(3)] for i in range(3)]); s.A2=(Ab**2).sum((0,1))   # trace-free shear, from the momentum condition
        c=np.arange(n); s.lam=(4-2*np.cos(2*np.pi*c/n)[:,None]-2*np.cos(2*np.pi*c/n)[None])          # stiffness on waves
        s.Rk=0*x; s.psi=1+0*x
        id_=np.arange(n*n).reshape(n,n); r=lambda t,i,j:np.roll(np.roll(t,-i,0),-j,1); s.tri=np.stack([np.stack([r(id_,0,0),r(id_,1,0),r(id_,0,1)]),np.stack([r(id_,1,1),r(id_,0,1),r(id_,1,0)])])  # (2,3,n,n)
        Kd=np.zeros((n*n,n*n)); i0=id_.ravel()
        for t in (r(id_,1,0),r(id_,-1,0),r(id_,0,1),r(id_,0,-1)): Kd[i0,t.ravel()]-=1
        s.K=Kd+4*np.eye(n*n)
    # --- triangle tools: arrays (2 triangles, n, n), vectors (2 components, 2, n, n)
    def avg(s,q): return q.reshape(-1)[s.tri].mean(1)
    def grad(s,q): r=lambda i,j:np.roll(np.roll(q,-i,0),-j,1); a,b,c_,e=q,r(1,0),r(0,1),r(1,1); return np.stack([np.stack([b-a,e-c_]),np.stack([c_-a,e-b])])/s.d
    def div_t(s,P):            # sum over triangles of area P.grad(phi_i)
        a,b=P[:,0],P[:,1]; r=np.roll
        return (-(a[0]+a[1])+r(a[0]-b[1],1,0)+r(a[1]-b[0],1,1)+r(r(b[0]+b[1],1,0),1,1))*s.A/s.d
    def solveK(s,b): bk=np.fft.fft2(b); l=s.lam.copy(); l[0,0]=1; bk[0,0]=0; return np.fft.ifft2(bk/l).real
    # --- flux, charge and potential for a given lapse and psi (convex problem, split-step, exact threshold)
    def flux(s,N,P,U,it=20000,tol=1e-12):
        a=s.a; ps=s.avg(s.psi); p2,p4=ps**2,ps**4; NT=s.avg(N)*p2*s.f; r=s.rr*s.f; h6=s.psi**6; s.nu=s.rc.sum()/h6.sum(); b=(s.rc-s.nu*h6)*s.m/a     # unknown P/a
        for i in range(it):
            v=(P if s.Q is None else s.Q)-U
            vm=np.sqrt((v**2).sum(0))+1e-300; 
            # moving: p4 (E/(1+E)+eps E) + NT E/r = vm  ->  g E^2 + (g + p4 - vm) E - vm = 0, g = p4 eps + NT/r
            g=p4*eps+NT/r; q=g+p4-vm; E=(-q+np.sqrt(q*q+4*g*vm))/(2*g); lo=p4*D0; hi=lo+NT*E0/r
            pm=np.where(vm<=lo,vm,np.where(vm<=hi,lo,p4*(E/(1+E)+eps*E))); Pn=v*pm/vm
            V=Pn+U; mu=s.solveK(s.div_t(V)-b); Q=V-s.grad(mu)
            if s.bg is not None: Q=Q-Q.mean((1,2,3))[:,None,None,None]+np.array(s.bg)[:,None,None,None]
            U=U+Pn-Q; du=np.abs(Pn-Q).max(); dq=np.abs(Q-s.Q).max() if s.Q is not None else 1; s.Q=Q; P=Pn
            if max(du,dq)<tol: break
        s.zone=np.where(vm<=lo,0,np.where(vm<=hi,1,2)); g_=-r*U                    # g_ = N psi^2 W' n / a  (= grad Y + slope)
        s.sig=g_.mean((1,2,3)) if s.bg is not None else np.zeros(2); y=s.solveK(s.div_t(g_-s.sig[:,None,None,None])/1.); y=y-(y*h6).sum()/h6.sum(); s.its=i+1
        return P,U,y,g_
    def nodesum(s,t): o=np.zeros(s.n**2); [np.add.at(o,s.tri[T,j].ravel(),t[T].ravel()/3) for T in (0,1) for j in range(3)]; return o.reshape(s.n,s.n)
    def Wt(s,P):  D=np.sqrt((P**2).sum(0))/s.avg(s.psi)**4; return np.where(D>D0*(1+1e-13),s.f*s.a**2*(w_(EofD(np.maximum(D,D0)))-w_(E0)),0.)
    def matter(s,psi):
        u2,uo2=(s.u**2).sum(0),(s.uo**2).sum(0); e,eo=np.sqrt(1+u2/psi**4),np.sqrt(1+uo2/psi**4); return s.rc*e+s.ro*eo, -2*(s.rc*u2/e+s.ro*uo2/eo)/psi**5
    def lapse(s,P,g_,y,N):
        """dG/dpsi = 0, linear in N at given flux; mean of N (by volume) = 1"""
        n2=s.n**2; ps=s.avg(s.psi); psi=s.psi; W=s.Wt(P); Pm=np.sqrt((P**2).sum(0))*s.a; gm=np.sqrt((g_**2).sum(0))*s.a
        Kp=(s.K@psi.ravel()); T1=-(8/kap)*(np.diag(Kp)+s.K@np.diag(psi.ravel())); _,de=s.matter(psi)
        g1=-6*psi**-7*s.A2/kap-4*s.k**2*psi**5/kap+de-2*psi*s.Rk      # the helper's stretch leaves k as it is
        A=T1+np.diag((g1*s.m).ravel()); NT=s.avg(N); co=(6*ps**5*W-4*ps*(gm/NT/ps**2)*Pm)*s.A
        for T in (0,1):
            for i in range(3):
                for j in range(3): np.add.at(A,(s.tri[T,i].ravel(),s.tri[T,j].ravel()),co[T].ravel()/9)
        r1=6*psi**5*s.m; r2=6*s.nu*y*s.a*psi**5*s.m; S=np.linalg.solve(A,np.stack([r1.ravel(),r2.ravel()],1)); vol=(psi**6).ravel(); c=(vol.sum()-vol@S[:,1])/(vol@S[:,0]); s.c=c
        return (c*S[:,0]+S[:,1]).reshape(s.n,s.n)
    def energy(s,P):
        """dG/dN = 0: true state: solve for psi; else choose the curvature Rk that meets it (space flat by hand)"""
        if not s.true: s.Rk=(s.matter(s.psi)[0]+s.A2/kap-(2/3)*s.k**2/kap)+s.nodesum(s.Wt(P)*s.A)/s.m; return
        for _ in range(60):
            psi=s.psi; ps=s.avg(psi); W=s.Wt(P); D=np.sqrt((P**2).sum(0))/ps**4; W1=np.where(D>D0,s.f*s.a*EofD(np.maximum(D,D0)),0.); e,de=s.matter(psi); Kp=(s.K@psi.ravel()).reshape(psi.shape)
            F=-(8/kap)*psi*Kp+s.m*(psi**-6*s.A2/kap-(2/3)*s.k**2*psi**6/kap+e)+s.nodesum(ps**6*W*s.A)
            J=-(8/kap)*(np.diag(Kp.ravel())+np.diag(psi.ravel())@s.K)+np.diag((s.m*(-6*psi**-7*s.A2/kap-4*s.k**2*psi**5/kap+de)).ravel()); co=(6*ps**5*W-4*ps**5*W1*D*s.a)*s.A
            for T in (0,1):
                for i in range(3):
                    for j in range(3): np.add.at(J,(s.tri[T,i].ravel(),s.tri[T,j].ravel()),co[T].ravel()/9)
            st=np.linalg.solve(J,-F.ravel()).reshape(psi.shape); t=min(1,.3/np.abs(st/psi).max()); s.psi=psi+t*st
            if np.abs(st).max()<1e-13: break
    def together(s,N,P,out=60,damp=1.,tol=1e-10,itf=20000,U=None):
        """lapse, flux, potential (and psi) together: go round until nothing moves"""
        s.Q=None; U=np.zeros_like(P) if U is None else U; h=[]
        for i in range(out):
            P,U,y,g_=s.flux(N,P,U,itf,1e-12 if not h else max(1e-12,min(1e-6,1e-4*h[-1]))) if h else s.flux(N,P,U,itf,1e-6); old=s.psi; s.energy(P); Nn=s.lapse(P,g_,y,N); ch=max(np.abs(Nn-N).max(),np.abs(s.psi-old).max()); s.neg=int((Nn<=0).sum()); N=np.maximum(N+damp*(Nn-N),.3*N); h.append(ch)      # a step may not turn the lapse over
            if ch<tol or not np.isfinite(ch) or ch>1e6: break
        if np.isfinite(h[-1]) and h[-1]<tol: P,U,y,g_=s.flux(N,P,U,itf,1e-13)          # last polish of the flux
        s.hist=h; s.N,s.P,s.y,s.g=N,P,y,g_; return h
    # --- the one function G, for torch: variables as one flat vector
    def pack(s):
        fz=s.zone; s.im,s.ist=np.where(fz.ravel()!=1)[0],np.where(fz.ravel()==1)[0]; P=s.P.reshape(2,-1)*s.a; th=np.arctan2(P[1,s.ist],P[0,s.ist]); g=s.bg is not None
        parts=[s.N.ravel(),P[0,s.im],P[1,s.im],th,s.y.ravel()*s.a,np.array([s.nu]),(s.sig*s.a if g else np.zeros(0)),2*np.log(s.psi).ravel(),np.array([s.c])]
        nm=["N","P0","P1","th","Y","nu","sig","s","c"]; s.sl={}; i=0
        for a,b in zip(nm,parts): s.sl[a]=slice(i,i+len(b)); i+=len(b)
        s.Vol=(s.psi**6).sum()*s.m; return np.concatenate(parts)
    def G(s,v,rc=None,ro=None,Jfix=False):
        T=lambda q:torch.as_tensor(np.asarray(q)); sl=s.sl; n=s.n; N=v[sl["N"]]; Y=v[sl["Y"]]; nu=v[sl["nu"]][0]; psi=torch.exp(v[sl["s"]]/2); c=v[sl["c"]][0]; tri=T(s.tri).reshape(2,3,-1)
        rc0,ro0=T(s.rc.ravel()),T(s.ro.ravel()); rc=rc0 if rc is None else rc; ro=ro0 if ro is None else ro; u=T(s.u.reshape(3,-1)); uo=T(s.uo.reshape(3,-1))
        if Jfix: u=u*(rc0/rc); uo=uo*(ro0/ro)              # momentum per volume kept where the amount changes
        av=lambda q:torch.cat([q[tri[0]].mean(0),q[tri[1]].mean(0)]); 
        def gr(q): a=q[tri]; return torch.stack([torch.cat([a[0,1]-a[0,0],a[1,0]-a[1,1]]),torch.cat([a[0,2]-a[0,0],a[1,0]-a[1,2]])])/s.d
        pT=av(psi); im,ist=T(s.im),T(s.ist); P=torch.zeros(2,2*n*n); P=P.index_put((torch.tensor([0]),im),v[sl["P0"]]).index_put((torch.tensor([1]),im),v[sl["P1"]])
        if len(s.ist): r=s.a*D0*pT[ist]**4; P=P.index_put((torch.tensor([0]),ist),r*torch.cos(v[sl["th"]])).index_put((torch.tensor([1]),ist),r*torch.sin(v[sl["th"]]))
        mv=T(np.where(s.zone.ravel()==2)[0]); Dm=torch.sqrt((P[:,mv]**2).sum(0))/pT[mv]**4/s.a; W=s.f*s.a**2*(w_(EofD(Dm),torch.log)-w_(E0))
        e=torch.sqrt(1+(u**2).sum(0)/psi**4); eo=torch.sqrt(1+(uo**2).sum(0)/psi**4); g=gr(psi); gN=gr(N*psi)
        H=-(8/kap)*(gN*g).sum()*s.A+(N*(psi**-6*T(s.A2.ravel())/kap-(2/3)*s.k**2*psi**6/kap+rc*e+ro*eo-psi**2*T(s.Rk.ravel()))).sum()*s.m
        H=H+(av(N)[mv]*pT[mv]**6*W).sum()*s.A-(P*gr(Y)).sum()*s.A-(Y*(nu*psi**6-rc)).sum()*s.m
        if s.bg is not None: H=H-(v[sl["sig"]]*(P.sum(1)*s.A-T(np.array(s.bg)*s.a)*(2*np.pi)**2)).sum()
        return H-c*((psi**6).sum()*s.m-s.Vol)
    def hess(s,v,**kw):
        f=lambda q:s.G(q,**kw); return torch.autograd.functional.hessian(f,v,vectorize=True).numpy()
    def unpack(s,v):
        v=np.asarray(v); n=s.n; sl=s.sl; s.N=v[sl["N"]].reshape(n,n).copy(); s.y=v[sl["Y"]].reshape(n,n)/s.a; s.nu=float(v[sl["nu"]][0]); s.psi=np.exp(v[sl["s"]]/2).reshape(n,n); s.c=float(v[sl["c"]][0])
        s.sig=v[sl["sig"]]/s.a if s.bg is not None else np.zeros(2); P=np.zeros((2,2*n*n)); P[0,s.im]=v[sl["P0"]]/s.a; P[1,s.im]=v[sl["P1"]]/s.a; r=D0*s.avg(s.psi).ravel()[s.ist]**4; P[0,s.ist]=r*np.cos(v[sl["th"]]); P[1,s.ist]=r*np.sin(v[sl["th"]])
        s.P=P.reshape(2,2,n,n); s.g=s.grad(s.y)+s.sig[:,None,None,None]
    def rezone(s):
        """does every triangle still sit in its zone?  move those that do not; returns how many moved"""
        ps=s.avg(s.psi); D=np.sqrt((s.P**2).sum(0))/ps**4; gm=np.sqrt((s.g**2).sum(0)); cap=s.avg(s.N)*ps**2*s.f*E0; z=s.zone.copy(); dot=(s.g*s.P).sum(0)
        t=1e-11; z[(s.zone==0)&(D>D0*(1+t))]=1; z[(s.zone==2)&(D<D0*(1-t))]=1; z[(s.zone==1)&(gm>cap*(1+t))]=2; z[(s.zone==1)&(dot<-t)]=0; k=int((z!=s.zone).sum()); s.zone=z; return k
    def newton(s,it=25,verbose=False):
        """all conditions at once by Newton's way on G; free directions get the smallest step.  returns size of the last slope, number of moved triangles in the last pass"""
        for i in range(it):
            v=torch.tensor(s.pack(),requires_grad=True); g,=torch.autograd.grad(s.G(v),v); g=g.numpy(); H=s.hess(v.detach()); st=-np.linalg.lstsq(H,g,rcond=1e-11)[0]
            lN=st[s.sl["N"]]/s.N.ravel(); t=min(1.,.5/max(1e-300,np.abs(lN).max())); s.unpack(v.detach().numpy()+t*st); s.N_scale=(s.N*s.psi**6).mean()/(s.psi**6).mean(); s.N/=s.N_scale; s.y/=s.N_scale; s.g/=s.N_scale; s.c/=s.N_scale; s.sig=s.sig/s.N_scale
            if not s.true: s.energy(s.P)
            mv=s.rezone()
            if verbose: print("      newton",i,"slope %.1e"%np.abs(g).max(),"step %.1e"%np.abs(st).max(),"t %.2f"%t,"moved",mv,flush=True)
            if np.abs(g).max()<1e-11 and mv==0: break
        return np.abs(g).max(),mv
