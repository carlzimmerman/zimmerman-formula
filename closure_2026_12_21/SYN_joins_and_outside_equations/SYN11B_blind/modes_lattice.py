"""T1(a): Dirac count on a small periodic lattice, all metric components, generic uneven background, two dusts.
Units c = 1, 16 pi G = 1. Fields depend on x and y (tensor components in all three directions). chi is the lattice's own bracket {S, H_tot}.
H_i (3 first-class constraints per point) is not put in the matrix: it holds by spatial covariance, HAND."""
import sys, numpy as np, torch
torch.set_default_dtype(torch.float64); torch.set_num_threads(2)
L=7; NP=L*L; x1=2*np.pi*np.arange(L)/L
d=np.array([[0 if i==j else .5*(-1)**(i-j)/np.sin((x1[i]-x1[j])/2) for j in range(L)] for i in range(L)]); I=np.eye(L)
D=torch.stack([torch.tensor(np.kron(d,I)),torch.tensor(np.kron(I,d)),torch.zeros(NP,NP)])   # D[i] f
X,Y=[torch.tensor(a.ravel()) for a in np.meshgrid(x1,x1,indexing='ij')]
sym=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
def full(v):   # 6 x NP -> NP x 3 x 3
    return torch.stack([torch.stack([v[[k for k,s in enumerate(sym) if s in((a,b),(b,a))][0]] for b in range(3)],-1) for a in range(3)],-2)
half=torch.tensor([1.,1,1,.5,.5,.5])[:,None]
def ricci(hh):
    hi=torch.linalg.inv(hh); dh=torch.einsum('kxy,yab->xkab',D,hh)
    Gl=.5*(dh.permute(0,2,1,3)+dh.permute(0,2,3,1)-dh)     # Gl[x,k,a,b] = Gamma_{k ab}
    Ga=torch.einsum('xck,xkab->xcab',hi,Gl); dG=torch.einsum('dxy,ycab->xdcab',D,Ga)
    Ric=torch.einsum('xccab->xab',dG)-torch.einsum('xbcac->xab',dG)+torch.einsum('xccd,xdab->xab',Ga,Ga)-torch.einsum('xcbd,xdac->xab',Ga,Ga)
    return torch.einsum('xab,xab->x',hi,Ric)
class P: n=8; xi=20.; K0=1.; a0=.05; Lam=None; g=(.10,.04)   # uniform part of D phi: the galaxy-like gradient
def Kof(p,eta,P):
    c=1.5*P.n*P.xi*P.K0*eta**2; f=lambda K:2*K+c*(K/P.K0)**(P.n-1)+p
    K=(-p/2).detach().clone()
    with torch.no_grad():
        for _ in range(60): K=K-f(K)/(2+c*(P.n-1)/P.K0*(K/P.K0)**(P.n-2))
    for _ in range(3): K=K-f(K)/(2+c*(P.n-1)/P.K0*(K/P.K0)**(P.n-2))
    return K
def WQ(x,a): y=x+2*a; q=torch.sqrt(x*x+4*a*x); return -x*x/2+.5*y*q-2*a*a*torch.log((y+q)/(2*a))    # W' = 2 e(x)
NV=19
def split(z): z=z.reshape(NV,NP); return z[0:6],z[6:12],z[12],z[13],z[14],z[15],z[16],z[17],z[18]     # h, pi, tb, nb, tc, nc, N, eta, phi
def dens(z,P,gr=False):
    h,pi,tb,nb,tc,nc,N,eta,phi=split(z); hh=full(h); pp=full(pi*half); sq=torch.sqrt(torch.linalg.det(hh)); hi=torch.linalg.inv(hh)
    pij=pp/sq[:,None,None]; p=torch.einsum('xab,xab->x',hh,pij); pd=torch.einsum('xac,xcb->xab',hh,pij); T2=torch.einsum('xab,xba->x',pd,pd)-p*p/3
    grad=lambda f:torch.einsum('ixy,y->xi',D,f); dot=lambda a,b:torch.einsum('xab,xa,xb->x',hi,a,b)
    ut,uc=grad(tb),grad(tc); rb=nb*torch.sqrt(1+dot(ut,ut))/sq; rc=nc*torch.sqrt(1+dot(uc,uc))/sq
    if gr: return N*sq*(T2-p*p/6-ricci(hh)+2*P.Lam+rb+rc),p
    K=Kof(p,eta,P); G=-(2/3)*K*K-(P.n-1)*P.xi*P.K0**2*(K/P.K0)**P.n*eta**2
    de=grad(eta); df=grad(phi)+torch.tensor([P.g[0],P.g[1],0.]); dN=grad(N); xg=torch.sqrt(dot(df,df)+1e-12)
    return N*sq*(T2+G-ricci(hh)+2*P.Lam+2*dot(de,de)+4*dot(de,df)-2*WQ(xg,P.a0)+rb+torch.exp(-eta)*rc)-4*sq*dot(dN,de),p
def cons(z,P,gr=False,cg=True):
    """H, E_eta, E_phi, S-trace p, chi (without the constant q')"""
    if not z.requires_grad: z=z.requires_grad_(True)
    F,p=dens(z,P,gr); g=torch.autograd.grad(F.sum(),z,create_graph=cg)[0].reshape(NV,NP)
    h,pi=split(z)[:2]; q=lambda a:full(a)
    sq=torch.sqrt(torch.linalg.det(q(h))); hi=torch.linalg.inv(q(h)); hv=torch.stack([hi[:,a,b] for a,b in sym])
    pv=pi/sq-.5*p*hv*torch.tensor([1.,1,1,2,2,2])[:,None]                         # dp/dh_A
    chi=(pv*g[0:6+0]*0).sum(0)+(pv*g[6:12]).sum(0)-(h/sq*g[0:6]).sum(0)           # dp/dpi_A = h_A/sqrt h
    return g[16],g[17],g[18],p,chi
def jac(z,P,gr=False):
    z=z.detach().requires_grad_(True); C=torch.cat(cons(z,P,gr) if not gr else [c for c in cons(z,P,gr)])
    return torch.stack([torch.autograd.grad(c,z,retain_graph=True,allow_unused=True)[0] for c in C]),C.detach()
def background(P,amp=.08,T=.03,seed=0,eta0=None):
    r=np.random.default_rng(seed); w=lambda a:a*sum(r.normal()*torch.cos(i*X+j*Y+r.uniform(0,6.28)) for i,j in((1,0),(0,1),(1,1),(1,-1)))/2
    h=torch.stack([1+w(amp) for _ in range(3)]+[w(amp) for _ in range(3)]); sq=torch.sqrt(torch.linalg.det(full(h))); hi=torch.linalg.inv(full(h))
    eb=P.eb; p0=-2*P.K-1.5*P.n*P.xi*P.K0*(P.K/P.K0)**(P.n-1)*eb**2
    tt=full(torch.stack([w(T) for _ in range(6)])); tt=tt-hi*torch.einsum('xab,xab->x',full(h),tt)[:,None,None]/3
    pp=sq[:,None,None]*(p0*hi/3+tt); pi=torch.stack([pp[:,a,b]*(1 if a==b else 2) for a,b in sym])
    nb=sq*P.rb*(1+w(.4)); nc=sq*P.rc*(1+w(.4)); return torch.cat([h.ravel(),pi.ravel(),w(.05),nb,w(.05),nc,torch.ones(NP),eb+0*X,w(.02)])
def solve(z,P):
    """Newton (least squares) on N, eta, phi and a conformal factor so that H, E_eta, E_phi, chi - q' hold; p stays uniform"""
    z=z.clone(); cv=torch.cat([torch.arange(16*NP,19*NP)]); 
    def put(z,psi): 
        y=z.reshape(NV,NP).clone(); s=torch.exp(2*psi); y[0:6]*=s; y[6:12]*=torch.sqrt(s); return y.ravel()   # sqrt h ~ s^1.5, pi^ij = sqrt h p^ij, p^ij ~ 1/s
    qd=None
    for it in range(40):
        J,C=jac(z,P); Cc=C.reshape(5,NP); qd=P.qd
        R=torch.cat([Cc[0],Cc[1],Cc[2],Cc[4]-qd]); nr=R.abs().max()
        if nr<1e-10: break
        y=z.reshape(NV,NP); gp=torch.zeros(NV*NP,NP)
        for a in range(6): gp[a*NP:(a+1)*NP]=torch.diag(2*y[a]); gp[(6+a)*NP:(7+a)*NP]=torch.diag(y[6+a])
        rows=torch.cat([torch.arange(0,3*NP),torch.arange(4*NP,5*NP)]); M=torch.cat([J[rows][:,cv],J[rows]@gp],1)
        de=torch.linalg.lstsq(M,-R,rcond=1e-11,driver='gelsd').solution; st=min(1.,.15/float(de[:NP].abs().max()+de[3*NP:].abs().max()+1e-30))
        z=z.clone(); z[cv]+=st*de[:3*NP]; z=put(z,st*de[3*NP:])
    return z.detach(),float(nr)
def dirac(J,aux,keep):
    """constraints p_aux (for aux fields) and rows keep of J; returns singular values, scaled"""
    zz=J.reshape(-1,NV,NP); br=torch.zeros(J.shape[0],J.shape[0])
    for a,b in [(k,6+k) for k in range(6)]+[(12,13),(14,15)]: br+=zz[:,a]@zz[:,b].T-zz[:,b]@zz[:,a].T
    rows=torch.cat([torch.arange(k*NP,(k+1)*NP) for k in keep]); B=torch.cat([zz[rows][:,a] for a in aux],1); n=B.shape[1]
    M=torch.cat([torch.cat([torch.zeros(n,n),-B.T],1),torch.cat([B,br[rows][:,rows]],1)]); 
    for _ in range(20): s=torch.sqrt(M.abs().max(1).values+1e-300); s=torch.where(s<1e-140,torch.ones_like(s),s); M=M/s[:,None]/s[None,:]
    return torch.linalg.svdvals(M).numpy()
def count(sv,label,phase,first=6):
    r=(sv>1e-6*sv[0]).sum(); per=r/NP; m=(phase-first-round(per))/2; srt=np.sort(sv)/sv[0]
    print(f'  {label}: rank {r} = {per:.2f} per point; five smallest / largest {' '.join('%.1e'%q for q in srt[:5])}; modes per point {m:g} (2 of them dust)'); return m
if __name__=='__main__':
    MUT='MUTATE' in sys.argv; out=[]; ok=True
    for n,xi,sg in ((6,20.,1),(8,20.,1),(10,20.,1),(8,20.,3.)):
        P.n=n; P.xi=xi; P.K=1.; P.rb=.1; P.rc=.3*sg
        e=0.
        for _ in range(100): e=P.rc*np.exp(-e)/(2*xi)
        P.eb=e; G=-(2/3)-(n-1)*xi*e*e; P.Lam=-(G+P.rb+P.rc*np.exp(-e))/2; P.qd=float(-G-2*P.Lam+.5*(P.rb+P.rc*np.exp(-e)))
        z,nr=solve(background(P),P); h,pi,tb,nb,tc,nc,N,eta,phi=split(z); s=xi*eta**2
        J,C=jac(z,P); lim=4/(3*n*(n+1)); 
        print(f'n={n} xi={xi:g}: constraints solved to {nr:.0e}; N {float(N.min()):.3f} to {float(N.max()):.3f}; eta {float(eta.min()):.4f} to {float(eta.max()):.4f}; s/limit up to {float(s.max())/lim:.2f}')
        a=count(dirac(J,[16,17,18],[0,1,2] if MUT else [0,1,2,3,4]),'join, S '+('dropped (MUTATE)' if MUT else 'kept'),22); b=count(dirac(J,[16,17,18],[0,1,2]),'join, S dropped',22)
        out.append(a); ok&=b==5
    P.n=8; zg=background(P,amp=.02,T=0.); y=zg.reshape(NV,NP).clone(); y[12]=y[14]=0; zg=y.ravel()
    J,C=jac(zg,P,gr=True); J=J[torch.cat([torch.arange(0,NP),torch.arange(3*NP,5*NP)])]
    print('KNOWN general relativity:'); m=count(dirac(J,[16],[0,1,2]),'with p = q',18); ok&=m==4
    zz=J.reshape(-1,NV,NP)[:NP]; br=sum(zz[:,a]@zz[:,b].T-zz[:,b]@zz[:,a].T for a,b in [(k,6+k) for k in range(6)]+[(12,13),(14,15)])
    one=(zz[:,0].abs()@zz[:,6].abs().T).max(); q=float(br.abs().max()/one); print(f'  without a condition: largest {{H,H}} over its separate terms {q:.1e} (0 when the momentum constraint holds, up to lattice aliasing at amplitude 0.02)'); ok&=q<.02
    w='PASS' if all(v==4 for v in out) else 'FAIL'; print('KNOWN ANSWERS','MET' if ok else 'NOT MET'); print('T1(a)',w); sys.exit(1 if w=='FAIL' or not ok else 0)
