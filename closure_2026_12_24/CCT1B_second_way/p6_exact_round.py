"""Round ripples (l=0) with nothing held and no weak-field step in the ripple equations.
Metric -N^2 dt^2 + A^2 (dr + beta dt)^2 + r^2 dOmega, time = the clock (this uses up every freedom of coordinates).
Unknowns: lapse (through g = alpha'), a = dA/A, shift B = A beta, push eta, place xi of the calm charge, place chi of the
ordinary matter (a gas whose own pressure holds it at rest in the whole pull).
Second variation of (action x 4G), background equations used by hand (see the forms T and V below).
V-form  L_V = Int { ca r^2 (N/A) g^2 + 8piG r^2 N F'' eta'^2/A + 16piG r^2 N P g eta - (N/A)(4r + 2 ca r^2 nu') g a
        + (N a^2/2)[4/A + 8 r nu'/A + 2 ca r^2 nu'^2/A + 16piG r^2 A (F'' E^2 - Z cs^2)] + 16piG r^2 N F'' E a eta'
        - 16piG r^2 A rho xi [w0 g + (N eta)'] - 16piG r^2 A N Z chi g + 16piG r^2 N A Z cs^2 (a d1 - d1^2/2) },
        Z = energy density + pressure of ordinary matter, d1 = -(r^2 A N Z chi)'/(r^2 A N Z), w0 = N(1+y) = const on the calm charge
T-form  L_T = Int { - lam r^2 (A/N)(a. - B'/A - 2B/(A r))^2 + 4 r B a./N + 8piG r^2 (A/N)[rho((A xi. + B)^2 - (1+y)B^2) + P E B^2
        + Z((A chi. + B)^2 - B^2)] - ca (r^2 nu'/A)' B^2/N }
Healthy (no growth, all energy positive) if and only if  inertia(L_V) = (+: all g, eta ; -: all a, xi, chi)
and L_T gives (+: all a., xi., chi. ; -: all B).  'depth' s multiplies a0/c^2 and G/c^2 together: s = 1 is the real halo."""
import numpy as np, scipy.linalg as sl
from scipy.integrate import cumulative_trapezoid
from halo import *
from modes import least_ca_nodes
from p3_least import least_lam
def cum(f,r): return cumulative_trapezoid(f,r,initial=0)
class Exact:
    def __init__(s,h,depth=1.0,n=200,nout=60,rfac=40.0,rmin=0.02,Gam=5/3):
        s.Gam=Gam
        s.h=h; ac=h.acc*depth; s.ac=ac
        # fine radial table for the background, fixed point from the slow-limit body; D(r) profile kept, rho_c follows
        rf=np.concatenate([np.geomspace(1e-5,h.re,30001),np.linspace(h.re,h.r1,3001)[1:],np.linspace(h.r1,h.r0,3001)[1:],np.geomspace(h.r0,rfac*h.r0,3001)[1:]])
        rb8=2*ac*h.rho_b(rf)/rf**2                     # 8 pi G eps_b, kept
        inside=rf<=h.re; 
        nu1=ac*(h.xb(rf)+h.D(rf)); nu1[inside]=ac*h.Ein(rf[inside]); nu1[rf>h.r0]=ac*(h.x0+h.r2D(h.re))/rf[rf>h.r0]**2
        E=h.E(rf).copy(); D=h.D(rf).copy(); y=np.zeros_like(rf); p8=np.zeros_like(rf); A=np.ones_like(rf); N=np.ones_like(rf)
        ie=np.searchsorted(rf,h.re)
        for it in range(60):
            y0=y.copy()
            y=-cum(-A*ac*E,rf); y=y-y[-1]; y=-(cum(A*ac*E,rf)-cum(A*ac*E,rf)[-1])
            Z8=rb8+p8; p8=cum((Z8*nu1)[::-1],-rf[::-1])[::-1]
            nu=cum(nu1,rf); nu=nu-nu[-1]-0.5*np.log(1/ (1-0)) ; N=np.exp(nu)
            FE=2*ac**2*Fint(E)                          # 8 pi G F
            PE=2*ac**2*D*E
            # flux: N r^2 D = Int N rho... ; inside r_e, D = D(E) with E = nu'(1+y)/(A ac)
            fl=N*rf**2*D                                # = Int 4piG rho_c N r^2 A dr / ac
            rho8=2*ac*np.gradient(fl,rf,edge_order=2)/(N*rf**2*A); rho8[rf>h.re]=0
            U=cum(rf**2*(rb8+rho8*(1+y)-FE),rf); A=1/np.sqrt(1-U/rf)
            nu1=((1-1/A**2)+rf**2*(FE-PE+p8))*A**2/(2*rf)
            En=np.where(inside,nu1*(1+y)/(A*ac),0.0)
            Dn=Dof(En); Dn=np.where(inside,Dn,0)
            flx=np.where(inside,N*rf**2*Dn,0); fe=flx[ie]
            Dn=np.where(inside,Dn,fe/(N*rf**2)); En=np.where(inside,En,Einv(Dn))
            ch=np.max(np.abs(En-E)); E,D=En,Dn
            if ch<1e-13: break
        s.it=(it,ch); s.r0=rf[np.where(E>0)[0][-1]]
        s.w0=(N*(1+y))[inside]; s.w0spread=np.ptp(s.w0)/1.0; s.w0=s.w0.mean()
        ipb=(rb8+p8)*nu1/(rb8*(1/rf+3/(rf+h.b)))      # dp/d eps, both derivatives analytic
        T=lambda f: (lambda x: np.interp(x,rf,f))
        s.F=dict(N=T(N),A=T(A),nu1=T(nu1),y=T(y),E=T(E),D=T(D),rho8=lambda x: np.where(x<h.re,np.interp(x,rf[:ie],rho8[:ie]),0),Z8=T(rb8+p8),cs2=T(ipb),p8=T(p8),lnA1=T(np.gradient(np.log(A),rf)))
        r=h.grid(n,rmin=rmin); r=r[1:].copy(); r=np.concatenate([[0],r]); k0=len(r)-1
        r[k0]=max(s.r0,r[k0-1]*1.0000001) if depth>30 else r[k0]
        r=np.concatenate([r,np.geomspace(r[k0],rfac*h.r0,nout+1)[1:]]); s.r=r; s.k0=k0
    def forms(s,ca,lam):
        r=s.r; n=len(r)-1; k0=s.k0; m=0.5*(r[1:]+r[:-1]); d=np.diff(r); f={k:v(m) for k,v in s.F.items()}; ac=s.ac
        N,A,nu1,y,E,D,rho,Z,cs=[f[k] for k in ('N','A','nu1','y','E','D','rho8','Z8','cs2')]
        Dp=np.where(E>0.08,1/(1+E)**2,0)+EPS; Dp[k0:]=1.0
        Nn=s.F['N'](r); W=r**2*s.F['A'](r)*Nn*s.F['Z8'](r); Wm=m**2*A*N*Z
        ph=ac*s.h.r0; cells=np.arange(n)
        # variables scaled: g=(ph/m) g^, a=ph a^, eta=ph eta^, xi=m xi^, chi=r chi^, B = r B^
        ng=n; na=n; ne=k0; cal=np.where(rho>0)[0]; nx=len(cal); nc=n-1   # chi at nodes 1..n-1 ; eta nodes 0..k0-1
        off=np.cumsum([0,ng,ne,na,nx,nc]); M=np.zeros((off[-1],)*2)
        def add(i,j,v):
            np.add.at(M,(i,j),v/2); np.add.at(M,(j,i),v/2)
        gi=cells; ai=off[2]+cells; sg=ph/m; sa=ph
        add(gi,gi,ca*m**2*N/A*sg*sg*d)
        add(gi,ai,-(N/A)*(4*m+2*ca*m**2*nu1)*sg*sa*d)
        add(ai,ai,0.5*N*(4/A+8*m*nu1/A+2*ca*m**2*nu1**2/A+m**2*A*(4*ac**2*Dp*E**2*(E>0)-2*Z*cs))*sa*sa*d)
        ce=np.arange(k0); 
        for q,sgn in ((0,-1.0),(1,1.0)):
            nd=ce+q; ok=nd<k0; c_=ce[ok]; ei=off[1]+nd[ok]
            add(gi[c_],ei,(4*ac*m**2*N*D*sg*0.5*ph*d)[c_])
            add(ai[c_],ei,(4*ac*m**2*N*Dp*E*sa)[c_]*sgn*ph)
            for q2,sg2 in ((0,-1.0),(1,1.0)):
                nd2=ce+q2; ok2=(nd<k0)&(nd2<k0); cc=ce[ok2]
                np.add.at(M,(off[1]+nd[ok2],off[1]+nd2[ok2]),(2*m**2*N*Dp/A/d)[cc]*sgn*sg2*ph*ph)
            # xi (N eta)'
            pos=-np.ones(n,int); pos[cal]=np.arange(nx); okx=ok&(pos[ce]>=0); cx=ce[okx]
            add(off[3]+pos[cx],off[1]+nd[okx],-(2*m**2*A*rho*m)[cx]*sgn*Nn[nd[okx]]*ph)
        add(off[3]+np.arange(nx),gi[cal],-(2*m**2*A*rho*m*s.w0*sg*d)[cal])
        for q,sgn in ((0,-1.0),(1,1.0)):
            nd=cells+q; ok=(nd>0)&(nd<n); c_=cells[ok]; xi=off[4]+nd[ok]-1; rn=r[nd[ok]]
            add(xi,gi[c_],-(2*Wm*sg*0.5*d)[c_]*rn)
            d1=-W[nd[ok]]*sgn/(Wm[c_]*d[c_])*rn          # d1 = -(W chi)'/W
            add(xi,ai[c_],(2*Wm*cs*sa*d)[c_]*d1)
            for q2,sg2 in ((0,-1.0),(1,1.0)):
                nd2=cells+q2; o2=(nd>0)&(nd<n)&(nd2>0)&(nd2<n); cc=cells[o2]
                da=-W[nd[o2]]*sgn/(Wm[cc]*d[cc])*r[nd[o2]]; db=-W[nd2[o2]]*sg2/(Wm[cc]*d[cc])*r[nd2[o2]]
                np.add.at(M,(off[4]+nd[o2]-1,off[4]+nd2[o2]-1),-(Wm*cs*d)[cc]*da*db)
        if s.Gam:      # each shell keeps its heat, index Gam: adds -(1/2)(Gam p - Z cs^2) J^2, J = chi' + 2 chi/r + chi A'/A + a
            wj=-(m**2*N*A*(s.Gam*f['p8']-Z*cs)*d)
            np.add.at(M,(ai,ai),wj*sa*sa); lA=f['lnA1']
            for q,sgn in ((0,-1.0),(1,1.0)):
                nd=cells+q; ok=(nd>0)&(nd<n); c_=cells[ok]; ja=(sgn/d+1/m+0.5*lA)[c_]*r[nd[ok]]
                add(off[4]+nd[ok]-1,ai[c_],2*(wj*sa)[c_]*ja)
                for q2,sg2 in ((0,-1.0),(1,1.0)):
                    nd2=cells+q2; o2=(nd>0)&(nd<n)&(nd2>0)&(nd2<n); cc=cells[o2]
                    np.add.at(M,(off[4]+nd[o2]-1,off[4]+nd2[o2]-1),wj[cc]*(sgn/d+1/m+0.5*lA)[cc]*r[nd[o2]]*(sg2/d+1/m+0.5*lA)[cc]*r[nd2[o2]])
        LV=M; s.oV=off
        # T-form: a. = (b' + 2 b/r)/A with b on nodes, so that a. = div B can be met exactly.  4 r B a./N is integrated by parts:
        #   B b [6/(NA) + 2 r (NA)'/(NA)^2] + (2r/(NA)) (B b' - B' b)
        # order B (nodes 1..n), b (nodes 1..n), xi (calm cells), chi (nodes 1..n-1)
        nb=n; o=np.cumsum([0,nb,nb,nx,nc]); M=np.zeros((o[-1],)*2)
        def add(i,j,v):
            np.add.at(M,(i,j),v/2); np.add.at(M,(j,i),v/2)
        lapl=s.F['nu1'](r)*r**2/s.F['A'](r); lapl=np.diff(lapl)/d
        S1=m**2*A/N*(2*ac**2*D*E-rho*y)-ca*lapl/N
        Q1=m**2*A/N*(Z+rho*(1+y)-2*ac**2*D*E)+ca*lapl/N+6/(N*A)
        for q,sgn in ((0,-1.0),(1,1.0)):
            nd=cells+q
            okx=(nd>0)&(pos[cells]>=0); cx=cells[okx]
            add(nd[okx]-1,o[2]+pos[cx],(m**2*A/N*rho*2*A*m*0.5*d)[cx]*r[nd[okx]])
            for q2,sg2 in ((0,-1.0),(1,1.0)):
                nd2=cells+q2; o2=(nd>0)&(nd2>0); cc=cells[o2]; i,j=nd[o2]-1,nd2[o2]-1; ra,rb_=r[nd[o2]],r[nd2[o2]]
                da=(sgn/d+1/m)[cc]/A[cc]*ra; db=(sg2/d+1/m)[cc]/A[cc]*rb_
                th=-(lam*m**2*A/N*d)[cc]*da*db
                np.add.at(M,(i,j),th); np.add.at(M,(o[1]+i,o[1]+j),th); np.add.at(M,(i,o[1]+j),-th); np.add.at(M,(o[1]+i,j),-th)
                ms=np.where(q==q2,1/3,1/6)
                np.add.at(M,(i,j),(S1*d)[cc]*ms*ra*rb_)
                w=0.5*((Q1*d)[cc]*ms+(2*m/(N*A))[cc]*0.5*(sg2-sgn))*ra*rb_       # B_i b_j
                np.add.at(M,(i,o[1]+j),w); np.add.at(M,(o[1]+j,i),w)
                o3=(nd>0)&(nd2>0)&(nd2<n); cc=cells[o3]; i,j=nd[o3]-1,nd2[o3]-1; ra,rb_=r[nd[o3]],r[nd2[o3]]
                v=0.5*(m**2*A/N*Z*2*A*d)[cc]*ms*ra*rb_
                np.add.at(M,(i,o[3]+j),v); np.add.at(M,(o[3]+j,i),v)
                o4=o3&(nd<n); cc=cells[o4]; i,j=nd[o4]-1,nd2[o4]-1; ra,rb_=r[nd[o4]],r[nd2[o4]]
                np.add.at(M,(o[3]+i,o[3]+j),(m**2*A/N*Z*A*A*d)[cc]*ms*ra*rb_)
        xi=o[2]+np.arange(nx); add(xi,xi,(m**2*A/N*rho*A*A*m*m*d)[cal])
        s.oT=o
        return LV,M
def inertia(M):
    D=1/np.sqrt(np.maximum(np.abs(np.diag(M)),1e-300)); 
    dg=np.abs(M).max(1); D=1/np.sqrt(dg); S=D[:,None]*M*D[None,:]
    lu,dd,perm=sl.ldl(S); ev=[]; i=0; n=len(dd)
    while i<n:
        if i+1<n and abs(dd[i+1,i])>0: e=np.linalg.eigvalsh(dd[i:i+2,i:i+2]); ev+=list(e); i+=2
        else: ev.append(dd[i,i]); i+=1
    ev=np.array(ev); return int((ev>0).sum()),int((ev<0).sum())
def healthy(X,ca,lam,parts='VT'):
    """number of bad directions: (lapse+push block not positive, energy V negative, shift block not negative, motion T negative)"""
    LV,LT=X.forms(ca,lam); o=X.oV; t=X.oT; bad=[0,0,0,0]
    if 'V' in parts:
        k=o[2]; q=inertia(LV[:k,:k]); p=inertia(LV); bad[0]=q[1]; bad[1]=p[0]-q[0]
    if 'T' in parts:
        k=t[1]; q=inertia(LT[:k,:k]); p=inertia(LT); bad[2]=q[0]; bad[3]=p[1]-q[1]
    return tuple(bad)
def bisect(f,lo,hi,it=16):
    assert f(hi) and not f(lo), 'bracket'
    for _ in range(it):
        mid=np.sqrt(lo*hi)
        if f(mid): hi=mid
        else: lo=mid
    return np.sqrt(lo*hi)
if __name__=='__main__':
    print("bad directions listed as (lapse+push block, energy V, shift block, motion T); healthy = (0,0,0,0)")
    for foot,a0 in FOOT.items():
        h=Halo(a0); c0=least_ca_nodes(h,0,800)[0][0]; l0=least_lam(h,0,400)[0]
        print(f"\n=== {foot} ===   leading order (p3): least c_a {c0:.4e}, least lam {l0:.4e}")
        for depth,n,nout in ((1.,120,40),(1.,240,80),(1.,480,100),(100.,240,80),(1000.,240,80)):
            X=Exact(h,depth,n=n,nout=nout); s2=depth**2
            a=bisect(lambda ca: healthy(X,ca,1e-3,'V')[:2]==(0,0),1e-1*c0*s2,1e1*c0*s2)
            b=bisect(lambda lam: healthy(X,1e-9*s2 if depth==1 else 1e-9,lam,'T')[2:]==(0,0),1e-1*l0*s2,1e1*l0*s2)
            print(f"   depth x{depth:5.0f}  cells {len(X.r)-1:4d}  N(1+y) spread {X.w0spread:.1e}:  least c_a/depth^2 {a/s2:.4e}   least lam/depth^2 {b/s2:.4e}"
                  f"   bad at c_a=1e-9 d^2: {healthy(X,1e-9*s2,1e-3)}  c_a=0.98 least: {healthy(X,0.98*a,1e-3)}  c_a=least/3: {healthy(X,a/3,1e-3)}")
        X=Exact(h,1.,n=240,nout=80)
        for ca,lam in ((1e-9,1e-3),(1e-12,1e-3),(1e-6,1e-3),(1e-3,1e-3),(0.1,1e-3),(1.9,1e-3),(2.1,1e-3),(1e-9,1e-1),(1e-9,1e-10),(1e-9,1e-13),(1e-9,1e-14),(1e-9,1e-16),(1e-6,1e-16),(1e-3,1e-16)):
            print(f"      real halo c_a={ca:7.1e} lam={lam:7.1e}: bad {healthy(X,ca,lam)}")
        X=Exact(h,1.,n=240,nout=80,Gam=None); print("      ordinary matter as a gas with p = p(density) only:",healthy(X,1e-9,1e-3),"(its own weakness, see REPORT)")
