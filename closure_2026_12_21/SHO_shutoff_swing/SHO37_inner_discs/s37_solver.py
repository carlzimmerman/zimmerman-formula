"""SHO37 control: own solution of the non-linear Poisson equation on a cylindrical (R,z) grid, for every 30th galaxy, against SHO23's tables (log-polar grid)."""
import s37_core as S, numpy as np, os, sys, scipy.sparse as sp, scipy.sparse.linalg as sl
K=S.K; F=K.F; G=4.30091e-6
class Cyl:
    def __init__(s,h,zt,Rmax,nR=230,nz=130):
        """stretched faces: spacing h near the origin in R, a fifth of the layer height zt in z"""
        from scipy.optimize import brentq
        def faces(d,n): b=brentq(lambda b:d*np.sinh(b*n)/np.sinh(b)-Rmax,1e-6,1); return d*np.sinh(b*np.arange(n+1))/np.sinh(b)
        s.Rf,s.zf=faces(h,nR),faces(zt/5,nz); s.nR,s.nz=nR,nz; s.R=(s.Rf[1:]+s.Rf[:-1])/2; s.z=(s.zf[1:]+s.zf[:-1])/2; s.dRf=np.diff(s.Rf); s.dzf=np.diff(s.zf); s.dR=np.diff(np.append(s.R,2*s.Rf[-1]-s.R[-1])); s.dz=np.diff(np.append(s.z,2*s.zf[-1]-s.z[-1]))
        s.ring=np.pi*np.diff(s.Rf**2); s.I=np.arange(nR*nz).reshape(nR,nz)
    def solve(s,M,a0,Mt,mu,tol=1e-7):
        """M = mass per cell (upper half); outer boundary: far pull of the total mass"""
        nR,nz,I=s.nR,s.nz,s.I
        def farP(r):                                                     # integral of nu gN for a point mass, simple law
            if not a0: return -G*Mt/r
            q=np.sqrt(G*Mt/a0); u=r/q; return a0*q*(-.5/u-np.sqrt(.25+u*u)/u+np.arcsinh(2*u))
        bR=farP(np.hypot(s.Rf[-1]+0*s.z,s.z)); bz=farP(np.hypot(s.R,s.zf[-1])); b=4*np.pi*G*M; P=farP(np.hypot(s.R[:,None],s.z[None]+s.R[2])); hR=s.dR.copy(); hz=s.dz.copy(); hR[-1]=s.Rf[-1]-s.R[-1]; hz[-1]=s.zf[-1]-s.z[-1]
        for it in range(200):
            gR=np.vstack([np.diff(P,axis=0),(bR-P[-1])[None]])/hR[:,None]; gz=np.hstack([np.diff(P,axis=1),(bz-P[:,-1])[:,None]])/hz
            if a0:
                cR=np.vstack([gR[:1]/2,(gR[1:]+gR[:-1])/2]); cz=np.hstack([gz[:,:1]/2,(gz[:,1:]+gz[:,:-1])/2])
                zR=np.vstack([(cz[1:]+cz[:-1])/2,cz[-1:]]); Rz=np.hstack([(cR[:,1:]+cR[:,:-1])/2,cR[:,-1:]]); mR,mz=mu(np.sqrt(gR**2+zR**2)/a0),mu(np.sqrt(gz**2+Rz**2)/a0)
            else: mR=mz=np.ones_like(P)
            wR=mR*2*np.pi*s.Rf[1:,None]*s.dzf/hR[:,None]; wz=mz*s.ring[:,None]/hz; d=np.zeros_like(P); d-=wR; d[1:]-=wR[:-1]; d-=wz; d[:,1:]-=wz[:,:-1]; q=b.copy(); q[-1]-=wR[-1]*bR; q[:,-1]-=wz[:,-1]*bz
            A=sp.csc_matrix((np.concatenate([d.ravel(),wR[:-1].ravel(),wR[:-1].ravel(),wz[:,:-1].ravel(),wz[:,:-1].ravel()]),(np.concatenate([I.ravel(),I[:-1].ravel(),I[1:].ravel(),I[:,:-1].ravel(),I[:,1:].ravel()]),np.concatenate([I.ravel(),I[1:].ravel(),I[:-1].ravel(),I[:,1:].ravel(),I[:,:-1].ravel()]))))
            N=sl.spsolve(A,q.ravel()).reshape(nR,nz); e=np.abs(N-P).max()/np.ptp(N); P=P+(N-P)*(.7 if a0 else 1)
            if e<tol or (not a0 and it): break
        gp=np.diff(P[:,0])/np.diff(s.R); s.it=it; return lambda R:np.interp(R,s.Rf[1:-1],gp)
def dens(x,z,cy):
    """mass per cell of stars (0.5), gas and bulge (0.7), same mass model as SHO23 (gas rings from its table)"""
    R=x["R"]; zd=.196*x["Rd"]**.633; zg=.3; n=4; v=(np.arange(n)+.5)/n; q=(cy.Rf[:-1,None]+v*cy.dRf[:,None]); zz=(cy.zf[:-1,None]+v*cy.dzf[:,None]); wq=2*np.pi*q*cy.dRf[:,None]/n
    ps=x["sb"]>0; lr=R[ps]; lS=np.log(x["sb"][ps]*1e6); sd=np.where(q<=lr[-1],np.exp(np.interp(q,lr,lS)),np.exp(lS[-1]-(q-lr[-1])/x["Rd"]))*(q<lr[-1]+8*x["Rd"])
    fd=(np.exp(-cy.zf[:-1]/zd)-np.exp(-cy.zf[1:]/zd))/2; fg=(np.tanh(cy.zf[1:]/zg)-np.tanh(cy.zf[:-1]/zg))/2; w=z["sig"]; ed=np.concatenate([[0],np.sqrt(R[1:]*R[:-1])]); h=.5*x["h"]
    sg=w[np.searchsorted(ed,q,side="right")-1]*np.exp(-np.maximum(q-R[-1],0)/h)*(q<R[-1]+8*h)*1e6; Md=.5*(sd*wq).sum(1)[:,None]*fd; Mg=(sg*wq).sum(1)[:,None]*fg; Mb=0*Mg
    if x["b"].max()>0:
        m=np.maximum.accumulate(x["b"]*R/G); rr=np.concatenate([[0],R]); d=np.append(np.diff(np.concatenate([[0],m]))/(4/3*np.pi*np.diff(rr**3)),0); r=np.sqrt(q[:,None,:,None]**2+zz[None,:,None,:]**2)
        Mb=.7*(d[np.searchsorted(rr,r,side="right")-1]*wq[:,None,:,None]*(cy.dzf/n)[None,:,None,None]).sum((2,3))
    return Md+Mg+Mb
if __name__=="__main__":
    raw=S.load(); u=raw[::30][:5]; al=[]; fail=0; a=9e-11/S.ACC; mu=lambda x:x/(1+x); nu=lambda s:.5+np.sqrt(.25+1/s)
    cy=Cyl(.02,.1,2000.); M0=1e10; m=M0*(1+(cy.Rf[:,None]**2+cy.zf[None]**2)); pl=lambda r:r**3/(r*r+1)**1.5   # Plummer check, scale 1 kpc
    n=4; v=(np.arange(n)+.5)/n; q=cy.Rf[:-1,None]+v*cy.dRf[:,None]; zz=cy.zf[:-1,None]+v*cy.dzf[:,None]; rho=3*M0/4/np.pi*(1+q[:,None,:,None]**2+zz[None,:,None,:]**2)**-2.5; M=(rho*(2*np.pi*q*cy.dRf[:,None]/n)[:,None,:,None]*(cy.dzf/n)[None,:,None,None]).sum((2,3))
    g=cy.solve(M,a,M0,mu); r=np.array([.3,1,3,10,30]); gn=G*M0*pl(r)/r**2; e=abs(g(r)/(nu(gn/a)*gn)-1).max(); fail+=e>5e-3; print(f"Plummer sphere, largest error {e:.1e} (limit 5e-3) {'PASS' if e<=5e-3 else 'FAIL'}")
    for x in u:
        z=np.load(os.path.join(F.TD,x["name"]+".npz")); cy=Cyl(min(.02*x["Rd"]+.02,x["R"][0]/3),min(.3,.196*x["Rd"]**.633),200*x["R"][-1]); M=dens(x,z,cy); Mt=2*M.sum(); gN=cy.solve(M,0,Mt,None)(x["R"]); g=cy.solve(M,a,Mt,mu)(x["R"])
        ok=(gN>0)&(g>0)&x["keep"]; T=np.log10(g[ok]/(nu(gN[ok]/a)*gN[ok])); t=z["T"][2,2][ok]; d=T-t; al.append(d); i=x["R"][ok]<2*x["Rd"]
        print(f"{x['name']:12s} {ok.sum():3d} points, {cy.it} steps, mean T inside 2 lengths {t[i].mean() if i.any() else 0:+.4f}, difference: median {np.median(d):+.5f}, largest {abs(d).max():.4f} dex",flush=True)
    d=abs(np.concatenate(al)); ok=np.median(d)<.005 and np.percentile(d,95)<.02; fail+=not ok; print(f"all: median |difference| {np.median(d):.5f} (limit 0.005), 95th percentile {np.percentile(d,95):.4f} (limit 0.02) {'PASS' if ok else 'FAIL'}"); sys.exit(int(fail>0))
