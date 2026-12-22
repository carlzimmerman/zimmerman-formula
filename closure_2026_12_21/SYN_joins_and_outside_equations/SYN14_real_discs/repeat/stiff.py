"""Bowl stiffness of an exponential disc, Newton and law (linearised about the disc's own field), on an (R,z) mesh.
Units G = M = R_d = 1; a0 = 1/y0. K_ij = - int dm T_i a[T_j] for hat-function height profiles T_j(R)."""
import numpy as np, scipy.sparse as sp, sys, os
from scipy.sparse.linalg import splu
HZ=0.141                                       # sech^2(z/2h) thickness, 0.15 R_e
NODE=np.array([0,.15,.35,.6,.9,1.2,1.6,2.,2.4,2.8,3.3,3.8,4.5,5.5,7,9.])
def faces(d0,x1,g,xm):
    f=list(np.arange(0,x1+d0/2,d0)); d=d0
    while f[-1]<xm: d*=g; f.append(f[-1]+d)
    return np.array(f)
class Mesh:
    def __init__(s,dR=.08,dz=.03,g=1.12,xm=400.):
        s.Rf=faces(dR,6,g,xm); s.zf=faces(dz,.6,g,xm); s.R=(s.Rf[1:]+s.Rf[:-1])/2; s.z=(s.zf[1:]+s.zf[:-1])/2
        s.n,s.m=len(s.R),len(s.z); s.dA=np.pi*np.diff(s.Rf**2); s.dz=np.diff(s.zf)
        s.aR=2*np.pi*s.Rf[:,None]*s.dz[None]; s.aZ=s.dA[:,None]*np.ones(s.m+1)[None]
        s.hR=np.empty(s.n+1); s.hR[1:-1]=np.diff(s.R); s.hR[0]=1; s.hR[-1]=s.Rf[-1]-s.R[-1]
        s.hZ=np.empty(s.m+1); s.hZ[1:-1]=np.diff(s.z); s.hZ[0]=s.z[0]; s.hZ[-1]=s.zf[-1]-s.z[-1]
        s.fac={}
    def op(s,odd,neu):
        """matrix of volume-integrated Laplacian; odd: value 0 on z=0; neu: no flux through the outer edge"""
        if (odd,neu) in s.fac: return s.fac[odd,neu]
        cR=s.aR/s.hR[:,None]; cZ=s.aZ/s.hZ[None]; cR[0]=0
        if not odd: cZ[:,0]=0
        if neu: cR[-1]=0; cZ[:,-1]=0
        I=np.arange(s.n*s.m).reshape(s.n,s.m); D=-(cR[1:]+cR[:-1]+cZ[:,1:]+cZ[:,:-1]).ravel()
        if neu and not odd: D[-1]*=1+1e-3      # pins the free constant at the far corner
        r=[I.ravel(),I[1:].ravel(),I[:-1].ravel(),I[:,1:].ravel(),I[:,:-1].ravel()]
        c=[I.ravel(),I[:-1].ravel(),I[1:].ravel(),I[:,:-1].ravel(),I[:,1:].ravel()]
        v=[D,cR[1:-1].ravel(),cR[1:-1].ravel(),cZ[:,1:-1].ravel(),cZ[:,1:-1].ravel()]
        f=splu(sp.csc_matrix((np.concatenate(v),(np.concatenate(r),np.concatenate(c)))))
        s.fac[odd,neu]=f; return f
    def grad(s,p,odd,bR=0,bZ=0):
        """grad p on R faces and z faces; bR,bZ the outer edge values"""
        gR=np.zeros((s.n+1,s.m)); gZ=np.zeros((s.n,s.m+1))
        gR[1:-1]=np.diff(p,axis=0)/s.hR[1:-1,None]; gR[-1]=(bR-p[-1])/s.hR[-1]
        gZ[:,1:-1]=np.diff(p,axis=1)/s.hZ[None,1:-1]; gZ[:,-1]=(bZ-p[:,-1])/s.hZ[-1]
        if odd: gZ[:,0]=p[:,0]/s.hZ[0]
        return gR,gZ
    def cross(s,gR,gZ,odd):
        zc=(gZ[:,1:]+gZ[:,:-1])/2; rc=(gR[1:]+gR[:-1])/2
        gZr=np.zeros_like(gR); gZr[1:-1]=(zc[1:]+zc[:-1])/2; gZr[0]=zc[0]; gZr[-1]=zc[-1]
        gRz=np.zeros_like(gZ); gRz[:,1:-1]=(rc[:,1:]+rc[:,:-1])/2; gRz[:,-1]=rc[:,-1]
        if not odd: gRz[:,0]=rc[:,0]
        return gZr,gRz
    def div(s,FR,FZ): a=s.aR*FR; b=s.aZ*FZ; return a[1:]-a[:-1]+b[:,1:]-b[:,:-1]
def solve(M,y0):
    a0=1/y0; ex=np.exp(-M.Rf)*(1+M.Rf); mring=-np.diff(ex); mring/=mring.sum()       # ring masses, exact
    th=np.tanh(M.zf/2/HZ); rz=np.diff(th)/2/M.dz                                     # half-space share 1/2, per length
    drz=-np.diff(1/np.cosh(M.zf/2/HZ)**2)/4/HZ/M.dz                                  # - d(profile)/dz, cell mean
    rho=mring[:,None]/M.dA[:,None]*rz[None]
    bR=-1/np.sqrt(M.Rf[-1]**2+M.z**2); bZ=-1/np.sqrt(M.R**2+M.zf[-1]**2)
    vol=M.dA[:,None]*M.dz[None]; b=4*np.pi*rho*vol; b[-1]-=M.aR[-1]/M.hR[-1]*bR; b[:,-1]-=M.aZ[:,-1]/M.hZ[-1]*bZ
    p0=M.op(False,False).solve(b.ravel()).reshape(M.n,M.m); gR,gZ=M.grad(p0,False,bR,bZ)      # g here = +grad phi
    zR,rZ=M.cross(gR,gZ,False)
    def coef(a,b):
        g=np.sqrt(a*a+b*b)+1e-30; y=np.maximum(g/a0,1e-9); q=np.sqrt(.25+1/y); return q-.5,-1/(2*y*q),a/g,b/g
    wr,dr,nr,tr=coef(gR,zR); wz,dz,nz,tz=coef(gZ,rZ); FR,FZ=wr*gR,wz*gZ
    def psi(FR,FZ,odd):
        A,B=FR.copy(),FZ.copy(); A[-1]=0; B[:,-1]=0           # total flux of grad psi - F through the edge is zero
        q=M.op(odd,True).solve(M.div(A,B).ravel()).reshape(M.n,M.m); return M.grad(q,odd,q[-1],q[:,-1])
    PR,PZ=psi(FR,FZ,False)
    T=np.array([np.interp(M.R,NODE,e) for e in np.eye(len(NODE))]); out=[]
    for part in (0,1):
        out.append(np.zeros((len(NODE),)*2))
    for j,t in enumerate(T):
        db=4*np.pi*(t*mring/M.dA)[:,None]*drz[None]*vol       # delta rho = - zeta d rho/dz
        d=M.op(True,False).solve(db.ravel()).reshape(M.n,M.m); eR,eZ=M.grad(d,True); xZ,xR=M.cross(eR,eZ,True)
        LR=wr*eR+dr*nr*(nr*eR+tr*xZ); LZ=wz*eZ+dz*nz*(nz*eZ+tz*xR); QR,QZ=psi(LR,LZ,True)
        for part,(A0,A1) in enumerate(((gZ,eZ),(PZ,QZ))):
            f=(A1[:,1:]+A1[:,:-1])/2+t[:,None]*np.diff(A0,axis=1)/M.dz    # + grad = minus the pull
            out[part][:,j]=T@(mring*2*(f*rz*M.dz).sum(1))
    return out[0],out[1],(gR,gZ,PR,PZ)
def massmat(nu2,n=4000):
    """int dm T_i nu2(R) T_j and int dm T_i, dm = exponential disc"""
    r=(np.arange(n)+.5)*14/n; w=r*np.exp(-r); w/=w.sum(); T=np.array([np.interp(r,NODE,e) for e in np.eye(len(NODE))])
    return (T*w*nu2(r))@T.T,T@w
def project(p,L=3*0.941,nx=241,nl=1500):
    """row vector: node heights -> w1 (all in R_d). z = a + b x + K|x|^.5, least squares with weight light^p"""
    x=(np.arange(nx)+.5)/nx*L; l=np.sinh((np.arange(nl)+.5)/nl*np.arcsinh(15/.02))*.02; dl=np.gradient(l)
    r=np.sqrt(x[:,None]**2+l**2); s=np.exp(-r)*dl; I=s.sum(1); B=np.array([(np.interp(r,NODE,e)*s).sum(1)/I for e in np.eye(len(NODE))]).T
    A=np.stack([np.ones(nx),np.sqrt(x)],1); w=I**p; C=np.linalg.solve((A.T*w)@A,(A.T*w))[1]      # even in x: b drops out
    return (C@B)*.5*L**-.5/3.75,(C@np.sqrt(x))*.5*L**-.5/3.75, I,w,x,l,s,r,C
if __name__=="__main__":
    out=os.environ["SYN14R_OUT"]
    for p in (.5,1,2):
        P,one,I,w,x,l,s,r,C=project(p); zz=(np.sqrt(r)*s).sum(1)/I; print("projection of z = R^.5, light^%.1f weights: K_seen/K %.4f; nodes give %.4f"%(p,C@zz,P@np.sqrt(NODE)/one))
    for args in (dict(),dict(dR=.05,dz=.02,g=1.08)):
        M=Mesh(**args); KN,KL,_=solve(M,1.); print("mesh",M.n,M.m)
        for n,K in (("Newton",KN),("law",KL)):
            print(n,"symmetry %.3f  translation %.4f"%(np.abs(K-K.T).max()/np.abs(K).max(),np.abs(K.sum(1)).max()/np.abs(K).max()),"energy of R^.5: %.4f"%(np.sqrt(NODE)@K@np.sqrt(NODE)))
    ly=np.linspace(-2.2,2.2,23); M=Mesh(); Z=[solve(M,10**q)[:2] for q in ly]
    np.savez(out+"/stiff.npz",ly=ly,KN=[z[0] for z in Z],KL=[z[1] for z in Z]); v=np.sqrt(NODE)
    print("lg y0, law/Newton stiffness for R^.5:",[(round(q,1),round(v@b@v/(v@a@v),2)) for q,(a,b) in zip(ly,Z)])
