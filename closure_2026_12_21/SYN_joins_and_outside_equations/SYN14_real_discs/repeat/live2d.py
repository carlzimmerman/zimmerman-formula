"""The same linear response without the round-disc shortcut: flat, thick disc on an (R,z) mesh. Units G = M_b = R_d = 1.
rho = f(Phi), f from the round state. (1) Phi0 with the flat disc in, by Newton steps; (2) lap U - 4 pi f'(Phi0) U = 4 pi drho_disc,
U odd in z, U -> a_sys z at the edge. Pull on a ring = - (vertical mean of dU/dz); whole-disc balance: its mass mean must be dA."""
import time; from scipy.ndimage import gaussian_filter1d; from live import *; from stiff import Mesh,HZ; import scipy.sparse as sp; from scipy.sparse.linalg import splu
MS=Mesh(**eval(os.environ.get("SYN14R_MESH","dict(dR=.1,dz=.035,g=1.17,xm=2500.)")))
def lap(M,odd):
    cR=M.aR/M.hR[:,None]; cZ=M.aZ/M.hZ[None]; cR[0]=0
    if not odd: cZ[:,0]=0
    n=M.n*M.m; D=-(cR[1:]+cR[:-1]+cZ[:,1:]+cZ[:,:-1]).ravel(); u=cZ[:,1:].copy(); u[:,-1]=0; u=u.ravel()[:-1]; v=cR[1:-1].ravel()
    return sp.diags([D,u,u,v,v],[0,1,-1,M.m,-M.m],format="csc"),cR[-1],cZ[:,-1]
LE,LO=lap(MS,False),lap(MS,True); M=MS; VOL=M.dA[:,None]*M.dz[None]; RR=np.hypot(M.R[:,None],M.z[None])
_e=np.exp(-M.Rf)*(1+M.Rf); MR=-np.diff(_e); MR/=MR.sum(); _th=np.tanh(M.zf/2/HZ); RZ=np.diff(_th)/2/M.dz; DRZ=-np.diff(1/np.cosh(np.minimum(M.zf/2/HZ,300))**2)/4/HZ/M.dz
RHO=MR[:,None]/M.dA[:,None]*RZ[None]; TN=np.array([np.interp(M.R,NODE,e) for e in np.eye(len(NODE))]); EDR=-1/np.hypot(M.Rf[-1],M.z); EDZ=-1/np.hypot(M.R,M.zf[-1])
def bc(L,vR,vZ): b=np.zeros((M.n,M.m)); b[-1]-=L[1]*vR; b[:,-1]-=L[2]*vZ; return b
def dz_cell(p,edge,odd):
    g=np.zeros((M.n,M.m+1)); g[:,1:-1]=np.diff(p,axis=1)/M.hZ[None,1:-1]; g[:,-1]=(edge-p[:,-1])/M.hZ[-1]
    if odd: g[:,0]=p[:,0]/M.hZ[0]
    return g
def full(i,g,width=.1,dbg=False):
    H=Halo(i,g,width); r=H.y; mh=H.Mh/Mbar[i]; Mt=mh[-1]; md=H.md/Mbar[i]; dt=H.dt; f=(mh+md)/r                     # r dPhi/dr
    ph=-(1+Mt)/r[-1]-np.concatenate([np.cumsum((.5*(f[1:]+f[:-1])*dt)[::-1])[::-1],[0]])
    rh=np.gradient(mh,dt)/(4*np.pi*r**3); lr=np.log(np.maximum(rh,1e-300)); qf=H.q*(mh+md)/(4*np.pi*r**2)/((mh+md)/r**2)/1.   # r^2Q = 4 pi r^2 f'  ->  f'
    fp=H.q/(4*np.pi*r**2); t=H.t-np.log(Rd[i])
    def F(p): x=np.interp(p,ph,t); return np.exp(np.interp(x,t,lr)),np.interp(x,t,fp)
    pd=splu(LE[0]).solve((4*np.pi*RHO*VOL+bc(LE,EDR,EDZ)).ravel()).reshape(M.n,M.m) if not hasattr(full,"pd") else full.pd; full.pd=pd
    # the flat disc must not move the halo's shell-averaged density off the given one: rho = f(Phi) c, c found by iteration
    e=bc(LE,Mt*EDR,Mt*EDZ); SE=full.SE=getattr(full,"SE",None) or splu(LE[0]); lR=np.log(RR); c=np.ones(NT); k=0
    qr=np.interp(lR,t,rh); p=pr=SE.solve((4*np.pi*qr*VOL+e).ravel()).reshape(RR.shape)      # pr: the given round halo
    bins=np.arange(np.log(.12),t[-1],.12); ib=np.digitize(lR,bins); nb=len(bins)+1; bv=np.bincount(ib.ravel(),(qr*VOL).ravel(),nb); bx=np.bincount(ib.ravel(),(lR*qr*VOL).ravel(),nb)/np.maximum(bv,1e-300); use=bv>1e-14
    vb=np.bincount(ib.ravel(),VOL.ravel(),nb); vx=np.bincount(ib.ravel(),(lR*VOL).ravel(),nb)/np.maximum(vb,1e-300); vu=vb>0
    def F(pt): x=np.interp(pt,ph,t); y=np.exp(np.interp(x,t,lr)); cc=np.interp(x,t,c); return y*cc,(np.interp(x,t,fp)*cc+y*np.interp(x,t,dc))
    dc=np.zeros(NT); edge=1/(1+(H.r/(.7*R200[i]))**8)          # no correction where the halo ends
    for k in range(60):
        q=F(p+pd)[0]; av=np.bincount(ib.ravel(),(q*VOL).ravel(),nb)[use]/bv[use]; c1=c*np.exp(-np.interp(t,bx[use],np.clip(np.log(np.maximum(av,1e-9)),-.3,.3)))
        c=np.exp(gaussian_filter1d(np.clip(np.log(c1),-1,1),.12/dt,mode="nearest")*edge); dc=np.gradient(c,dt)/((mh+md)/r)
        pn=SE.solve((4*np.pi*F(p+pd)[0]*VOL+e).ravel()).reshape(p.shape); dp=pn-pr; dp-=np.interp(lR,vx[vu],(np.bincount(ib.ravel(),(dp*VOL).ravel(),nb)/np.maximum(vb,1e-300))[vu]); pn=pr+dp   # shell mean stays the given one
        d=np.abs(pn-p).max()/np.abs(p).max(); p=pn
        if d<1e-6: break
    P0=p+pd; mm=2*(F(P0)[0]*VOL).sum()
    if dbg: r5=RR<5; print("halo mass on mesh / round: all %.4f, within 5 R_d %.4f; round state put on the mesh: all %.4f within 5 %.4f"%(mm/Mt,2*(F(P0)[0]*VOL)[r5].sum()/np.interp(5,r,mh),2*(np.interp(np.log(RR),t,rh)*VOL).sum()/Mt,2*(np.interp(np.log(RR),t,rh)*VOL)[r5].sum()/np.interp(5,r,mh)),"steps",k,"c",c.min().round(3),c.max().round(3))
    dq=F(P0)[1]; S=splu(LO[0]-sp.diags((4*np.pi*dq*VOL).ravel(),format="csc")); fb=1/(1+Mt)
    vm=lambda G,zeta=None,G0=None:((( G[:,1:]+G[:,:-1])/2+(0 if zeta is None else zeta[:,None]*np.diff(G0,axis=1)/M.dz))*RZ*M.dz).sum(1)*2
    U=S.solve(bc(LO,fb*M.z,fb*M.zf[-1]).ravel()).reshape(p.shape); w=vm(dz_cell(U,fb*M.zf[-1],True))
    G0=dz_cell(P0,(1+Mt)*EDZ,False); GH=dz_cell(p,Mt*EDZ,False); K=np.zeros((len(NODE),)*2)
    for j,z in enumerate(TN):
        u=S.solve((4*np.pi*(z*MR/M.dA)[:,None]*DRZ[None]*VOL).ravel()).reshape(p.shape); K[:,j]=(TN*MR)@vm(dz_cell(u,0.,True),z,G0)
    nu=vm(0*G0,np.ones(M.n),GH); return w,fb,(w*MR).sum(),K,(TN*MR*nu)@TN.T,TN@(MR*(1-w)),k,np.abs(K.sum(1)).max()/np.abs(K).max()
def bend2(i,g,foots,Q,P):
    w,fb,bal,K,N,S,k,tr=full(i,g); m1=TN@MR; n=len(NODE); o=[]; gg=GM*Mbar[i]/Rd[i]**2
    K=(K+K.T)/2-0*K; K-=np.diag(K.sum(1))
    for ft in foots:
        KA=disc_K(i,ft,Q)/gg; KNw=Q["KN"][0]; KNw=KNw-np.diag(KNw.sum(1)); KL=KA-KNw
        X=np.zeros((n+1,n+1)); X[:n,:n]=K+KL; X[:n,n]=m1; X[n,:n]=m1
        o+=[P@np.linalg.solve(X,np.append(S,0))[:n]/gg, P@np.linalg.solve(KA+N,S)/gg]
    return o+[(bal-fb)/(1-fb),tr,k]
if __name__=="__main__":
    Q=dict(np.load(os.environ["SYN14R_OUT"]+"/stiff.npz")); P=project(1.)[0]
    if sys.argv[1]=="all":                                  # all PART NPARTS: every disc, both slopes, both footings
        pt,npt=int(sys.argv[2]),int(sys.argv[3]); ix=np.arange(len(own))[pt::npt]; t0=time.time()
        b={"g%g"%g:np.array([bend2(i,g,["canonical","alt"],Q,P) for i in ix]) for g in (.5,1.)}
        np.savez(os.environ["SYN14R_OUT"]+"/flat_%d.npz"%pt,ix=ix,**b); print("done %.0f s"%(time.time()-t0)); sys.exit()
    step=int(sys.argv[1]); ix=np.arange(0,len(own),step); print("mesh",M.n,M.m)
    for g in (.5,1.):
        t0=time.time(); a=np.array([bends(i,g,"canonical",Q,P) for i in ix]); b=np.array([bend2(i,g,["canonical"],Q,P) for i in ix]); pc=lambda a:"%.4g / %.4g / %.4g"%tuple(np.percentile(a,[16,50,84])); mm=lambda a:"min %.5f max %.5f"%(a.min(),a.max())
        print("slope",g,"discs",len(ix),"%.1f s each"%((time.time()-t0)/len(ix))); print("  balance with flat rings",pc(b[:,2]),mm(b[:,2]),"; common shift costs",mm(b[:,3]),"; steps",b[:,4].max())
        print("  flat, halo answers fully: live/rigid",pc(b[:,0]/a[:,0]),mm(b[:,0]/a[:,0])); print("  flat, rings held by nu^2: live/rigid",pc(b[:,1]/a[:,0]))
        print("  round main route",pc(a[:,1]/a[:,0]),"; round second route",pc(a[:,3]/a[:,0])); print("  flat full / round second route",pc(b[:,0]/a[:,3]),mm(b[:,0]/a[:,3]),"; flat nu^2 / round main",pc(b[:,1]/a[:,1]))
        np.savez(os.environ["SYN14R_OUT"]+"/live2d_g%g.npz"%g,ix=ix,a=a,b=b)
