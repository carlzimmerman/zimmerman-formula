"""HFL1 P3: what one neighbour adds to the shape signal A(r) and to the round signal around a lens, quasi-linear law, two bodies in 3D, projected.
K(r; d) is the m = 2 part measured from the direction to the neighbour. python3 hfl1_p3_kernel.py OUT.npz [processes] ; without arguments: known answers"""
import sys,os,numpy as np,multiprocessing as mp
G=4.30091e-6; A0={"canonical":9.3603e-11*3.0856775814913673e13,"alt":1.1312e-10*3.0856775814913673e13}   # kpc (km/s)^2 / Msun ; (km/s)^2 / kpc
MUT=os.environ.get("HFL1_MUTATE",""); np.seterr(all="ignore")          # Accelerate raises false floating-point flags in matmul; results are checked to be finite
def nodes(c,b,n=60,far=4e4):
    t=np.linspace(-np.arcsinh(far/b),np.arcsinh(far/b),2*n+1); return c+b*np.sinh(t)
def surface(X,Y,Ml,bl,Mj,bj,d,zj,a0,extra=None):
    """total (stars + extra) surface density at (X, Y) of a lens at the origin and a neighbour at (d, 0, zj); Msun/kpc^2"""
    z=np.unique(np.concatenate([nodes(0.,max(bl,1.)),nodes(zj,max(bj,1.))])) if Ml>0 else nodes(zj,max(bj,1.),120); w=np.empty_like(z); w[1:-1]=.5*(z[2:]-z[:-2]); w[0]=.5*(z[1]-z[0]); w[-1]=.5*(z[-1]-z[-2]); o=np.zeros(X.shape); x,y=X.ravel(),Y.ravel(); r=np.zeros(x.size)
    for s in range(0,x.size,4000):
        xx,yy=x[s:s+4000,None],y[s:s+4000,None]; B=[(Ml,bl,xx,yy,z[None]),(Mj,bj,xx-d,yy,z[None]-zj)] if Ml>0 else [(Mj,bj,xx-d,yy,z[None]-zj)]; gx=gy=gz=0.; rb=0.; S=[]
        for M,b,u,v,q in B: q=np.broadcast_to(q,(u.shape[0],z.size)); s2=u*u+v*v+q*q+b*b; c=-G*M*s2**-1.5; gx=gx+c*u; gy=gy+c*v; gz=gz+c*q; rb=rb+3*M*b*b/(4*np.pi)*s2**-2.5; S.append((M,s2,u,v,q))
        g2=gx*gx+gy*gy+gz*gz+1e-300; g=np.sqrt(g2); gJg=0.
        for M,s2,u,v,q in S: gJg=gJg-G*M*(g2*s2**-1.5-3*(gx*u+gy*v+gz*q)**2*s2**-2.5)
        t=g/a0; rt=np.sqrt(.25+1/t); nu=.5+rt; dn=-1/(2*t*t*rt); rho=nu*rb-dn/a0*gJg/g/(4*np.pi*G); r[s:s+4000]=rho@w
    return r.reshape(X.shape)
def kernel(Ml,Mj,d,zj,a0,rout,bl=2.,bj=4.):
    """A(r) and DeltaSigma(r) in Msun/pc^2 at radii rout (kpc)"""
    n=44; near=d+bj*np.sinh(np.linspace(-np.arcsinh(d/bj*.98),np.arcsinh(60.),n)); R=np.unique(np.concatenate([np.geomspace(.5,1200,46),near[near>.5],rout])); u,wu=np.polynomial.legendre.leggauss(88); u=.5*(u+1); wu=.5*wu; k=5.; ph=np.pi*np.sinh(k*u)/np.sinh(k); wp=wu*np.pi*k*np.cosh(k*u)/np.sinh(k)
    S=surface(R[:,None]*np.cos(ph),R[:,None]*np.sin(ph),Ml,bl,Mj,bj,d,zj,a0)/1e6; S0=S@wp/np.pi; S2=2*(S*np.cos(2*ph))@wp/np.pi; L=np.log(R)
    f=R**4*S2; I=np.concatenate([[f[0]/6],f[0]/6+np.cumsum(.5*(f[1:]+f[:-1])*np.diff(L))]); f=R**2*S0; J=np.concatenate([[f[0]/2],f[0]/2+np.cumsum(.5*(f[1:]+f[:-1])*np.diff(L))])
    if MUT=="noinner": I=I*0
    A=(-S2 if MUT!="sign" else S2)+6*I/R**4; D=2*J/R**2-S0; assert np.isfinite(A).all() and np.isfinite(D).all(); return np.interp(np.log(rout),L,A),np.interp(np.log(rout),L,D)
LM=[10.31,10.75,11.17]; MJ=[9.25,9.75,10.25,10.75,11.25,11.75,12.25]; DD=np.geomspace(34,1100,18); RO=np.geomspace(30,420,40)              # stars of the lens (mean of the three columns), baryons of the neighbour, kpc
XO=np.unique(np.concatenate([np.geomspace(.025,.8,28),np.arange(.8,1.26,.015),np.geomspace(1.26,14,22)]))          # radius over distance to the neighbour: the spike at r = d is sampled on its own grid (second version; the first one sampled it on the fixed grid RO)
PSI=(np.arange(4)+.5)/4*np.pi/2*.97
def one(j):
    f,l,m,i=j; a0=A0[f]; M=10**MJ[m]; d=DD[i]; bj=max(1.5*10**(.3*(MJ[m]-9.25))*2,.04*d); r=np.clip(XO*d,2.,1150.); r=r+np.arange(len(r))*1e-6           # softening at least 4 per cent of the distance: narrower than the bins the result is averaged over
    if l<0: return j,np.array([kernel(0.,M,d,0.,a0,r,bj=bj)])
    return j,np.array([kernel(10**LM[l],M,d,d*np.tan(p),a0,r,bj=bj) for p in PSI])
def iso(M,a0,r,b=2.):
    A,D=kernel(0.,M,1e-9,0.,a0,r,bj=b); return D
if __name__=="__main__" and len(sys.argv)>1:
    J=[(f,l,m,i) for f in A0 for l in (-1,0,1,2) for m in range(len(MJ)) for i in range(len(DD))]; P=mp.get_context("fork").Pool(int(sys.argv[2]) if len(sys.argv)>2 else 4); o={}
    for j,v in P.imap_unordered(one,J,chunksize=4): o["|".join(map(str,j))]=v.astype("f4")
    for f in A0:
        for l in range(3): o[f"iso|{f}|{l}"]=iso(10**LM[l],A0[f],RO).astype("f4")
    np.savez_compressed(sys.argv[1],DD=DD,RO=RO,XO=XO,LM=LM,MJ=MJ,PSI=PSI,**o); print("kernels",len(J))
elif __name__=="__main__":
    a0=A0["canonical"]; r=np.array([40.,60.,130.,200.,400.]); bad=[]
    def say(n,ok,t): print("PASS" if ok else "FAIL",n,t); bad.append(n) if not ok else None
    # 1 isolated neighbour, weak field: Sigma = C/|x - d|; compare with the exact m = 2 part of that function
    M=10**10.; rM=np.sqrt(G*M/a0); d=100.; A,_=kernel(0.,M,d,0.,a0,r,bj=.5); C=np.sqrt(G*M*a0)/(4*G)/1e6; ph=(np.arange(20000)+.5)/20000*np.pi
    def A1(rr):
        R=np.unique(np.concatenate([np.geomspace(.01,rr,3000),d+np.r_[-1,1][:,None].repeat(300,1).ravel()*np.tile(np.geomspace(1e-3,d*.5,300),2)])); R=R[R<=rr]; S2=np.array([(1/np.hypot(np.hypot(q*np.cos(ph)-d,q*np.sin(ph)),.5)*np.cos(2*ph)).mean()*2 for q in R]); return C*(-S2[-1]+6*np.trapz(R**3*S2,R)/rr**4)
    e=np.array([A1(q)+(6*M*d*d/(np.pi*q**4)/1e6 if q>d else 0.) for q in r]); say("1 isolated halo off centre",np.all(abs(A-e)<.05*abs(e)+.02*C/r),"solver "+np.array2string(A,precision=4)+" deep limit plus its stars "+np.array2string(e,precision=4)+f" (r_M {rM:.1f} kpc)")
    # 2 a neighbour on top of the lens gives no shape and the round signal of the summed mass
    A,D=kernel(1e10,3e10,1e-6,0.,a0,r,2.,2.); Di=iso(4e10,a0,r); say("2 neighbour at the centre",abs(A/D).max()<2e-3 and abs(D/Di-1).max()<5e-3,f"largest |A|/DeltaSigma {abs(A/D).max():.1e}, round signal ratio {np.array2string(D/Di,precision=4)}")
    # 3 a very far neighbour leaves only a tide: no signal from plain (Newtonian) mass, small from the law
    A,D=kernel(1e10,1e11,5000.,0.,a0,r); say("3 neighbour 5 Mpc away",abs(A/D).max()<.02,f"largest |A|/DeltaSigma {abs(A/D).max():.1e}")
    # 4 total mass seen by the law far out: ratio of the round signal of two equal bodies to the sum of two halos tends to 1/sqrt 2
    A,D=kernel(1e10,1e10,30.,0.,a0,np.array([1000.]),2.,2.); Di=iso(1e10,a0,np.array([1000.])); say("4 pair far out",abs(D[0]/(2*Di[0])*np.sqrt(2)-1)<.02,f"{D[0]/(2*Di[0]):.4f} against {2**-.5:.4f}")
    # 5 plain mass point outside r gives nothing, inside r gives 6 M d^2/(pi r^4)
    A,D=kernel(0.,1e10,50.,0.,1e-9*a0,np.array([20.,150.]),bj=1.); say("5 plain mass (a0 to zero)",abs(A[0])<2e-3 and abs(A[1]/(6e10*2500/np.pi/150**4/1e6)-1)<.01,f"r < d {A[0]:.1e}, r > d ratio {A[1]/(6e10*2500/np.pi/150**4/1e6):.4f}")
    # 6 grid: halving every step moves the answer by less than 1 per cent of the neighbour's own round signal at r
    q=[kernel(2e10,2e11,150.,80.,a0,r)[0]]; import types; g_=globals(); old=g_['nodes']; g_['nodes']=lambda c,b,n=60,far=4e4: old(c,b,2*n,far); q.append(kernel(2e10,2e11,150.,80.,a0,r)[0]); g_['nodes']=old; Dn=iso(2e11,a0,r); say("6 depth grid doubled",(abs(q[1]-q[0])/Dn).max()<.01,f"largest change {(abs(q[1]-q[0])/Dn).max():.1e} of the neighbour's round signal; A/DeltaSigma_neighbour "+np.array2string(q[1]/Dn,precision=3))
    print("all checks","PASS" if not bad else "FAIL: "+", ".join(bad))
