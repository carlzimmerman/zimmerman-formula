"""extra pull of nine terms at unit strength in SHO23's mass model of every set-A galaxy, 25 nodes; LANE/cache/E2basis_GAL.npz. e2_basis.py START STEP
With a third argument "smooth" the extra pull alone is computed from surface densities smoothed in radius (Gaussian, 0.25 disc lengths; the shared model has gas in rings of constant density, whose edges make spikes in second derivatives): E2smooth_GAL.npz"""
import sys,os,time,numpy as np, e2_lib as L, s39_try as Y, sho23_field as SF, sho23_solver as S, s39_fit as F
B=[("deep","m"),("deep","D"),("deep","B"),("deep","D^2"),("deep","m k"),("deep","D vacuum"),("deep","m^2"),("cut","m"),("cut","D")]
CA=os.path.join(L.HERE,"..","cache")
TAG=""
if len(sys.argv)>4 and sys.argv[4]=="lp":      # second batch: the two best healthy single forms and the healthy 108-term combination found by e2_lp.py (goal G2)
    TAG="lp"; import itertools; KK=[(p,n) for p in L.PRE for n in L.NUM]; CO=np.load(os.path.join(L.HERE,"lp_smooth_G2.npy")); B=[("low","m^2"),("low","m"),("lp","G2")]
def allF(g,t):
    v=L.inv(g,t)
    if TAG: a={p:L.PRE[p](v) for p in L.PRE}; b={n:L.NUM[n](v) for n in L.NUM}; return [a["low"]*b["m^2"],a["low"]*b["m"],sum(c*a[p]*b[n] for c,(p,n) in zip(CO,KK))]
    a={p:L.PRE[p](v) for p in ("deep","cut")}; return [a[p]*L.NUM[n](v) for p,n in B]
def src(o,PN,a0):
    g,t=o.comps(PN); g=[x/a0 for x in g]; t=t[:4]; ops=[o.gr,o.gt,o.rr,o.tt,o.pp,o.rt]; s=np.zeros((len(B),PN.size)); h=1e-20; z=np.zeros(PN.shape)
    for i,A in enumerate(ops):
        G=[x+0j for x in g]; T=[x+0j for x in t]+[z,z]; u=a0 if i<2 else 1.
        if i<2: G[i]=G[i]+1j*h
        else: T[i-2]=T[i-2]+1j*h
        W=np.array([(o.vol*q.imag/h*a0*a0/u/2).ravel() for q in allF(G,T)]); s-=(A.T@W.T).T
    return s
def smooth(m,x):
    g=m.g; R=x["R"]; n=len(R); ed=np.concatenate([[0],np.sqrt(R[1:]*R[:-1]),[R[-1]]]); h=.5*x["h"]; zd=.196*x["Rd"]**.633; zg=.3; w=.25*x["Rd"]; q=np.linspace(0,R[-1]+8*max(h,x["Rd"]),3000); dq=q[1]
    sg=np.where(q<=R[-1],m.sig[np.clip(np.searchsorted(ed,q,side="right")-1,0,n-1)],m.sig[-1]*np.exp(-np.maximum(q-R[-1],0)/h)); ps=x["sb"]>0; lr=R[ps]; ss=np.zeros_like(q)
    if ps.sum()>=2: lS=np.log(x["sb"][ps]*1e6); ss=np.exp(np.where(q<=lr[-1],np.interp(q,lr,lS),lS[-1]-(q-lr[-1])/x["Rd"]))
    u=np.arange(-int(4*w/dq)-1,int(4*w/dq)+2); k=np.exp(-(u*dq/w)**2/2); k/=k.sum(); L_=len(u)//2
    def sm(s): p=np.concatenate([s[1:L_+1][::-1],s,np.full(L_,s[-1])]); return np.convolve(p,k,"valid")
    a,b=sm(sg)*1e6,sm(ss); Mg=g.mass(lambda r,z:np.interp(r,q,a,right=0)/(2*zg*np.cosh(np.clip(z/zg,0,60))**2)); Md=g.mass(lambda r,z:np.interp(r,q,b,right=0)*np.exp(-z/zd)/(2*zd)); f=lambda A,B:A*(B.sum()/max(A.sum(),1e-30)); return f(Mg,m.Mg),f(Md,m.Md)
SM=len(sys.argv)>3 and sys.argv[3]=="smooth"
def gal(n):
    f=os.path.join(CA,f"E2{'smooth' if SM else 'basis'}{TAG}_{n}.npz")
    if os.path.exists(f): return
    m=Y.model(n)
    if m is None: return
    o=L.Op(m.g); x=np.full((len(B),5,5,len(m.R)),np.nan); q=np.full((5,5,len(m.R)),np.nan); gN=q.copy(); c2=np.full((len(B),2),np.nan)
    if SM: m.Mg,m.Md=smooth(m,Y._models[n])
    for i,U in enumerate(SF.UN):
        M=m.Mg+U*m.Md+1.4*U*m.Mb; PN=m.g.newton(M)
        for j,a in enumerate(SF.AN):
            a0=a/S.ACC; q[i,j]=m.g.gplane(m.g.qumond(M,a0),m.R); gN[i,j]=m.gc[0]+U*m.gc[1]+1.4*U*m.gc[2]; X=m.g.lu.solve(src(o,PN,a0).T).T
            for k in range(len(B)): x[k,i,j]=m.g.gplane(X[k].reshape(PN.shape),m.R)
    np.savez(f+".tmp.npz",x=x,q=q,gN=gN); os.replace(f+".tmp.npz",f)
if __name__=="__main__":
    a,b=int(sys.argv[1]),int(sys.argv[2]); t=time.time()
    for n in F.names("A")[a::b]:
        gal(n)
        if time.time()-t>540: print("time",n); break
    else: print("done",time.time()-t)
