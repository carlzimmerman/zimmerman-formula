from lib import *
s,foot=sys.argv[1:3]; D=draws(s); H.models() if False else None
r=np.random.default_rng(X.M.POOL_SEED); g=[]
class R:
    def uniform(self,*a): x=r.uniform(*a); g.append(x); return x
N=X.nz.NPOOL; pool=X.nz.orbit_pool(N,R()); e=np.sqrt(g[0]); Ma,Om,w,ci=g[1],g[2],g[3],g[4]; E=Ma.copy()
for _ in range(60): E-=(E-e*np.sin(E)-Ma)/(1-e*np.cos(E))
rr=1-e*np.cos(E); xo,yo=(np.cos(E)-e),np.sqrt(1-e*e)*np.sin(E); X1=xo*np.cos(w)-yo*np.sin(w); Y1=(xo*np.sin(w)+yo*np.cos(w))*ci; o=np.argsort(np.hypot(X1,Y1))
# sky components of rhat and that (Om dropped, only size and angle matter)
rx,ry=X1/rr,Y1/rr; tx,ty=(-yo*np.cos(w)-xo*np.sin(w))/rr,(-yo*np.sin(w)+xo*np.cos(w))*ci/rr; vrN=e*np.sin(E)/rr; vtN=np.sqrt(1-e*e)/rr
P={k:v[o] for k,v in dict(e=e,E=E,rx=rx,ry=ry,tx=tx,ty=ty,vrN=vrN,vtN=vtN,rr=rr).items()}; del e,E
assert np.max(abs(np.hypot(P["vrN"]*P["rx"]+P["vtN"]*P["tx"],P["vrN"]*P["ry"]+P["vtN"]*P["ty"])*np.sqrt(pool["u"])-np.hypot(pool["vx"],pool["vy"])))<1e-4
rng=np.random.default_rng(3); sk=D["sk"].astype(float); oi=X.nz.draw_orbits(pool,sk,rng); u=pool["u"][oi]; P={k:v[oi] for k,v in P.items()}; del pool
M=D["gN"]*(sk*H.KAU)**2/H.G; a0=H.FOOT[foot]; yE=wbp.y_extN(a0); a=sk*H.KAU/u; r0=np.sqrt(H.G*M/a0/yE)/a; dl=W.FLOOR[foot]-1
def Psi(q): return -1/q+(2*dl+dl*dl/2)/r0*np.arctan(q/r0)-dl*dl*q/2/(q*q+r0*r0)
rp,ra=1-P["e"],1+P["e"]; rp=np.maximum(rp,1e-4); L2=2*(Psi(ra)-Psi(rp))/(1/rp**2-1/ra**2)
vr2=lambda q:np.maximum(2*(Psi(ra)-Psi(q))+L2*(1/ra**2-1/q**2),1e-14)
def rat(EE):
    q=1-P["e"]*np.cos(EE); vn=P["e"]*abs(np.sin(EE))/q; return q,vn/np.sqrt(vr2(q))
T=0;K=40
for i in range(K):
    q,ra_=rat((i+.5)*np.pi/K); T=T+q*ra_/K
_,wt=rat(P["E"]); wt=wt/T; print("weights mean %.4f min %.2f max %.2f"%(wt.mean(),wt.min(),wt.max()))
q=P["rr"]; su=np.sqrt(u); g3f=1+dl*q*q/(q*q+r0*r0)
def vec(vr,vt): return np.stack([vr*P["rx"]+vt*P["tx"],vr*P["ry"]+vt*P["ty"]],1)*su[:,None]
vN=vec(P["vrN"],P["vtN"]); vF=vN*g3f[:,None]; vO=vec(np.sign(P["vrN"])*np.sqrt(vr2(q)),np.sqrt(L2)/q)
z=np.digitize(D["gN"],X.ZG)-1
def med(v,b,w): 
    v=np.hypot(*(v+D["rest"]).T); m=z==b; i=np.argsort(v[m]); c=np.cumsum(w[m][i]); return v[m][i][np.searchsorted(c,c[-1]/2)]
one=np.ones(len(z)); print("median ratio to Newton per bin: factor",[round(med(vF,b,one)/med(vN,b,one),3) for b in range(2,8)],"orbit",[round(med(vO,b,wt)/med(vN,b,one),3) for b in range(2,8)])
mx=M2(s,foot); nr=rdata(mx,s).sum(1)
def plant(v,w,f,al=1.0):
    w=w*(1+al)/2*np.maximum(P["e"],.02)**(al-1); n=np.zeros((mx.nz,len(X.VB)-1))
    for fr,x in((1-f,v+D["rest"]),(f,v+D["rest"]+D["kick"])):
        x=np.hypot(*x.T); ok=(z>=0)&(z<mx.nz)&(x<D["lim"])&(x<6)&(x>.01); h=np.histogram2d(z[ok],x[ok],[np.arange(mx.nz+1)-.5,X.VB],weights=w[ok])[0]; n+=fr*h/np.maximum(h.sum(1,keepdims=True),1e-9)
    return n*nr[:,None]
for f in(.18,.46):
  for al in(1.0,1.5):
    for nm,v,w_ in(("Newton",vN,one),("factor",vF,one),("orbit",vO,wt)): print(s,foot,"planted f",f,"al",al,nm,summ(mx,plant(v,w_,f,al)),flush=True)
