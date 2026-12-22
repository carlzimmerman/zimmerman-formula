"""Item (iii): the speed curve of a snapshot against the law's curve for the same matter made round about its axis (one peak at the centre, syn20_lib's one_peak)."""
from rp_B2 import *
from syn20_lib import one_peak
RR=np.linspace(RD,5*RD,17)
def lawcurve(x,m,smin=.18**2,smax=1e6,seed=1,g=None):
    """matter made round: every particle at a new random angle, eight times over; also mirrored in z"""
    c=centre(x); y=x-c; R=np.hypot(y[:,0],y[:,1]); z=y[:,2]; s=np.exp(np.arange(np.log(smin)+.025,np.log(smax),.05)); W=R*R; rho=[];cR=[];cz=[]
    for q in s: e=np.exp(-(W+z*z)/2/q)*(2*np.pi*q)**-1.5*m; a=e.sum(); rho.append(a); cR.append(1-(e*W).sum()/a/q/2); cz.append(1-(e*z*z).sum()/a/q)
    rho,cR,cz=map(np.array,(rho,cR,cz)); ex=one_peak(RR,0.,s,rho,cR,cz,GN,A0C)[0]
    rng=np.random.default_rng(seed); t=rng.uniform(0,2*np.pi,(8,len(R))); X=np.concatenate([np.c_[R*np.cos(a),R*np.sin(a),z*(1 if i%2 else -1)] for i,a in enumerate(t)]); M=np.tile(m,8)/8; g=g or grid(); g.field(X,M); N=ring(g,1,RR)[0]; eg=ring(g,2,RR)[0]
    return np.sqrt(RR*(N+ex)),np.sqrt(RR*(N+eg)),(rho,cR,cz)
def measured(x,v,m,g,fix=None):
    """from the pull on the grid, and from the stars' mean speed put right for their random speeds"""
    c=centre(x); g.field(x,m); y=x.copy()
    t=2*np.pi*np.arange(48)/48; P=np.stack([c[0]+RR[:,None]*np.cos(t),c[1]+RR[:,None]*np.sin(t),np.full((17,48),c[2])],-1).reshape(-1,3).copy(); a=g.at(P,1)[0]+g.at(P,2 if fix is None else fix)[0]; a=a.reshape(17,48,3); vg=np.sqrt(RR*-(a[...,0]*np.cos(t)+a[...,1]*np.sin(t)).mean(1))
    y=x-c; u=v-v.mean(0); R=np.hypot(y[:,0],y[:,1]); vr=(u[:,0]*y[:,0]+u[:,1]*y[:,1])/R; vt=(u[:,1]*y[:,0]-u[:,0]*y[:,1])/R; e=np.linspace(.5*RD,5.5*RD,26); k=np.digitize(R,e)-1; q=(e[1:]+e[:-1])/2; f=lambda w:np.array([w[k==i].mean() for i in range(25)])
    mv,sr,st=f(vt),f(vr**2),f(vt**2); S=np.array([(k==i).sum() for i in range(25)])/q; pol=np.polyfit(q,np.log(S*sr),4); vs=np.sqrt(np.maximum(st-sr*(1+q*np.polyval(np.polyder(pol),q)),0)); return vg,np.interp(RR,q,vs),np.interp(RR,q,mv)
rms=lambda a,b:float(np.sqrt(np.mean((a/b-1)**2)))
if __name__=="__main__":
    out=open(HERE+"/rp_Bcurve.out","w")
    def say(*a): print(*a,flush=True); print(*a,file=out,flush=True)
    SC=os.environ["SCR"]
    for f in sys.argv[1:]:
        z=np.load(f"{SC}/B_{f}.npz"); x,v=z["x"],z["v"]; m=np.full(len(x),MT/len(x)); g=grid(); fix=None
        if "twin" in f: z0=np.load(f"{SC}/B_{f.replace('_0','')}_0.npz")["x"]; g.field(z0.copy(),m); fix=g.arr(2).copy()
        vg,vs,mv=measured(x.copy(),v,m,g,fix); L,Lg,_=lawcurve(x,m,g=g)
        say(f"{f} (t {float(z['t']) if 't' in z else 0:.0f} Myr), radii 1 to 5 lengths: law's curve",L[::4].round(1),"; from the pull on the grid",vg[::4].round(1),"; from the stars' motion",vs[::4].round(1),"; plain mean speed",mv[::4].round(1))
        say(f"    rms from the law: pull {rms(vg,L):.4f}, stars {rms(vs,L):.4f}, plain mean speed {rms(mv,L):.4f}; grid program on the round matter against one_peak {rms(Lg,L):.4f}")
