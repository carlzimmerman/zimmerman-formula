"""SHO38, WRITTEN AFTER THE REAL FIT: does a mean over galaxies that may scatter (A_i drawn around mu with width tau) agree with the registered pooled A? s38_after_re.py real | mocks M (every fourth sample from M) | print"""
import sys,json,glob,numpy as np, s38_core as C, s38_after_est2 as E, s38_beams as BT
P=BT.per_point(); IN=lambda x:x["R"]<2*x["Rd"]; OUT=lambda x:x["R"]>=2*x["Rd"]; CL=lambda s,z=None:(lambda x:np.isin(P[x["n"]]["cls"],list(s))&(z(x) if z else True)); AA=np.arange(-14,14.1,1.); FF=np.linspace(-14,14,561)
Z=(("whole",CL("SCU")),("inside",CL("SCU",IN)),("beyond",CL("SCU",OUT)),("sharp, inside",CL("S",IN)))
def curves(rw,cut,la,gam):
    q=E.sample(rw,P,"main",cut,gam=gam); fr=E.S.noise(q,list(C.LANE)); o=[]
    for g in q: W,ld=g.white(*fr); y=g.m2(AA,np.full(len(AA),la),W,ld); o.append(C.PchipInterpolator(AA,y)(FF))
    o=np.array(o); return o-o.min(1,keepdims=True)
def re(D):
    """-2 ln L(mu,tau), flat in both; returns mu, half width at +1 (profiled over tau), tau"""
    L=np.exp(-D/2); mu=np.linspace(-4,4,161); best=[]
    for t in (.05,.25,.5,.75,1,1.5,2,2.5,3,4): K=np.exp(-(FF[None]-mu[:,None])**2/2/t/t); K/=K.sum(1,keepdims=True); best.append(-2*np.log(np.maximum(L@K.T,1e-300)).sum(0))
    b=np.array(best); p=b.min(0); i=p.argmin(); k=p<=p[i]+1; return float(mu[i]),float((mu[k].max()-mu[k].min())/2),float((.05,.25,.5,.75,1,1.5,2,2.5,3,4)[b[:,i].argmin()]),float(p[np.abs(mu).argmin()]-p[i]),float(p[np.abs(mu-1).argmin()]-p[i])
if sys.argv[1]=="real":
    rw=E.raw(); r={}
    for n,c in Z:
        for f,la in (("canonical",C.L0),("alt",C.LALT)):
            D=curves(rw,c,la,.03); a=FF[D.argmin(1)]; m=re(D); r[f"{n}, {f}"]=dict(mu=m[0],e=m[1],tau=m[2],from0=m[3],from1=m[4],n=len(D),pooled=float(FF[D.sum(0).argmin()]),below0=int((a<0).sum()),median=float(np.median(a)))
    json.dump(r,open("parts/after_re_real.json","w"),indent=1)
elif sys.argv[1]=="mocks":
    s=json.load(open("sealed_beams.json")); V=np.load("mock_speeds_beams.npz"); r=[]
    for j in range(int(sys.argv[2]),24,4):
        rw=E.raw({k:V[k][j] for k in V.files}); r.append(dict(kind=s["kind"][j],**{n:re(curves(rw,c,np.log(s["a0"][j]),0.))[:3] for n,c in Z}))
    json.dump(r,open(f"parts/after_re_mocks{sys.argv[2]}.json","w"))
else:
    M=[m for f in sorted(glob.glob("parts/after_re_mocks?.json")) for m in json.load(open(f))]
    for n,_ in Z:
        for z in (0,1): q=np.array([m[n] for m in M if m["kind"]==z]); print(f"fakes {'field' if z else 'round':5s} {n:14s} mean mu {q[:,0].mean():+.2f}, scatter {q[:,0].std(ddof=1):.2f}, quoted error {q[:,1].mean():.2f}, median width {np.median(q[:,2]):.2f} ({len(q)})")
    for k,v in json.load(open("parts/after_re_real.json")).items(): print(f"real {k:26s} mu {v['mu']:+.2f} +- {v['e']:.2f}, width between galaxies {v['tau']:.2f}; -2lnL above best at 0: {v['from0']:.1f}, at 1: {v['from1']:.1f}; pooled {v['pooled']:+.2f}; {v['below0']} of {v['n']} galaxies below 0, median {v['median']:+.2f}")
