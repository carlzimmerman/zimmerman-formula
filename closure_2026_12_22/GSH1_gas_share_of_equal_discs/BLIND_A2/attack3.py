from core import *
import sys
gal=[q for q in S0 if use(q,"main")]; base=[prep(q) for q in gal]
def smear(q,v):
    """no beam correction at all: speed read on the long axis = hydrogen-weighted mean over the beam"""
    R=q["R"]; bs=math.sqrt(q["bmaj"]*q["bmin"])/2.3548; ci=math.cos(math.radians(q["inc"]))
    g=np.linspace(-2.5*bs,2.5*bs,31); X,Y=np.meshgrid(g,g); B=np.exp(-(X**2+Y**2)/(2*bs*bs)); o=[]
    Rn,Sn=gas_nodes(q["rd"],q["S"])
    rv=np.concatenate([[0],R]); vv=np.concatenate([[0],v])
    for r in R:
        xx=r+X; yy=Y/ci; RR=np.hypot(xx,yy); w=B*np.interp(RR,Rn,Sn)
        o.append(np.sum(w*np.interp(RR,rv,vv)*xx/np.maximum(RR,1e-6))/np.sum(w))
    return np.maximum(np.array(o),3.)
def fake(truth,seen,NM,sm,ss,pl=0.,seed=11,fr=None):
    g=np.random.default_rng(seed); o=[]
    for t in range(NM):
        V=[];pert=[]
        for i,(q,(r,b,lms,m,x)) in enumerate(zip(gal,base)):
            v=np.sqrt(model_v2(truth,r,b,lms,m)) if fr is None else fr[i]; k=len(r)
            e=np.minimum(np.maximum(q["eV"],3.3),0.3*q["V"]); ly=np.zeros(k); ly[-1]=pl*x+g.normal(0,.05)
            V.append(np.maximum(v*10**ly+g.normal(0,1,k)*e*v/q["V"],5.)); eD=min(q["eD"]/q["D"],.3)/2.3026
            pert.append((g.normal(0,sm),g.normal(0,.05),g.normal(0,ss),g.normal(0,eD)))
        m,x,ye,yi=table(gal,seen,V=V,pert=pert); ok=m>9
        o.append(slope(m[ok],x[ok],(ye-yi)[ok]))
    o=np.array(o); return o.mean(),o.std()/math.sqrt(NM),o.std()
if sys.argv[1]=="smear":
    for foot in ("canonical","alt"):
        t0=[np.sqrt(law_v2(r,b,foot)) for r,b,*_ in base]
        for lab,V in (("law speeds, no smearing",t0),("law speeds, full smearing, no correction",[smear(q,v) for q,v in zip(gal,t0)])):
            for var in ("main","e3","e8"):
                u=[i for i,q in enumerate(gal) if use(q,var)]
                m,x,ye,yi=table([gal[i] for i in u],"law_"+foot,var,V=[V[i] for i in u]); print(foot,lab,var,"d",slope(m,x,ye-yi).round(4),"edge",slope(m,x,ye).round(4),"inside",slope(m,x,yi).round(4),"mean d",np.mean(ye-yi).round(3))
        print(" real mean d",[round(float(z),3) for z in (lambda t:(np.mean(t[2]-t[3]),np.median(t[2]-t[3])))(list(table(gal,"law_"+foot)))],flush=True)
else:
    N=int(sys.argv[2])
    for tr,se,sm,ss in [("law_canonical","law_canonical",0.,.08),("law_canonical","law_canonical",.11,.08),("law_canonical","law_canonical",.15,.08),("law_canonical","law_canonical",.2,.08),("law_canonical","law_canonical",.15,.15),("halo_star","law_canonical",.15,.08),("halo_star","halo_star",.15,.08),("halo_ordinary","law_canonical",.15,.08),("halo_ordinary","halo_ordinary",.15,.08)]:
        a=fake(tr,se,N,sm,ss); print("truth %s, judged by %s, star noise %.2f size noise %.2f -> slope %+.4f +- %.4f scatter %.4f"%((tr,se,sm,ss)+a),flush=True)
