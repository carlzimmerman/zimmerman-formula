from lib import *
import pickle
S0=pickle.load(open(BASE+"work/sample.pkl","rb"))
def prep(q,dMs=0.,dMg=0.,dRs=0.,dD=0.):
    """all quantities at the kinematic rings; d* = shifts in dex"""
    D=q["D"]*10**dD; k=D*1e3/206264.8
    Ms=0.5*10**(C0+C1*(q["gr"]-0.6))*q["fr"]*D**2*10**dMs
    Mg=1.33*q["MHI"]*10**(2*dD+dMg)
    r=q["R"]*k
    if "gkey" not in q:
        R1,SS=gas_nodes(q["rd"],q["S"]); q["g1"]=1.33*lin_disc(q["R"],R1,SS); q["gkey"]=1   # per unit (kpc per arcsec)
    vg=q["g1"]*k*10**dMg
    vs=freeman(r,Ms,q["rs"]*10**dRs*k)
    if q.get("vs_fac") is not None: vs=vs*q["vs_fac"]
    m=math.log10(Ms+Mg); x=math.log10(Mg/Ms)-mid(m)
    return r,vs+vg,math.log10(Ms),m,x
def window(q,var):
    R=q["R"]; n=len(R); rs=q["rs"]; rl=R[-1]; idx=np.arange(n)
    ins=(R>=rs)&(R<=0.5*rl); edge=n-1
    if var=="e1": ins=(R>=rs)&(R<=3*rs)&(idx<n-1)
    if var=="e3": ins=ins&(idx>0)
    if var=="e8": ins=(R>=1.5*rs)&(R<=0.5*rl)
    if var=="e7": edge=n-2; ins=ins&(idx<n-2)
    return ins,edge
def use(q,var,mmin=9.0):
    if var=="e2" and q["sv"]!="A": return False
    if var=="WALLABY" and q["sv"]!="W": return False
    if var!="e4" and not q["broken"]<0.15: return False
    if var=="e6" and not 50<=q["inc"]<=75: return False
    if var=="flag1" and q["flag"]!=1 : return False
    if prep(q)[3]<=mmin: return False
    ins,e=window(q,var); return ins.sum()>0
def table(gal,model,var="main",sh=(0,0,0),V=None,pert=None):
    m=[];x=[];ye=[];yi=[]
    for i,q in enumerate(gal):
        p=pert[i] if pert is not None else (0,0,0,0)
        r,b,lms,mm,xx=prep(q,sh[0]+p[0],sh[1]+p[1],sh[2]+p[2],p[3])
        v2=model_v2(model,r,b,lms,mm)
        y=np.log10((q["V"] if V is None else V[i])/np.sqrt(v2))
        ins,e=window(q,var)
        m.append(mm);x.append(xx);ye.append(y[e]);yi.append(np.median(y[ins]))
    return map(np.array,(m,x,ye,yi))
def slope(m,x,d,step=0.5,mn=5,full=False,w0=None,cov=None,k=1.5):
    b=np.floor((m-9.0)/step+1e-9).astype(int); 
    u,inv,c=np.unique(b,return_inverse=True,return_counts=True)
    keep=c[inv]>=mn
    uu=[j for j in range(len(u)) if c[j]>=mn]
    X=np.array([(inv==j)*1.0 for j in uu]+[x]+([] if cov is None else list(cov))).T[keep]; y=d[keep]
    pv=np.ones(len(y)) if w0 is None else w0[keep]
    w=pv.copy()
    for it in range(60):
        sw=np.sqrt(w); p=np.linalg.lstsq(X*sw[:,None],y*sw,rcond=None)[0]; r=y-X@p
        s=1.4826*np.median(np.abs(r-np.median(r)))+1e-9
        wn=pv*np.minimum(1,k*s/np.maximum(np.abs(r),1e-12))
        if np.max(np.abs(wn-w))<1e-6: break
        w=wn
    j=len(uu)
    if full: return p[j],s,keep,r,w,p,X
    return p[j]
def boot(m,x,d,step=0.5,n=1000,seed=1,**kw):
    g=np.random.default_rng(seed); N=len(m); o=[]
    cov=kw.pop("cov",None); w0=kw.pop("w0",None)
    for _ in range(n):
        i=g.integers(0,N,N)
        o.append(slope(m[i],x[i],d[i],step,cov=None if cov is None else [c[i] for c in cov],w0=None if w0 is None else w0[i],**kw))
    o=np.array(o); return o.std(), (np.percentile(o,84)-np.percentile(o,16))/2
def measure(model,var="main",n=1000,which="d",gal=None,V=None):
    gal=[q for q in S0 if use(q,var)] if gal is None else gal
    step=0.25 if var=="e5" else 0.5
    pick=lambda t: (lambda m,x,ye,yi:(m,x,{"d":ye-yi,"edge":ye,"in":yi}[which]))(*t)
    m,x,d=pick(table(gal,model,var,V=V))
    s,sc,keep,*_=slope(m,x,d,step,full=True)
    eb,eb2=boot(m,x,d,step,n)
    sh=[]
    for a in ((.1,0,0),(0,.04,0),(0,0,.05)):
        lo=slope(*pick(table(gal,model,var,sh=tuple(-z for z in a),V=V)),step); hi=slope(*pick(table(gal,model,var,sh=a,V=V)),step)
        sh.append((hi-lo)/2)
    e=math.sqrt(eb**2+sum(z*z for z in sh)+0.003**2)
    return dict(slope=float(s),err=e,boot=float(eb),boot1684=float(eb2),shift_stars=float(sh[0]),shift_gas=float(sh[1]),shift_size=float(sh[2]),n=int(keep.sum()),n_all=len(gal),scatter=float(sc))
def modelword(s,e): 
    z=abs(s/e); return "HOLDS" if z<2 else "STRAINED" if z<=3 else "BREAKS"
def laneword(s,e):
    j=math.hypot(e,0.015)
    if abs(s+0.053)>2*j: return "DOES NOT REPEAT"
    if s<=-2*e: return "REPEATS"
    return "CANNOT TELL"
