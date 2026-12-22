"""HFL5: Euclid's estimator on the simulated halos, ratios R, predicted f, words. Rules: FROZEN_CRITERIA.md.
python3 -B hfl5_shape.py measure [names]   -> cache/shape_<name>.npz for every finished run that has none (names: D N B U ... with footing and seed)
python3 -B hfl5_shape.py                   -> hfl5_shape.out, .json
Signals: S = A/4, A = -S2 + 6 r^-4 Int r'^3 S2 dr', S2 the cos 2 phi part of the projected mass; template T = (dS0/dlnr - 6 S0 + 24 r^-4 Int r'^3 S0 dr')/4, so that a mass whose contours have (1 - q)/(1 + q) = e gives S = e T."""
import os,sys,json,glob; import numpy as np; np.seterr(all="ignore")
HERE=os.path.dirname(os.path.abspath(__file__)); C=os.path.join(HERE,"cache"); sys.path.insert(0,os.path.join(HERE,"..","HFL1_halo_flattening")); ARG=sys.argv; sys.argv=sys.argv[:1]
import hfl1_template as TP; TP.MUT=""; G=4.30091e-6; A0={f:a*3.0856775814913673e13 for f,a in (("canonical",9.3603e-11),("alt",1.1312e-10))}; J=json.load(open(os.path.join(HERE,"hfl5_layout.json"))); ZL=(.7,.5,.3); MUT=os.environ.get("HFL5_MUTATE","")
B=TP.load(); BINS=[(z,m) for z in range(3) for m in range(3)]; ZB={2:0,1:1,0:2}                         # Euclid's redshift bins 0.3, 0.5, 0.7 -> index of our snapshots (0.7, 0.5, 0.3)
W=np.array([1/TP.PR["red"][z][m][1]**2 for z,m in BINS])
def fib(n): i=np.arange(n)+.5; c=1-2*i/n; p=np.pi*(1+5**.5)*i; s=np.sqrt(1-c*c); return np.stack([s*np.cos(p),s*np.sin(p),c],1)
LOS=fib(120)[:60]; WID=.085
def axes(n): a=np.cross(n,[0,0,1.]) if abs(n[2])<.9 else np.cross(n,[1.,0,0]); a=a/np.sqrt(a@a); return a,np.cross(n,a)
def rad(z,m): b=B["red",z,m]; r2={0:J["ref200|0.3"],1:J["ref200|0.5"],2:J["ref200|0.7"]}[z][0]; return b["r"]/b["r200"]*r2,b["ok"]/b["e"]**2
def parts(x,m,h,r):
    """per sight line: annulus means and inner moments at the radii r. Returns quadrupole signals of the two halves (complex, S = A/4) and the round sums"""
    S=np.zeros((2,len(LOS),len(r)),complex); R0=np.zeros((len(LOS),3,len(r)))
    for k,n in enumerate(LOS):
        a,b=axes(n); X,Y=x@a,x@b; R2=X*X+Y*Y; o=np.argsort(R2); s=np.sqrt(R2[o]); q=((X+1j*Y)**2)[o]; mo=m[o]; ho=h[o]; lo,hi,mi=np.searchsorted(s,r*np.exp(-WID)),np.searchsorted(s,r*np.exp(WID)),np.searchsorted(s,r); area=np.pi*r*r*(np.exp(2*WID)-np.exp(-2*WID)); u=q/np.maximum(R2[o],1e-9)
        for j in (0,1):
            w=2*mo*(ho==j); c2=np.concatenate([[0],np.cumsum(w*u)]); c4=np.concatenate([[0],np.cumsum(w*q)]); S[j,k]=(-2*(c2[hi]-c2[lo])/area+6*c4[mi]/(np.pi*r**4))/4
        R0[k]=rounds(s,mo,r)
    return S,R0.mean(0)
def rounds(s,m,r):
    """S0, dS0/dlnr and Int r'^3 S0 dr' at r from sorted projected radii"""
    M=np.concatenate([[0],np.cumsum(m)]); I=np.concatenate([[0],np.cumsum(m*s*s)]); f=lambda x:M[np.searchsorted(s,x)]; an=lambda c:(f(c*np.exp(.1))-f(c*np.exp(-.1)))/(np.pi*c*c*(np.exp(.2)-np.exp(-.2))); return np.stack([an(r),(an(r*np.exp(.1))-an(r*np.exp(-.1)))/.2,I[np.searchsorted(s,r)]/(2*np.pi)])
def round_mass(foot,z,mb,R3,n=200000):
    """the law's round halo and the stars inside R_3 as evenly spread points, seen from one side (it is round): sums only. R3 = 0: stars alone"""
    ah=4.5/1.815; r=np.geomspace(.05,max(R3,300.),4000); gn=G*mb/(r+ah)**2; Ms=gn*r*r/G; Ml=np.where(r<=R3,.5*(gn+np.sqrt(gn*gn+4*gn*A0[foot]))*r*r/G,0) if R3 else Ms; k=r<=R3 if R3 else r>0; M=Ml[k]; q=np.interp((np.arange(n)+.5)/n*M[-1],M,r[k]); u=1-2*((np.arange(n)*.6180339887498949)%1); return np.sort(q*np.sqrt(1-u*u)),np.full(n,M[-1]/n)
def template(R0,r): return (R0[1]-6*R0[0]+24*R0[2]/r**4)/4
def fit(S,T,r,w): k=(w*(r*T)**2).sum(); return (w*r*r*T*S).sum(-1)/k
def one(name):
    """all nine bins for one run: complex stretch along 60 sight lines for the two halves"""
    p=name.split("_"); kind=p[0]; foot=p[1] if kind!="D" else "canonical"; seed=[q for q in p if q.isdigit()][0]; opt=p[3:] if kind!="D" else []; z4=lambda j:J[f"{foot}|{'heavy' if 'heavy' in opt else 'early' if 'early' in opt else 'main'}"][{0:2,1:1,2:0}[j]]
    if kind in ("D","LIT","DU"):
        nt=[q for q in p if q.startswith("n1")]; Q=np.load(os.path.join(C,f"D_{seed}{'_'+nt[0] if nt else ''}.npz")); f=1. if kind!="DU" else (json.load(open(os.path.join(HERE,"hfl5_lump.json")))[foot]/J["ref200|0.5"][1])**(1/3); lam=f*(J["ref200|0.5"][1]/float(Q["M5"]))**(1/3); xs=[(Q["x"][j+1]-Q["cen"][j+1])*lam for j in range(3)]; mp=float(Q["mp"])*lam**3
    else: Q=np.load(os.path.join(C,name+".npz")); xs=[Q["x"][j]-Q["xg"][j] for j in range(3)]; mp=float(Q["mp"])
    out=np.zeros((2,9,60),complex); null=np.zeros((2,9,60),complex); inn=np.zeros(3)
    for j,x in enumerate(xs):
        z=ZL[j]; x=x.astype(float); d=np.sqrt((x**2).sum(1)); i=d<630; x,d=x[i],d[i]; m=np.full(len(x),mp); rng=np.random.default_rng(int(seed)*10+j); h=rng.random(len(x))<.5; L=z4(j); R3=L[2]*(.75 if "edge0.75" in opt else 1.33 if "edge1.33" in opt else 1.); mb=10**L[1]; extra=None
        if kind in ("B","LIT"): m=np.where(d>R3,mp*L[3],0.); extra=round_mass(foot,z,mb,R3)
        elif kind=="N": extra=round_mass(foot,z,mb,0)
        inn[j]=(d<104).sum()*mp; e=rng.standard_normal(x.shape); y=e/np.sqrt((e*e).sum(1))[:,None]*d[:,None]
        bs=[b for b,(zz,mm) in enumerate(BINS) if ZB[zz]==j]; RW=[rad(*BINS[b]) for b in bs]; ra=np.concatenate([r for r,w in RW]); S,R0=parts(x,m,h,ra); N0=parts(y,m,h,ra)[0]; R0=R0+(rounds(*extra,ra) if extra is not None else 0); T=template(R0,ra); a=0
        for b,(r,w) in zip(bs,RW): k=slice(a,a+len(r)); a+=len(r); out[:,b]=fit(S[...,k],T[k],r,w); null[:,b]=fit(N0[...,k],T[k],r,w)
    np.savez(os.path.join(C,f"shape_{name}.npz"),f=out,null=null,inn=inn); g=(out[0]*np.conj(out[1])).real.mean(1); print(name,"strength per bin",np.sign(g)*np.sqrt(abs(g)).round(3),flush=True)
if __name__=="__main__" and ARG[1:2]==["measure"]:
    L=ARG[2:] or [os.path.basename(f)[:-4] for f in sorted(glob.glob(os.path.join(C,"[DNBU]_*.npz")))]
    for n in L:
        if not os.path.exists(os.path.join(C,f"shape_{n}.npz")): one(n)
def load(n): Q=np.load(os.path.join(C,f"shape_{n}.npz")); return Q["f"],Q["null"],Q["inn"]
def ratio(run,ref,idx=None,own=True):
    """R per bin from lists of (2,9,60) arrays"""
    idx=np.arange(len(run)) if idx is None else idx; X=np.array([run[i] for i in idx]); D=np.array([ref[i] for i in idx]); cd=(D[:,0]*np.conj(D[:,1])).real.mean((0,2))
    if MUT=="square": q=lambda Y:(abs(Y.mean(1))**2).mean((0,2)); return np.sqrt(q(X)/q(D))
    if own: cx=(X[:,0]*np.conj(X[:,1])).real.mean((0,2)); return np.sign(cx)*np.sqrt(abs(cx)/cd)
    return (X.mean(1)*np.conj(D.mean(1))).real.mean((0,2))/cd
av=lambda v,s=slice(None):(W[s]*np.asarray(v)[s]).sum()/W[s].sum(); COL=[slice(0,9,3),slice(1,9,3),slice(2,9,3),slice(None)]; OBS=[]
for s in COL: p=np.array([TP.PR["red"][z][m][0] for z,m in BINS]); OBS.append((av(p,s),W[s].sum()**-.5))
def word(o,e,f,lo,hi): return "ON THE NUMBER" if abs(o-f)<2*e else "SHORT" if o-hi>=3*e else "SHORT (FRAGILE)" if o-hi>=2*e else "TOO FLAT" if lo-o>=3*e else "TOO FLAT (FRAGILE)" if lo-o>=2*e else "WITHIN THE BRACKETS"
def turn(kind,seeds):
    """f_turn: extra stretch along the galaxy that the law's stretched field gives the cold part, runs with it minus runs without, over the galaxy's own stretch"""
    import hfl5_flat as FL; num=np.zeros((len(seeds),9)); den=np.zeros((len(seeds),9))
    for i,k in enumerate(seeds):
        e_="_noreact" if kind=="U" else ""; d=(load(f"{kind}_canonical_{k}{e_}_flat")[0]-load(f"{kind}_canonical_{k}{e_}")[0]).mean(0); ax=FL.axis_np(k)
        for l,n in enumerate(LOS): a,b=axes(n); c=ax@n; q=np.sqrt(FL.Q0**2*(1-c*c)+c*c); e=(1-q)/(1+q); s=ax@a+1j*(ax@b); u=-(s/abs(s))**2; num[i]+=(d[:,l]*np.conj(u)).real*e; den[i]+=e*e     # u: direction of the long axis on the sky, doubled angle
    return num.sum(0)/den.sum(0),np.array([av(x/y) for x,y in zip(num,den)])
def main():
    P=lambda *a:print(*a,flush=True); acc=[k for k in range(1,200) if os.path.exists(os.path.join(C,f"D_{k}.npz")) and bool(np.load(os.path.join(C,f"D_{k}.npz"))["ok"])][:16]; six=acc[:6]; LW=json.load(open(os.path.join(HERE,"hfl5_law.json"))); out={}; nh=len(acc); rng=np.random.default_rng(1); BS=[rng.integers(0,nh,nh) for _ in range(1000)]
    P("accepted halos",acc); D=[load(f"D_{k}")[0] for k in acc]; cd=np.sqrt((np.array(D)[:,0]*np.conj(np.array(D)[:,1])).real.mean((0,2))); P(f"strength of D: {av(cd):.3f} all bins ({' '.join('%.3f'%av(cd,s) for s in COL[:3])} by mass column)")
    nul=np.array([load(f"D_{k}")[1] for k in acc]); c=(nul[:,0]*np.conj(nul[:,1])).real.mean(2); c=c if MUT!="square" else (abs(nul.mean(1))**2).mean(2); m,s=np.array([av(x) for x in c]).mean(),np.array([av(x) for x in c]).std(ddof=1)/nh**.5; k5=abs(m)<3*s; P("K5","PASS" if k5 else "FAIL",f"points turned at random: strength squared {m:.2e} +- {s:.1e} (halos {av(cd)**2:.2e})")
    R={}
    for n,lab in (("N_canonical","N"),("LIT_canonical","LIT canonical"),("LIT_alt","LIT alt"),("B_canonical","B canonical"),("B_alt","B alt"),("U_canonical_noreact","U canonical"),("U_alt_noreact","U alt")):
        q=n.split("_"); X=[load("_".join(q[:2]+[str(k)]+q[2:]))[0] for k in acc]; r=ratio(X,D); b=np.array([av(ratio(X,D,i)) for i in BS]); e=b.std(); rd=av(ratio(X,D,own=False)); R[n]=(r,e,rd); w="ROUNDER" if av(r)<=.8 and av(r)+2*e<1 else "MORE STRETCHED" if av(r)>=1.2 and av(r)-2*e>1 else "KEEPS ITS SHAPE"; P(f"{lab:14s} R {av(r):.3f} +- {e:.3f} ({' '.join('%.2f'%av(r,s) for s in COL[:3])}) direction of D kept {rd:.3f} -> {w}"); out["R|"+n]=[float(av(r)),float(e),float(rd),w]
    D6=[load(f"D_{k}")[0] for k in six]; r6=lambda n:ratio([load(f"{n[:11]}_{k}{n[11:]}")[0] for k in six],D6); PR_={"B":"","U":"_noreact"}; base={k:r6(f"{k}_canonical{PR_[k]}") for k in "BU"}; dev={}
    for k,os_ in (("B",("early","heavy","edge0.75","edge1.33")),("U",("early","heavy","lump0.5","nolimit"))):
        for o in os_: dev[k,o]=r6(f"{k}_canonical{PR_[k]}_{o}")/base[k]; P(f"bracket {k} {o:9s} R times {av(dev[k,o]):.3f}")
    TN={k:turn(k,six) for k in "BU"}; [P(f"f_turn {k}: {av(TN[k][0]):+.4f} (halo by halo {' '.join('%+.3f'%x for x in TN[k][1])})") for k in "BU"]
    for foot in ("canonical","alt"):
        g=lambda q:np.array([LW[f"{foot}|{z}|{m}"][q] for z,m in BINS]); RD=[]
        def tot(kind,cal,r,F): 
            t=TN[kind][0] if kind in "BU" else 0*r
            if kind in "UW": return (g("a_"+F) if F!="round" else g("a_round"))+g("b")*(cal*r+t)
            return cal*r+(0 if F=="round" else g("f_in_"+F)+t)
        for lab,kind,n,fl in (("B, action's field inside","B","B_"+foot,"F"),("B, round inside","B","B_"+foot,"round"),("LIT, action's field inside","LIT","LIT_"+foot,"F"),("U, action's field","U","U_"+foot+"_noreact","F"),("U, round","U","U_"+foot+"_noreact","round"),("W, written theory","W","N_canonical","F"),("W, round","W","N_canonical","round"),("N, ordinary gravity","N","N_canonical","round"),("D, ordinary halo, no galaxy","D",None,"round")):
            r,e=(R[n][0],R[n][1]) if n else (np.ones(9),0.); f=tot(kind,.195,r,fl); var=[(tot(kind,.12,r,fl),),(tot(kind,.285,r,fl),),(tot(kind,.195,r*(1+e/av(r)),fl),tot(kind,.195,r*(1-e/av(r)),fl))]
            if fl=="F": var.append((tot(kind,.195,r,"lo"),tot(kind,.195,r,"hi")))
            var+=[(tot(kind,.195,r*dev[k],fl),) for k in dev if k[0]==kind]; row=[]
            for s,(o,eo) in zip(COL,OBS):
                l=np.array([[np.log(av(x,s)/av(f,s)) for x in v]+[0] for v in ([*v,v[0]] if len(v)==1 else v for v in var)],dtype=float); up=np.sqrt((np.maximum(l.max(1),0)**2).sum()); dn=np.sqrt((np.minimum(l.min(1),0)**2).sum()); fo=av(f,s); lo,hi=fo*np.exp(-dn),fo*np.exp(up); row.append((fo,lo,hi,(o-fo)/eo,word(o,eo,fo,lo,hi)))
            P(f"{foot:9s} {lab:28s} all red {row[3][0]:.3f} [{row[3][1]:.3f}, {row[3][2]:.3f}] measured {OBS[3][0]:.3f} +- {OBS[3][1]:.3f}, gap {row[3][3]:+.1f} errors: {row[3][4]} | light, middle, heavy "+"; ".join(f"{x[0]:.3f} ({x[3]:+.1f}) {x[4]}" for x in row[:3])); out[f"{foot}|{lab}"]=[[float(q) if not isinstance(q,str) else q for q in x] for x in row]
    json.dump(out,open(os.path.join(HERE,"hfl5_shape.json" if not MUT else "hfl5_shape_MUTATE.json"),"w"),indent=0); return k5
if __name__=="__main__" and len(ARG)==1: sys.exit(0 if main() else 1)
