"""SYN20 P4, P4b: the peaks law in the real discs. An axisymmetric galaxy has one peak, its centre (a ring of maxima has a flat direction, so its weight is 0).
python3 -B syn20_discs.py test   -> syn20_disc_test.out (the disc's pull against the energy of an added ring; refined grids)
python3 -B syn20_discs.py build  -> $SYN20_SCRATCH/gate.npz, like.npz : log10(pull of this law / round relation), matter only, no observed speed read
python3 -B syn20_discs.py gate   -> syn20_gate.out (G10a, the record's grader PD1 sparc()) ; python3 -B syn20_discs.py like -> syn20_like.out (SHO39's likelihood)
UGC02953's gas rings are refitted as in PKW's CORRECTION.md. Information only; kappa = 1/2 FITTED; footings never pooled."""
import os,sys,json,time
import numpy as np
from syn20_lib import HERE,REPO,E_n,one_peak,law
from scipy.special import gammainc
SC=os.environ.get("SYN20_SCRATCH","/tmp"); arg=sys.argv[1:]; sys.argv=sys.argv[:1]; SHO=REPO+"/closure_2026_12_21/SHO_shutoff_swing"
_t=np.concatenate([[0],np.geomspace(1e-6,60,4000)])
def vert(kind,h,s):
    """share of a layer of unit surface density seen by the blur at the plane, and the same times cz"""
    p={"exp":lambda t:np.exp(-t)/2,"sech2":lambda t:.5/np.cosh(np.minimum(t,300))**2}[kind](_t)[:,None]; q=(_t[:,None]*h)**2/s; e=p*np.exp(-q/2); f=lambda y:2*np.trapz(y,_t,axis=0); return f(e),f(e*(1-q))
def disc(Sig,brk,smax,kind,h,s,n=3000):
    """rho, rho cR, rho cz at the centre for a disc of surface density Sig(S)"""
    e=np.unique(np.concatenate([[0.],np.geomspace(1e-4*smax,smax,n),np.asarray(brk)[np.asarray(brk)<smax]])); x=e[:,None]**2/2/s; v=Sig((e[1:]+e[:-1])/2)[:,None]; g=np.exp(-x)
    a=2*np.pi*s*(v*(g[:-1]-g[1:])).sum(0); b=2*np.pi*s*(v*np.diff(x*g,axis=0)).sum(0); z0,z1=vert(kind,h,s); c=(2*np.pi*s)**-1.5; return np.array([a*z0,b*z0,a*z1])*c
def ball(rr,rho,s):
    e=np.concatenate([[0.],rr])[:,None]; x=e**2/2/s; m=np.diff(gammainc(1.5,x),axis=0); k=np.diff(4*np.pi/3*e**3*np.exp(-x),axis=0)*(2*np.pi*s)**-1.5; v=np.asarray(rho)[:,None]; a,b=(v*m).sum(0),(v*k).sum(0); return np.array([a,b,b])
def sgrid(R,d=.06): return np.exp(np.arange(np.log(R.min()**2/150),np.log(3e6*R.max()**2),d))
LCUT={}
def pull(T,w,R,s,G,a0,p):
    c=np.tensordot(np.asarray(w,float),T,axes=1); r=np.maximum(c[0],1e-300); return one_peak(R,0.,s,r,c[1]/r,c[2]/r,G,a0,p,LCUT.get("L",0.))[0]
ratio=lambda gN,x,a0:(lambda ok:(np.where(ok,np.log10(np.where(ok,gN+x,1)/np.where(ok,a0*law(np.maximum(gN,1e-12)/a0),1)),0.),ok))((gN>0)&(gN+x>0))
if __name__=="__main__" and arg[0]=="test":
    O=open(HERE+"/syn20_disc_test.out","w"); BAD=0
    def ck(ok,t):
        global BAD; BAD+=not ok; t=("PASS " if ok else "FAIL ")+t; print(t,flush=True); print(t,file=O,flush=True)
    R=np.array([.25,.5,1,2,3,5,8]); s=sgrid(R); ex=lambda S:np.exp(-S); ds=s*(np.log(s[1]/s[0])); w=0; g=0
    for y0 in (.03,1.,10.):
        S0=y0/np.pi; T=disc(lambda S:S0*ex(S),[],40.,"exp",.15,s); B=ball(np.array([.2,.4]),np.array([1.,.5])*S0,s); C=T+B
        def U(c,p): r=c[0]; D=np.maximum(c[1]/r,0)**2*np.maximum(c[2]/r,0); e,_=E_n(r*np.sqrt(s),p); return -(ds*r*r*s**1.5*e*(D if p else 1)).sum()
        ring=lambda q:np.array([np.exp(-q*q/2/s),(1-q*q/2/s)*np.exp(-q*q/2/s),np.exp(-q*q/2/s)])*(2*np.pi*s)**-1.5
        for p in (1,0):
            r=C[0]; f=one_peak(R,0.,s,r,C[1]/r,C[2]/r,1.,1.,p)[0]; m=1e-5*S0; e=np.array([(U(C+m*ring(q*1.01),p)-U(C-m*ring(q*1.01),p)-U(C+m*ring(q/1.01),p)+U(C-m*ring(q/1.01),p))/(2*m*q*(1.01-1/1.01)) for q in R]); w=max(w,abs(f/e-1).max())
            s2=sgrid(R,.03); C2=disc(lambda S:S0*ex(S),[],40.,"exp",.15,s2,9000)+ball(np.array([.2,.4]),np.array([1.,.5])*S0,s2); f2=one_peak(R,0.,s2,C2[0],C2[1]/C2[0],C2[2]/C2[0],1.,1.,p)[0]; g=max(g,abs(f2/f-1).max())
    ck(w<2e-3,f"disc plus bulge: the pull is minus the slope of the energy of an added ring, within {w:.1e} (both powers, three brightnesses, 0.25 to 8 lengths)"); ck(g<2e-3,f"half the step in size and three times the rings move the pull by at most {g:.1e}")
    from scipy.special import j1
    k=np.linspace(1e-4,60,40000); f=k/(1+k*k)**1.5/(1+k*.15); T=disc(lambda S:ex(S)/np.pi,[],40.,"exp",.15,s); gN=2*np.array([np.trapz(f*j1(k*a),k) for a in R])
    for p in (1,0): t=f"     power {p}, exponential disc (height .15, central pull 1): log10 V over the round relation at R = .25 .5 1 2 3 5 8: "+" ".join(f"{v/2:+.4f}" for v in ratio(gN,pull([T],[1.],R,s,1.,1.,p),1.)[0]); print(t); print(t,file=O)
    print("ALL PASS" if not BAD else f"{BAD} FAIL",file=O); sys.exit(BAD>0)
def helpers():
    os.environ.setdefault("SYN18_SCRATCH","/tmp"); sys.path.insert(0,HERE+"/../SYN18_action_without_outside_pull"); import syn18_discs as M; return M
def repaired(Q,q,g,dep):
    """the ring fit to the gas curve, smooth and bounded: ring edges, surface densities [Msun/kpc^2], V^2 of the gas"""
    import scipy.sparse.linalg as spla; from scipy.optimize import lsq_linear
    A=Q.A; R=q["R"]; y=np.sign(q["Vgas"])*q["Vgas"]**2; ed=np.unique(np.concatenate([[0.],np.exp(np.linspace(np.log(R[0]),np.log(1.1*R[-1]),26))])); lu=spla.splu(A.assemble(g,np.zeros((g.nr,g.nt)),1.,True).tocsc()); B=[]
    for a,b in zip(ed[:-1],ed[1:]): m=dep(lambda X,z:((X>=a)&(X<b))/(2*Q.ZG*np.cosh(np.clip(z/Q.ZG,-50,50))**2)); B.append(Q.vc2(g,lu.solve(4*np.pi*A.G*m.ravel()*1e6).reshape(g.nr,g.nt),R))
    B=np.array(B).T; L=np.diff(np.eye(B.shape[1]),2,axis=0)*.03*abs(y).max()/5; x=lsq_linear(np.vstack([B,L]),np.concatenate([y,np.zeros(len(L))]),bounds=(0,np.inf)).x; return ed,x*1e6,B@x
if __name__=="__main__" and arg[0]=="build":
    M=helpers(); t0=time.time(); out={}
    sys.path.insert(0,REPO+"/closure_2026_11_06/QX8_sparc_exact_field"); import qx8 as Q
    src=open(Q.__file__).read(); a=src.index("def components(q, g, dep):"); b=src.index("def exact_T("); src=src[a:b].replace("return dict(Mg=Mg,","return dict(wts=wts, edges=edges, Mg=Mg,"); assert "wts=wts, edges" in src; exec(src,Q.__dict__); G=Q.A.G; gal=Q.load_sparc(); share=[]
    def tables(R,rings,sg,tail,hz,st,hs,bul):
        s=sgrid(R); T=[disc(M.ringsum(rings,sg,tail),rings[1:-1] if tail is None else rings[1:],rings[-1] if tail is None else rings[-1]+8*tail,"sech2",hz,s)]
        T.append(disc(st[0],st[1],st[2],"exp",hs,s) if st else 0*T[0]); T.append(ball(R,M.shells(R,bul,G),s) if np.any(bul>0) else 0*T[0]); return s,np.array(T)
    for i,q in enumerate(gal):
        R=q["R"]; g=Q.grid_for(q,Q.GRID); dep=Q.Dep(g); c=Q.components(q,g,dep); ed=c["edges"]; sg=c["wts"]/(np.pi*(ed[1:]**2-ed[:-1]**2)); vg=c["v2"]["gas"]; Rd=max(q["meta"]["Rdisk"],.05)
        if q["name"]=="UGC02953": ed,sg,vg=repaired(Q,q,g,dep)
        s,T=tables(R,ed,sg,None,Q.ZG,M.star(R,np.asarray(q["SBd"],float)*1e6,Rd,6),c["zd"],np.asarray(q["Vbul"],float)**2)
        for p in (1,0):
            for ft,av in Q.FOOT.items():
                a0=Q.A.a0_kpc(av); E=[]; LCUT["L"]=float(os.environ.get("CUT_"+ft,"0"))/1e3
                for U in Q.NODES: gN=(vg+U*c["v2"]["disk"]+1.4*U*c["v2"]["bul"])/R; e,ok=ratio(gN,pull(T,[1,U,1.4*U],R,s,G,a0,p),a0); E.append(e); share.append((~ok).sum())
                out[f"{i:03d}|{p}|{ft}"]=np.array(E)
        out[f"{i:03d}|name"]=q["name"]
    np.savez(SC+"/gate.npz",**out); LCUT["L"]=0.; print("gate",len(gal),"galaxies; points without a value",int(np.sum(share)),f"{time.time()-t0:.0f} s",flush=True)
    sys.path.insert(0,SHO+"/SHO23_disc_field_kappa"); import sho23_field as F; G=F.S.G; u=F.used(F.rows()); out={}
    for x in u:
        R=x["R"]; z=np.load(F.TD+"/"+x["name"]+".npz"); ed=np.concatenate([[0],np.sqrt(R[1:]*R[:-1]),[R[-1]]]); h=.5*x["h"]; s,T=tables(R,ed,np.asarray(z["sig"])*1e6,h,.3,M.star(R,np.asarray(x["sb"],float)*1e6,x["Rd"],8),.196*x["Rd"]**.633,np.asarray(x["b"],float))
        for p in (1,0):
            E=np.full((5,5,len(R)),np.nan)
            for j,U in enumerate(F.UN):
                gN=(x["g"]+U*x["d"]+1.4*U*x["b"])/R
                for k,a in enumerate(F.AN): a0=a/F.S.ACC; e,ok=ratio(gN,pull(T,[1,U,1.4*U],R,s,G,a0,p),a0); E[j,k]=np.where(ok,e,np.nan)
            out[f"{x['name']}|{p}"]=E
    np.savez(SC+"/like.npz",**out); print("like",len(u),"galaxies",f"{time.time()-t0:.0f} s",flush=True)
if __name__=="__main__" and arg[0]=="gate":
    sys.path.insert(0,REPO+"/closure_2026_12_05/FCG1_frame_convention_sparc_group_members"); import pd1_lib as L; Q=L.Q8; O=open(HERE+"/syn20_gate"+os.environ.get("SYN20_TAG","")+".out","w"); bad=0
    def P(*x): print(*x,flush=True); print(*x,file=O,flush=True)
    LINE=dict(canonical=(.06605,.04751),alt=(.06583,.04260)); lU,lN=np.log(Q.UPS),np.log(Q.NODES); keep,ALL=L.PRE,L.GALS; n=len(ALL); bi=[i for i,q in enumerate(ALL) if q["name"]=="UGC02953"][0]; Z=np.load(SC+"/gate.npz"); assert all(str(Z[f"{i:03d}|name"])==ALL[i]["name"] for i in range(n))
    up=lambda get:{ft:[np.array([np.interp(lU,lN,get(i,ft)[:,j]) for j in range(get(i,ft).shape[1])]) for i in range(n)] for ft in L.FOOTS}; sets={"power 1, THIS LAW":up(lambda i,ft:Z[f"{i:03d}|1|{ft}"]),"power 0, every peak counts fully":up(lambda i,ft:Z[f"{i:03d}|0|{ft}"])}; zero={ft:[0*t for t in sets["power 1, THIS LAW"][ft]] for ft in L.FOOTS}
    s18=os.environ.get("SYN18_SCRATCH","")
    for f in (1,2):
        if os.path.exists(f"{s18}/fix{f}_{bi:03d}.npz"): D=[np.load(f"{s18}/gate{f}_{i:03d}.npz" if i!=bi else f"{s18}/fix{f}_{bi:03d}.npz") for i in range(n)]; sets[f"SYN18's form Q, filter {f}, galaxy repaired"]=up(lambda i,ft:D[i][ft])
    P(f"SYN20 P4, gate G10a, the record's grader (PD1 sparc()) with its disc correction replaced. {n} galaxies, UGC02953 with repaired gas; 'without it' leaves that galaxy out")
    for ft in L.FOOTS:
        T=L.share_table(L.footing_bg(ft),L.A0[ft],0.)
        for nm,pre in [("the action's own disc field (as stored)",keep),("round relation",zero)]+list(sets.items()):
            L.PRE=pre; L.GALS=ALL; s=L.sparc(ft,L.A0[ft],T); L.PRE={ft:[t for i,t in enumerate(pre[ft]) if i!=bi]}; L.GALS=[q for i,q in enumerate(ALL) if i!=bi]; b=L.sparc(ft,L.A0[ft],T); a=s["all"]; m=s["massive"]
            P(f"   {ft:9s} {nm:44s} rms {a['rms']:.4f} mean {a['mean']:+.4f} | massive rms {m['rms']:.4f} mean {m['mean']:+.4f} | without it: rms {b['all']['rms']:.4f}, massive {b['massive']['rms']:.4f}")
            if nm[:3]=="the": ok=abs(a["rms"]-dict(canonical=.0563,alt=.0558)[ft])<5e-4; bad+=not ok; P(("PASS" if ok else "FAIL")+f" {ft}: the grader returns its stored rms")
            if nm[0]=="p" or "SYN18" in nm: ok=a["rms"]<=LINE[ft][0] and m["rms"]<=LINE[ft][1] and abs(a["mean"])<=.05 and abs(m["mean"])<=.05; P(f"WORD {ft} {nm}: {'PASS' if ok else 'FAIL'} (lines {LINE[ft][0]}, {LINE[ft][1]})")
    P("shape of this law's pull over the round relation at mass-to-light 0.6, canonical, median [16, 84] in dex:"); x=np.concatenate([q["R"]/max(q["meta"]["Rdisk"],.05) for q in ALL])
    for p in (1,0): a=np.concatenate([Z[f"{i:03d}|{p}|canonical"][2] for i in range(n)]); P(f"   power {p}: "+"; ".join(f"R/Rd {lo}-{hi}: {np.median(a[k]):+.3f} [{np.percentile(a[k],16):+.3f}, {np.percentile(a[k],84):+.3f}]" for lo,hi in ((0,.5),(.5,1),(1,2),(2,3),(3,5),(5,9)) for k in [(x>=lo)&(x<hi)]))
    sys.exit(bad>0)
if __name__=="__main__" and arg[0]=="like":
    H=SHO+"/SHO39_disc_equation"; sys.path.insert(0,H); import s39_cand as K, s39_fit as F; LN=np.log(10); Z=np.load(SC+"/like.npz"); O=open(HERE+f"/syn20_like{'_'+arg[1] if len(arg)>1 else ''}.out","w"); p=int(arg[1]) if len(arg)>1 else 1
    def tab(x): E=Z[f"{x['n']}|{p}"]; return np.where(np.isfinite(E),E*LN,x["T"])
    print(f"SYN20 P4b, SHO39's likelihood, sets A and B, power {p}; positive = this law fits better (2 ln L)",file=O)
    for z in ("clean","all"):
        for la in ("free","can","alt"):
            r=K.judge(F.names("AB"),z,tab,dict(free=None,can=F.L0,alt=F.LALT)[la]); t=f"   {z:13s} a0 {la:5s} {r['n']} galaxies, {r['pts']} points: over the round relation {r['over_round']:+7.1f} ({r['z_round']:+.1f} errors; {r['round3']:+.1f} without its best three; {r['better']} galaxies better); over the action's own field {r['over_action']:+7.1f} ({r['z_action']:+.1f} errors; {r['action3']:+.1f})"; print(t,flush=True); print(t,file=O,flush=True)
