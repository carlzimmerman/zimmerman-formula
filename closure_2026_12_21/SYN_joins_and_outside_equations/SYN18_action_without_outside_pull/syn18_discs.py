"""SYN18 R4: form Q in the real discs. Builds E = log10(pull of this law / round relation) from matter only; no observed speed is read by 'build'.
python3 -B syn18_discs.py build <gate|like> <part> <parts> [filter]   -> $SYN18_SCRATCH/<kind><filter>_<name>.npz (gate: QX8's own mass model on its five mass-to-light nodes, both footings; like: SHO23's mass model on its 5 x 5 nodes)
python3 -B syn18_discs.py gate [filter]  -> G10a with the record's grader (PD1 sparc(), as copied in FCG1)
python3 -B syn18_discs.py like           -> SHO39's likelihood on its sets A and B together
Information only; kappa = 1/2 FITTED; footings never pooled."""
import os,sys,json,time,numpy as np
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,*[".."]*3)); SC=os.environ.get("SYN18_SCRATCH","/tmp"); arg=sys.argv[1:]; sys.argv=[sys.argv[0]]
from syn18_disc import Matter,Pull,law
SHO=REPO+"/closure_2026_12_21/SHO_shutoff_swing"
def shells(R,V2,G):
    m=np.maximum.accumulate(np.maximum(V2*R/G,0)); rr=np.concatenate([[0],R]); return np.diff(np.concatenate([[0],m]))/(4/3*np.pi*np.diff(rr**3))
def ringsum(ed,sig,tail=None):
    """piecewise constant surface density, with an exponential tail after the last edge if asked"""
    def f(S):
        k=np.searchsorted(ed,S,side="right")-1; v=np.where((k>=0)&(k<len(sig)),sig[np.clip(k,0,len(sig)-1)],0.); return v if tail is None else np.where(S>=ed[-1],sig[-1]*np.exp(-(np.maximum(S-ed[-1],0))/tail),v)
    return f
def star(R,SB,Rd,out):
    ok=SB>0
    if ok.sum()<2: return None
    lr,ls=R[ok],np.log(SB[ok]); return (lambda S:np.where(S<lr[-1]+out*Rd,np.exp(np.where(S<=lr[-1],np.interp(S,lr,ls),ls[-1]-(S-lr[-1])/Rd)),0.)),list(lr)+[lr[-1]+Rd,lr[-1]+3*Rd],lr[-1]+out*Rd
def build(kind,part,parts,f):
    t0=time.time(); T=0
    if kind=="gate":
        sys.path.insert(0,REPO+"/closure_2026_11_06/QX8_sparc_exact_field"); import qx8 as Q; s=open(Q.__file__).read(); a=s.index("def components(q, g, dep):"); b=s.index("def exact_T("); s=s[a:b].replace("return dict(Mg=Mg,","return dict(wts=wts, edges=edges, Mg=Mg,"); assert "wts=wts, edges" in s; exec(s,Q.__dict__)
        A=Q.A; G4=4*np.pi*A.G; gal=Q.load_sparc()
        for i in range(part,len(gal),parts):
            o=f"{SC}/gate{f}_{i:03d}.npz"
            if os.path.exists(o): continue
            q=gal[i]; R=q["R"]; g=Q.grid_for(q,Q.GRID); c=Q.components(q,g,Q.Dep(g)); Rd=max(q["meta"]["Rdisk"],.05); ed=c["edges"]; P=[(ringsum(ed,G4*c["wts"]/(np.pi*(ed[1:]**2-ed[:-1]**2))),ed[1:-1],ed[-1],"sech2",Q.ZG,0)]; st=star(R,G4*np.asarray(q["SBd"],float)*1e6,Rd,6)
            if st: P.append((st[0],st[1],st[2],"exp",c["zd"],1))
            bl=(R,G4*shells(R,np.asarray(q["Vbul"],float)**2,A.G),2) if np.any(q["Vbul"]>0) else None; pl=Pull(Matter(P,bl),R,f=f); out={}
            for ft,a in Q.FOOT.items():
                a0=A.a0_kpc(a); E=[]
                for U in Q.NODES:
                    gN=(c["v2"]["gas"]+U*c["v2"]["disk"]+1.4*U*c["v2"]["bul"])/R; x=pl.pull([1,U,1.4*U],a0)[0]; ok=(gN>0)&(gN+x>0); E.append(np.where(ok,np.log10(np.where(ok,gN+x,1)/np.where(ok,a0*law(np.maximum(gN,1e-9)/a0),1)),0.))
                out[ft]=np.array(E)
            np.savez(o,name=q["name"],**out); T+=1
    else:
        sys.path.insert(0,SHO+"/SHO23_disc_field_kappa"); import sho23_field as F; G=F.S.G; G4=4*np.pi*G; u=F.used(F.rows())
        for i in range(part,len(u),parts):
            x=u[i]; o=f"{SC}/like{f}_{x['name']}.npz"
            if os.path.exists(o): continue
            R=x["R"]; z=np.load(F.TD+"/"+x["name"]+".npz"); n=len(R); ed=np.concatenate([[0],np.sqrt(R[1:]*R[:-1]),[R[-1]]]); h=.5*x["h"]; P=[(ringsum(ed,G4*z["sig"]*1e6,h),list(ed[1:])+[R[-1]+h,R[-1]+3*h],R[-1]+8*h,"sech2",.3,0)]; st=star(R,G4*np.asarray(x["sb"],float)*1e6,x["Rd"],8)
            if st: P.append((st[0],st[1],st[2],"exp",.196*x["Rd"]**.633,1))
            bl=(R,G4*shells(R,x["b"],G),2) if x["b"].max()>0 else None; pl=Pull(Matter(P,bl),R,f=f); E=np.full((5,5,n),np.nan)
            for j,U in enumerate(F.UN):
                gN=(x["g"]+U*x["d"]+1.4*U*x["b"])/R
                for k,a in enumerate(F.AN): a0=a/F.S.ACC; q=pl.pull([1,U,1.4*U],a0)[0]; ok=(gN>0)&(gN+q>0); E[j,k]=np.where(ok,np.log10(np.where(ok,gN+q,1)/np.where(ok,a0*law(np.maximum(gN,1e-9)/a0),1)),np.nan)
            np.savez(o,E=E); T+=1
    print(kind,f"filter {f} part {part}: {T} galaxies, {time.time()-t0:.0f} s",flush=True)
if __name__=="__main__" and arg[0]=="build": build(arg[1],int(arg[2]),int(arg[3]),int(arg[4]) if len(arg)>4 else 1)
def gate(f):
    sys.path.insert(0,REPO+"/closure_2026_12_05/FCG1_frame_convention_sparc_group_members"); import pd1_lib as L; Q=L.Q8; O=open(HERE+f"/syn18_gate{'' if f==1 else '_filter2'}.out","w"); bad=0
    def P(*x): print(*x,flush=True); print(*x,file=O,flush=True)
    LINE=dict(canonical=(.06605,.04751),alt=(.06583,.04260)); lU,lN=np.log(Q.UPS),np.log(Q.NODES); keep=L.PRE; Z=[np.load(f"{SC}/gate{f}_{i:03d}.npz") for i in range(len(L.GALS))]; assert all(str(z["name"])==q["name"] for z,q in zip(Z,L.GALS))
    P(f"SYN18 R4, gate G10a, filter {f}: the record's grader (PD1 sparc()), its disc correction replaced by this law's. {len(Z)} galaxies")
    new={ft:[np.array([np.interp(lU,lN,z[ft][:,j]) for j in range(z[ft].shape[1])]) for z in Z] for ft in L.FOOTS}; zero={ft:[0*t for t in new[ft]] for ft in L.FOOTS}
    for ft in L.FOOTS:
        T=L.share_table(L.footing_bg(ft),L.A0[ft],0.); r={}
        for nm,pre in (("the action's own disc field (known answer)",keep),("no disc correction (round relation)",zero),("THIS LAW, form Q",new)): L.PRE=pre; r[nm]=(L.sparc(ft,L.A0[ft],T),L.sparc(ft,L.A0[ft],T,trunc=False))
        for nm,(s,b) in r.items(): P(f"   {ft:9s} {nm:42s} rms {s['all']['rms']:.4f} mean {s['all']['mean']:+.4f} | massive rms {s['massive']['rms']:.4f} mean {s['massive']['mean']:+.4f} | without the edge of rule 6: rms {b['all']['rms']:.4f}, massive {b['massive']['rms']:.4f}")
        k=r["the action's own disc field (known answer)"][0]; ok=abs(k["all"]["rms"]-dict(canonical=.0563,alt=.0558)[ft])<5e-4; P(("PASS" if ok else "FAIL")+f" {ft}: the grader returns its stored rms"); bad+=not ok
        s=r["THIS LAW, form Q"][0]; ok=s["all"]["rms"]<=LINE[ft][0] and s["massive"]["rms"]<=LINE[ft][1] and abs(s["all"]["mean"])<=.05 and abs(s["massive"]["mean"])<=.05; P(f"WORD R4 {ft}: {'PASS' if ok else 'FAIL'} (rms {s['all']['rms']:.4f}, line {LINE[ft][0]}; massive {s['massive']['rms']:.4f}, line {LINE[ft][1]})")
    a=np.concatenate([z["canonical"][2] for z in Z]); x=np.concatenate([q["R"]/max(q["meta"]["Rdisk"],.05) for q in L.GALS]); P("   this law's pull over the round relation at mass-to-light 0.6, canonical, median [16, 84] in dex: "+"; ".join(f"R/Rd {lo}-{hi}: {np.median(a[m]):+.3f} [{np.percentile(a[m],16):+.3f}, {np.percentile(a[m],84):+.3f}]" for lo,hi in ((0,.5),(.5,1),(1,2),(2,3),(3,5),(5,9)) for m in [(x>=lo)&(x<hi)]))
    sys.exit(bad>0)
def like(z,la,f=1):
    H=SHO+"/SHO39_disc_equation"; sys.path.insert(0,H); import s39_cand as K, s39_fit as F; LN=np.log(10)
    def tab(x): E=np.load(f"{SC}/like{f}_{x['n']}.npz")["E"]; return np.where(np.isfinite(E),E*LN,x["T"])
    r=K.judge(F.names("AB"),z,tab,dict(free=None,can=F.L0,alt=F.LALT)[la]); s=f"   {z:13s} a0 {la:5s} {r['n']} galaxies, {r['pts']} points: over the round relation {r['over_round']:+7.1f} ({r['z_round']:+.1f} errors; {r['round3']:+.1f} without its best three; {r['better']} galaxies better); over the action's own field {r['over_action']:+7.1f} ({r['z_action']:+.1f} errors; {r['action3']:+.1f}); size of this law's disc effect if free {r['size'][0]:+.2f} +- {r['size'][1]:.2f}"
    json.dump({k:v for k,v in r.items()},open(f"{SC}/likeres{f}_{z.replace(' ','_')}_{la}.json","w"),default=float); print(s,flush=True)
if __name__=="__main__" and arg[0]=="gate": gate(int(arg[1]) if len(arg)>1 else 1)
if __name__=="__main__" and arg[0]=="like": like(arg[1],arg[2],int(arg[3]) if len(arg)>3 else 1)
