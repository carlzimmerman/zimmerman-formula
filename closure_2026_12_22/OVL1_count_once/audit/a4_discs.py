"""Audit 4: how firm is STRAINED? The lane's own chain (ovl1_discs.py executed up to its section 5 loop, writes nothing), then own loops: live halo, u = 0 and with u; strongest 1 per cent of forecasts out (SYN14's own check); own halo +-0.1 dex.
nice -n 5 python3 -W ignore -B a4_discs.py"""
import os,sys,io,contextlib,json,math
H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); src=open(os.path.join(L,"ovl1_discs.py")).read(); i=src.index("for f in FEET:\n    J_ = json.load"); sys.argv=["x"]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:i].replace("__file__",repr(os.path.join(L,"ovl1_discs.py"))),"d","exec"),globals())
print("bend found over forecast A, distance of 0.55 in errors z, height of 0.55 in errors h. Live halo only (the kind cases)")
for f in FEET:
    J_=json.load(open(os.path.join(L,f"ovl1_bend_{f}.json")))
    for lab,sh,cut in(("as in the lane",0,0),("strongest 1 per cent out",0,1),("own halo +0.1 dex",.1,0),("own halo +0.1 dex, 1 per cent out",.1,1),("own halo -0.1 dex",-.1,0)):
        o=[]
        for g in(.5,1.):
            rw=sorted([q for q in J_["rows"] if q["g"]==g],key=lambda q:q["cp"]); kp=np.array([q["cp"] for q in rw]); KG=np.stack([kappa_g(f,g,DEX[:,d]+sh) for d in range(ND)],1)
            Ru,Ry=[np.interp(KG,kp,np.array([q[w_][1] for q in rw])) for w_ in("Ru","Ry")]
            for t,D0 in(("u",Ru*FLD[f][:,:,1,0]+Ry*FLD[f][:,:,0,0]),("0",Ry*FLD[f][:,:,0,0])):
                D=D0*Bn[f"{f}|{g}|live"][:,None]; F,s=D.mean(1),D.std(1); k=held_of[f].copy()
                if cut: k&=np.abs(F)<np.percentile(np.abs(F[k]),99)
                A,er,ef,_,_=fit(w,e,F,s,k,400,np.random.default_rng(3)); E=max(er,ef); o.append(((.55-A)/E,.55/E,g,t,A,E))
        m=min(o); print(f"[{f}] {lab:36s}: kindest z {m[0]:.1f} (slope {m[2]}, u {m[3]}; A {m[4]:+.3f} +- {m[5]:.3f}, h {m[1]:.1f}); all four z "+" ".join(f"{q[0]:.1f}" for q in o),flush=True)
