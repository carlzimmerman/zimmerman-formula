"""Is gas share the driver or a passenger? AFTER THE FACT, one program. GSH1's 8,523 FASHI discs, OGW1's fit, size and colour held TOGETHER."""
import sys,os; sys.dont_write_bytecode=True
UP=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for d in ("GSH1_gas_share_of_equal_discs","DSC2_line_width_ladder","DSC1_disc_ladder_fair_halos","APF1_apertif_fresh_outer_speeds"): sys.path.insert(0,os.path.join(UP,d))
import gsh1 as S, numpy as np
L10,G=np.log10,4.30091e-6; rng=np.random.default_rng(5); t=S.sample(); T=dict(np.load(S.B.OUT)); S.K.SKY.update(simba=S.K.Sky("simba"))
key={(round(float(a),6),round(float(b),6),round(float(c),4)):n for n,(a,b,c) in enumerate(zip(T["msS"],T["mhi"]+S.HE,T["D"]))}
j=np.array([key[(round(float(a),6),round(float(b),6),round(float(c),4))] for a,b,c in zip(t["ms"],t["mg"],t["D"])])
Re=T["a50"][j]*t["D"]*1e3/206265; gr=T["gr"][j]; k=np.isfinite(Re)&(Re>0.3)&(Re<40)&np.isfinite(gr)
mb,x,gr=t["mb"][k],t["x"][k],gr[k]; Re=Re[k]; lR=L10(Re); sd=t["ms"][k]-2*lR; lD=L10(t["D"][k]); inc=L10(np.sin(np.radians(S.B2.tilt(T["sba"][j]))))[k]
hs=Re/1.678; RH=10**(0.506*(t["mg"][k]-S.HE)-3.293)/2; hg=0.55*RH/1.678; s,g=10**t["ms"][k],10**t["mg"][k]; r=np.geomspace(.05,80,90); f=lambda h:1-(1+r[None]/h[:,None])*np.exp(-r[None]/h[:,None])
M=s[:,None]*f(hs)+g[:,None]*f(hg); M/=M[:,-1:]; hm=L10(r[(M>=.5).argmax(1)]); n=len(mb); print("discs",n,flush=True)
def fit(y,cols,w0=None):
    b=np.floor((mb-9)/.25).astype(int); w0=np.ones(n) if w0 is None else w0; w=w0.copy()
    for _ in range(20):
        c=np.maximum(np.bincount(b,w),1e-12); q=lambda a:a-(np.bincount(b,w*a)/c)[b]; A=np.stack([q(z) for z in (*cols,mb)],1); yy=q(y); p=np.linalg.solve((A.T*w)@A,(A.T*w)@yy); e=yy-A@p; sc=1.4826*np.median(abs(e)); w=w0*np.minimum(1,1.5*sc/np.maximum(abs(e),1e-9))
    return p[:len(cols)]
C={"gas share alone":(x,),"+ star size":(x,lR),"+ half-mass size (all)":(x,hm),"+ colour":(x,gr),"+ star size + colour":(x,lR,gr),"+ half-mass size + colour":(x,hm,gr),"+ all: size, colour, star density":(x,hm,gr,sd),"+ size, colour, distance, tilt":(x,hm,gr,lD,inc)}
A0=S.P.A0; print("--- controls (planted effects, scatter 0.08)")
nz=lambda:rng.normal(0,.08,n)
for lab,y in (("gas share drives, -0.063",-.063*x),("size -0.10 and colour +0.20 drive",-.10*hm+.20*gr)):
    print(f"  {lab:36s}: alone {fit(y+nz(),C['gas share alone'])[0]:+.3f}; beside size + colour {fit(y+nz(),C['+ half-mass size + colour'])[0]:+.3f}; same, size and colour blurred (0.08 dex, 0.05 mag) {fit(y+nz(),(x,hm+rng.normal(0,.08,n),gr+rng.normal(0,.05,n)))[0]:+.3f}")
boot=[np.bincount(rng.integers(0,n,n),minlength=n).astype(float) for _ in range(40)]
for nm,mod,a0 in (("LAW canonical","law",A0["canonical"]),("LAW alt","law",A0["alt"]),("MOSTER (halo tied to stars)","moster",None),("SIMBA","simba",None)):
    y=(t["v"]-S.fore(t,mod,a0))[k]; a,b=t["sl"]; e=.12; null={c:[] for c in C}
    for _ in range(8):
        m=dict(t); N=len(a); m["ms"]=t["ms"]+e*e*a+e*rng.normal(size=N); m["mg"]=t["mg"]+t["eg"]**2*b+t["eg"]*rng.normal(size=N); m["sl"]=(np.zeros(N),np.zeros(N)); yy=(S.fore(m,mod,a0,e=1e-6)+rng.normal(0,.08,N)-S.fore(t,mod,a0))[k]
        for c in C: null[c].append(fit(yy,C[c]))
    print(f"--- {nm}  (slopes; chance errors only; false trends taken off)")
    for c in C:
        p=fit(y,C[c])-np.mean(null[c],0); er=np.std([fit(y,C[c],w) for w in boot],0); print(f"  {c:34s} gas share {p[0]:+.3f} +- {er[0]:.3f}"+("   others "+" ".join(f"{u:+.3f}({v:.3f})" for u,v in zip(p[1:],er[1:])) if len(p)>1 else ""),flush=True)
