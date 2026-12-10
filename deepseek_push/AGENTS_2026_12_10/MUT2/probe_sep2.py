import os, sys, math, json
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,"..","..",".."))
sys.path.insert(0, os.path.join(REPO,"deepseek_push","AGENTS_2026_12_10","TWOKEY"))
import twokey_cells as TC, twokey_common as C
cells=TC.Cells(arm=False, verbose=False); G,MSUN=TC.G,TC.MSUN
def W(Sh,Ss): return TC.g10c_words(Sh,Ss,cells.hud,cells.sp,cells.faint_idx,cells.gas_idx)
rows=cells.hud+cells.sp
for x in rows: x["Mstar"]=x["gself"]*x["R"]**2/(G*MSUN)
# projections
print("== separability in (log qcos, log Mstar) at L1 ==")
for lev in ("L1","L2"):
    qh=np.log10(np.array([0.015*x["q"]*(x["R"]/x["R_"+lev])**2 for x in cells.hud]))
    qs=np.log10(np.array([0.015*x["q"]*(x["R"]/x["R_"+lev])**2 for x in cells.sp]))
    mh=np.log10([x["Mstar"] for x in cells.hud]); ms=np.log10([x["Mstar"] for x in cells.sp])
    # best linear cut a*u+b*m > c that excludes HUDs and keeps SPARC
    best=None
    for a in np.arange(-3,3.01,0.25):
        for b in np.arange(-3,3.01,0.25):
            th=a*qh+b*mh; ts=a*qs+b*ms
            for c in np.quantile(th,np.arange(0.3,0.95,0.02)):
                Sh=(th>c).astype(float); Ss=(ts>c).astype(float)
                w=W(Sh,Ss); key=(w["n_words"],-abs(w["hud_med"]+0.1))
                if best is None or key>best[0]: best=(key,a,b,c,w)
    print(lev,"best linear cut",best[0][0],"a %.2f b %.2f c %.2f"%(best[1],best[2],best[3]),
          "hud %+.3f rms %.4f"%(best[4]["hud_med"],best[4]["rms"]),best[4]["words"])
print("== smooth 2-D notch, joint L1+L2 ==")
# S=1-exp(-((u-u0)/wu)^2-((w-w0)/ww)^2), w=log xB with xB=r/(L M^gam)
for gam in (-1/3,0.0,1/3):
  for Lpc in (1e3,1.18e4,1e5):
    L=Lpc*3.0856775814913673e16
    best_joint=None
    for u0 in np.arange(-3.2,-0.8,0.2):
      for wu in (0.15,0.2,0.3,0.4,0.5):
        for w0 in np.arange(-2,4.01,0.5):
          for ww in (0.2,0.3,0.4,0.6,0.9):
            tot=0; det=[]
            for lev in ("L1","L2"):
                qh=np.array([0.015*x["q"]*(x["R"]/x["R_"+lev])**2 for x in cells.hud])
                qs=np.array([0.015*x["q"]*(x["R"]/x["R_"+lev])**2 for x in cells.sp])
                wh=np.log10(np.array([x["R_"+lev]/(L*x["Mstar"]**gam) for x in cells.hud]))
                ws=np.log10(np.array([x["R_"+lev]/(L*x["Mstar"]**gam) for x in cells.sp]))
                uh,us=np.log10(qh),np.log10(qs)
                Sh=np.clip(1-np.exp(-((uh-u0)/wu)**2-((wh-w0)/ww)**2),0,1)
                Ss=np.clip(1-np.exp(-((us-u0)/wu)**2-((ws-w0)/ww)**2),0,1)
                w=W(Sh,Ss); tot+=w["n_words"]; det.append(w)
            key=(tot, min(d[0] for d in [0,0]) if False else det[0]["n_words"]+det[1]["n_words"],
                 -abs(det[0]["hud_med"]+0.1)-abs(det[1]["hud_med"]+0.1))
            if best_joint is None or key>best_joint[0]: best_joint=(key,(u0,wu,w0,ww),det)
    if best_joint[0][0]>=9:
        print("gam %+0.3f L %.3g pc: joint %d/10  u0 %.2f wu %.2f w0 %.2f ww %.2f "%(gam,Lpc,best_joint[0][0],*best_joint[1]),
              ["%s %d/5 hud %+.3f rms %.4f"%(lev,d["n_words"],d["hud_med"],d["rms"]) for lev,d in zip(("L1","L2"),best_joint[2])])
