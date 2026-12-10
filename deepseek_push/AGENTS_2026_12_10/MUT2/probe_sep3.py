#!/usr/bin/env python3
"""Pre-freeze / post-freeze separability probe (read-only TWOKEY cells): how close a 1-D or
2-D key gets to the five G10c words at the honest L1/L2 keys.  Information only."""
import os, sys, math, json
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,"..","..",".."))
sys.path.insert(0, os.path.join(REPO,"deepseek_push","AGENTS_2026_12_10","TWOKEY"))
import twokey_cells as TC
cells=TC.Cells(arm=False, verbose=False); G,MSUN=TC.G,TC.MSUN
def W(Sh,Ss): return TC.g10c_words(Sh,Ss,cells.hud,cells.sp,cells.faint_idx,cells.gas_idx)
print("== 1-D q_cos cut at each honest key ==")
for lev in ("L1","L2"):
    qh=np.array([0.015*x["q"]*(x["R"]/x["R_"+lev])**2 for x in cells.hud])
    qs=np.array([0.015*x["q"]*(x["R"]/x["R_"+lev])**2 for x in cells.sp])
    print(f"  {lev}: qcos med HUD {np.median(qh):.4g}, SPARC {np.median(qs):.4g}; overlap (HUD 10-90 vs SPARC 10-90) "
          f"[{np.quantile(qh,.1):.3g},{np.quantile(qh,.9):.3g}] vs [{np.quantile(qs,.1):.3g},{np.quantile(qs,.9):.3g}]")
    best=None
    for thr in np.geomspace(min(qh.min(),qs.min())*0.5, max(qh.max(),qs.max())*2, 400):
        Sh=(qh>=thr).astype(float); Ss=(qs>=thr).astype(float)
        w=W(Sh,Ss); key=(w["n_words"], w["hud_med"])
        if best is None or key>best[0]: best=(key,thr,w)
    w=best[2]
    print(f"    best cut {best[1]:.4g}: {w['n_words']}/5 hud {w['hud_med']:+.3f} z {w['z105']:+.1f} rms {w['rms']:.4f} "
          f"words {w['words']}")
print("== 2-D (q_cos, x_B) rectangle notch, coarse ==")
for lev in ("L1","L2"):
    qh=np.array([0.015*x["q"]*(x["R"]/x["R_"+lev])**2 for x in cells.hud])
    qs=np.array([0.015*x["q"]*(x["R"]/x["R_"+lev])**2 for x in cells.sp])
    uh,us=np.log10(qh),np.log10(qs)
    best=None
    for gam in (-1/3,0.0,1/3):
      for Lpc in (1e3,1.18e4,1e5):
        L=Lpc*3.0856775814913673e16
        mh=np.array([x["gself"]*x["R"]**2/(G*MSUN) for x in cells.hud])
        ms=np.array([x["gself"]*x["R"]**2/(G*MSUN) for x in cells.sp])
        wh=np.log10(np.array([x["R_"+lev]/(L*m**gam) for x,m in zip(cells.hud,mh)]))
        ws=np.log10(np.array([x["R_"+lev]/(L*m**gam) for x,m in zip(cells.sp,ms)]))
        for lo_u in np.arange(-3.6,-0.8,0.2):
          for hi_u in (lo_u+0.3,lo_u+0.8,lo_u+1.5):
            for lo_w in np.arange(-2,6,0.5):
              for hi_w in (lo_w+1.0,lo_w+3.0,lo_w+6.0):
                Sh=(~((uh>=lo_u)&(uh<=hi_u)&(wh>=lo_w)&(wh<=hi_w))).astype(float)
                Ss=(~((us>=lo_u)&(us<=hi_u)&(ws>=lo_w)&(ws<=hi_w))).astype(float)
                w=W(Sh,Ss); key=(w["n_words"], w["hud_med"], -w["rms"])
                if best is None or key>best[0]: best=(key,(gam,Lpc,lo_u,hi_u,lo_w,hi_w),w)
    print(f"  {lev}: best {best[2]['n_words']}/5 at gam {best[1][0]:+.2f} L {best[1][1]:.3g} "
          f"u[{best[1][2]:.1f},{best[1][3]:.1f}] w[{best[1][4]:.1f},{best[1][5]:.1f}] "
          f"hud {best[2]['hud_med']:+.3f} rms {best[2]['rms']:.4f} words {best[2]['words']}")
