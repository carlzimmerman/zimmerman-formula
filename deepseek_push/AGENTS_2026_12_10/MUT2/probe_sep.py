#!/usr/bin/env python3
"""Probe: can a 2-D (B-key x q_cos) screen separate the 105 HUDs from SPARC at the
like-for-like G10c keys, honestly (correct point-mass tide, T_HOST where a T axis is used)?
Read-only use of TWOKEY's Cells and MASTER_SCREEN's harnesses.  No gate word."""
import os, sys, math, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_10", "TWOKEY"))
import twokey_cells as TC
import twokey_common as C

cells = TC.Cells(arm=False, verbose=False)
G, MSUN = TC.G, TC.MSUN
K = TC.K
A0 = K.A0
G10 = TC.COMMITTED

def words(Sh, Ss, widen=1.0):
    return TC.g10c_words(Sh, Ss, cells.hud, cells.sp, cells.faint_idx, cells.gas_idx, widen)

def stats(name, Sh, Ss):
    w = words(Sh, Ss)
    print("%-46s hud %+.3f z%+6.1f all %+.3f faint %+.3f gas %+.3f rms %.4f  %d/5 %s" %
          (name, w["hud_med"], w["z105"], w["all_med"], w["faint_med"], w["gasrich_med"], w["rms"], w["n_words"],
           "".join("1" if w["words"][k] else "0" for k in ("line105","all","faint","gasrich","rms"))))
    return w

# per-object coordinates at L1/L2: r (m), M_star (Msun), qcos
rows = cells.hud + cells.sp
for x in rows:
    x["Mstar"] = x["gself"] * x["R"]**2 / (G*MSUN)
print("Mstar med HUD %.3g SPARC %.3g" % (np.median([x["Mstar"] for x in cells.hud]), np.median([x["Mstar"] for x in cells.sp])))
print("qcos med HUD %.3g SPARC %.3g" % (np.median([0.015*x["q"]*(x["R"]/x["R_L1"])**2 for x in cells.hud]),
                                          np.median([0.015*x["q"]*(x["R"]/x["R_L1"])**2 for x in cells.sp])))
for lev in ("L1","L2"):
    for gam in (-0.5,-1/3,-1/6,0.0,1/6,1/3,1/2):
        for Lpc in (25, 1e3, 1.18e4, 1e5):
            L = Lpc*3.0856775814913673e16
            xh = np.array([x["R_"+lev]/(L*x["Mstar"]**gam) for x in cells.hud])
            xs = np.array([x["R_"+lev]/(L*x["Mstar"]**gam) for x in cells.sp])
            # a B step: S=1 for x>=thr, 0 below.  Scan thr; SPARC must be on (min xs above
            # thr for the rms word), HUD median off.
            best=None
            for thr in np.geomspace(1e-3*min(xs.min(),xh.min()), 1e3*max(xs.max(),xh.max()), 240):
                Sh=(xh>=thr).astype(float); Ss=(xs>=thr).astype(float)
                w=words(Sh,Ss)
                key=(w["n_words"], -abs(w["hud_med"]+0.1))
                if best is None or key>best[0]: best=(key,thr,w)
            if best[0][0]>=5:
                print("*** %s gam %+0.3f L %.3g pc: 5/5 at thr %.3g" % (lev,gam,Lpc,best[1]))
            elif best[0][0]==4:
                pass
    # best joint 2-D rectangle notch in (log qcos, log x_B): S=0 inside, 1 outside
    print("-- %s: best rectangle notch (u=logqcos, w=log xB), 4 edges, scan coarsely" % lev)
    qh = np.array([0.015*x["q"]*(x["R"]/x["R_"+lev])**2 for x in cells.hud])
    qs = np.array([0.015*x["q"]*(x["R"]/x["R_"+lev])**2 for x in cells.sp])
    uh, us = np.log10(qh), np.log10(qs)
    best=None
    for gam in (-1/3,0.0,1/3):
        for Lpc in (1e3,1.18e4,1e5,1e6):
            L=Lpc*3.0856775814913673e16
            wh=np.log10(np.array([x["R_"+lev]/(L*x["Mstar"]**gam) for x in cells.hud]))
            ws=np.log10(np.array([x["R_"+lev]/(L*x["Mstar"]**gam) for x in cells.sp]))
            for lo_u in np.arange(-4.0,-0.5,0.25):
                for hi_u in np.arange(lo_u+0.1,0.5,0.25):
                    for lo_w in np.arange(-6,6,0.5):
                        for hi_w in (lo_w+0.5, lo_w+1.5, lo_w+3.0):
                            Sh=~((uh>=lo_u)&(uh<=hi_u)&(wh>=lo_w)&(wh<=hi_w))
                            Ss=~((us>=lo_u)&(us<=hi_u)&(ws>=lo_w)&(ws<=hi_w))
                            Sh=Sh.astype(float); Ss=Ss.astype(float)
                            w=words(Sh,Ss)
                            key=(w["n_words"], -abs(w["hud_med"]+0.1), -(w["rms"]))
                            if best is None or key>best[0]: best=(key,(gam,Lpc,lo_u,hi_u,lo_w,hi_w),w)
    print("   best:", best[0][0], "at", best[1])
    stats("   that notch", *[b for b in (None,None)]) if False else None
