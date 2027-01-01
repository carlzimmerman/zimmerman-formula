#!/usr/bin/env python3
"""LBL1, the known answers K1 to K3 of the frozen page. python3 -B checks.py (about a minute). K4 is in grade.py, from the graded runs."""
import os, sys, shutil
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "..", "_external_data", "lbl1"); sys.path[:0] = [HERE, OUT]
import second_copy_for_timing as S, lbl1 as L     # the first is a plain copy of the record's second.py
rec = open(os.path.join(HERE, "..", "..", "closure_2026_12_29", "LTF1_the_final_check", "second.py")).read()
print("the copy of the record's program is the record's text:", rec == open(os.path.join(OUT, "second_copy_for_timing.py")).read())
S.SO = os.path.join(OUT, "so"); g = dict(lm=6, nth=16); ok = True
for gal, orb, d in (("1e11", "o1000_150", 102), ("3e10", "round500", 102)):
    a, b = S.Sim("P", gal, orb, 6000, d, grid=g), L.Sim("P", gal, orb, 6000, d, grid=g); a.go(50); b.go(50); q = abs(a.x-b.x).max(), abs(a.v-b.v).max(), int((a.st != b.st).sum()); ok &= q == (0, 0, 0)
    print(f"K1 {gal} {orb}: after 0.2 billion years largest difference in place {q[0]}, in speed {q[1]}, states {q[2]} (broken by then: {int((b.st == 3).sum())})")
print("K1", "HOLDS" if ok else "FAILS"); k2 = k3 = True
for gal in ("1e11", "3e10"):
    s = L.Sim("P", gal, "alone", 10000, 102, grid=g, rule="place_t"); c = slice(s.ns, None); m = s.m[c]; r = np.sqrt(((s.x[c]-s.cen)**2).sum(1)+.09); o = np.argsort(r); R, mm = r[o], m[o]; M = np.cumsum(mm)
    P = L.G*(M/R+np.concatenate([np.cumsum((mm/R)[::-1])[::-1][1:], [0]])); rr = np.geomspace(.3, 3000, 6000); D = L.G*np.interp(rr, R, M, left=0)/rr**2/L.A0; dl = np.log(rr[1]/rr[0])
    Ms, Re = {"3e10": (3e10, 3.), "1e11": (1e11, 5.)}[gal]; al = Re/1.8153; gs = L.G*Ms*np.minimum((rr/(rr+al))**2/(60/61)**2, 1)/(rr*rr*L.A0)     # the smooth law, no bits
    lo_, hi_ = np.zeros_like(gs), 2*gs/(1-L.EPS)+5
    for _ in range(80): md = .5*(lo_+hi_); up = md-md/(1+md)-L.EPS*md > gs; hi_ = np.where(up, md, hi_); lo_ = np.where(up, lo_, md)
    Dl = np.maximum(L.D0, lo_/(1+lo_))+L.EPS*lo_; in_ = gs >= L.E1-(L.D0+L.EPS*L.E1); ed = np.flatnonzero(in_)[-1]; Dl = np.where(in_, Dl, Dl[ed]*(rr[ed]/rr)**2); Ys = np.interp(R, rr, (L.A0*np.array([s.L.fE(z) for z in Dl])*rr*dl)[::-1].cumsum()[::-1])
    wh = lambda f: np.interp(R, rr, (L.A0*f*rr*dl)[::-1].cumsum()[::-1]); Y, W = wh(np.array([s.L.fE(z) for z in D])), wh(np.array([s.L.fbS1(z) for z in D]))
    for lf in (0, 2):
        q = s.local(lf)
        for lo, hi in ((5, 15), (15, 40), (40, 80), (80, 140)):
            k = (R > lo) & (R < hi)
            if k.sum() < 50: continue
            e = [q[z][o][k].mean()/t[k].mean()-1 for z, t in (("P1", P), ("Y1", Y), ("W1", W))]; k2 &= max(map(abs, e)) < .03
            print(f"K2 {gal} {'spheres' if lf == 0 else 'place  '} r {lo:3d}-{hi:3d}: P {e[0]:+.4f}, Y {e[1]:+.4f}, W {e[2]:+.4f} off; Y against the smooth law {q['Y1'][o][k].mean()/Ys[k].mean()-1:+.4f}, the sum over bits against it {Y[k].mean()/Ys[k].mean()-1:+.4f}")
    s = L.Sim("P", gal, "round500", 10000, 102, grid=g, rule="place_t")
    for lf in (0, 2): u = np.linalg.norm(s.local(lf)["u1"]-s.vc, axis=1); k3 &= u.max() < 5; print(f"K3 {gal} moving at {np.linalg.norm(s.vc):.0f} km/s, {'spheres' if lf == 0 else 'place'}: |u - middle's velocity| at the bits, largest {u.max():.2f}, median {np.median(u):.2f} km/s")
print("K2", "HOLDS" if k2 else "FAILS"); print("K3", "HOLDS" if k3 else "FAILS")
