#!/usr/bin/env python3
"""CGL2 post hoc 2: does the gas that would make the X-ray light also fit the light farther out and the pressure CGL1 read? No word is set. -> cgl2_joint.out, cgl2_joint.json"""
import sys; sys.argv = ["x"]; import os; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); _s = open(os.path.join(HERE, "cgl2_grade.py")).read(); exec(compile(_s[:_s.index("if CONLY:")], "g", "exec"), globals())
G0 = Group("crowded"); G1 = Group("crowded", ring=1); x1, e1 = jk(G1.per(G1.w * G1.x), G1.per(G1.w * G1.e / 135)); SEEN = np.array([11.3, 8.9, 4.9, -.2]); ERR = np.array([4.6, 4.4, 3.5, 2.3]); R = {}
P(f"seen: light at 250 to 500 kpc {x1:.3f} +- {e1:.3f} counts per galaxy and 135 s (places apart); pressure rings {SEEN} +- {ERR} (1e-8 in y, CGL1, all empty places)")
sel = GRP["crowded"][0] & red; w = matched(GRP["crowded"][0] & red, GRP["crowded"][0] & ~red)[0][sel]; H = np.histogram2d(np.clip(z[sel], .1001, .4999), np.clip(mid[sel], 10.9001, 11.2999), bins=[np.arange(.1, .501, .05), np.arange(10.9, 11.301, .1)], weights=w)[0]; H /= H.sum()
def yring(f, foot, edge, T, dy=0):
    o = np.zeros(4)
    for j, lm in enumerate(C1.MB):
        Pe, mg, g, rho = C1.gas(f, 10 ** lm, .89, A0[foot], edge); Pe = Pe if T is None else rho * 1e-3 / (1.17 * 1.67262e-24) * 1e6 * T * 1.602177e-16; Y = C1.ABEL @ Pe; o += sum(H[i, j] * C1.ringmat(zz) @ Y for i, zz in enumerate(C1.ZB))
    return o * 1e8
for foot in A0:
    for T in ((None, .7, 1.4) if foot == "canonical" else (None,)):
        for edge in (250., 400., 700.):
            a = fgas(G0, foot, edge=edge, Tfix=T); t5, t2 = (want(table(foot, .89, edge=edge, Tfix=T, ap=p), mid[G1.k], z[G1.k], G1.w * G1.e)[1] for p in (500., 250.)); r2 = np.interp(a["rest"], FN, t5 - t2) / np.sum(G1.w * G1.e / 135); y = yring(a["f"], foot, edge, T); lo = yring(a["lo"], foot, edge, T); R[f"{foot} {T} {edge:.0f}"] = dict(f=a["f"], lo=a["lo"], hi=a["hi"], ring2=float(r2), y=y.tolist(), y_lo=lo.tolist()); P(f"   [{foot}] gas at {'the law s temperature' if T is None else f'{T} keV'}, edge {edge:.0f}: {t3(a)} star masses -> light at 250 to 500 kpc {r2:.3f} ({(x1 - r2) / e1:+.1f} sigma seen less expected); pressure {np.round(y, 1)}, inner ring {(y[0] - SEEN[0]) / ERR[0]:+.1f} sigma above what is seen (least gas {(lo[0] - SEEN[0]) / ERR[0]:+.1f})")
json.dump(R, open(os.path.join(HERE, "cgl2_joint.json"), "w"), indent=1); open(os.path.join(HERE, "cgl2_joint.out"), "w").write("\n".join(L) + "\nPost hoc; sets no word. Adopts nothing. kappa = 1/2 FITTED. Footings never pooled.\n")
