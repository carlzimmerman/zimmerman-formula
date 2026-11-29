#!/usr/bin/env python3
"""OCS1 read-out of the independent stacks from the papers' vector figures (tools/pdfvec.py). Writes data_D1_*.csv, data_D2.csv, extract.json.
Values in the papers' own units (comoving R [h^-1 Mpc], Delta Sigma [h M_sun pc^-2], h = 0.70). Error = upper half of the drawn bar (linear)."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "tools")); import pdfvec as P
EXT = os.path.join(os.path.dirname(os.path.dirname(HERE)), "_external_data", "ocs1")
OUT = {}
def read(f, page, xt, yt, fill, color, clip, legend_y=None, nitems=None, kind=None):
    X = P.LogAxis(*zip(*xt)); Y = P.LogAxis(*zip(*yt))
    ms = [m for m in P.markers(f, page, fill=fill, nitems=nitems, kind=kind, clip=clip) if legend_y is None or abs(m[1] - legend_y) > 3]
    bs = P.vbars(f, page, color=color)
    rows = []
    for m in ms:
        b = [q for q in bs if abs(q[0] - m[0]) < 0.05 and q[1] - 1 <= m[1] <= q[2] + 1]
        if not b: continue
        b = min(b, key=lambda q: q[2] - q[1]); d = float(Y(m[1])); up = float(Y(b[1])) - d
        rows.append((float(X(m[0])), d, up, b[2] >= clip[3] - 1))
    return rows, dict(xres=X.res, yres=Y.res, n=len(rows))
# D1: ACT x HSC-Y3, Fig. 7, upper panels (y 70-370); major ticks: x 0.1, 1, 10, 100; y 0.1 ... 1000
f1 = os.path.join(EXT, "src_2407.08201", "fig7.pdf"); yt = [(336.53, 0.1), (269.92, 1), (203.32, 10), (136.71, 100), (70.11, 1000)]
for k, (x0, col) in enumerate([(119.63, (0.22, 0.49, 0.72)), (680.70, (1.0, 0.5, 0.0)), (1241.76, (0.3, 0.69, 0.29))]):
    xt = [(x0 + 152.0 * i, 10.0 ** (i - 1)) for i in range(4)]
    rows, cal = read(f1, 0, xt, yt, col, col, clip=(x0 - 10, 60, x0 + 470, 371.35), legend_y=97.6)
    OUT[f"D1_z{k + 1}"] = dict(cal=cal, rows=rows)
    np.savetxt(os.path.join(HERE, f"data_D1_z{k + 1}.csv"), np.array([r[:3] + (int(r[3]),) for r in rows]), delimiter=",", header="R_com_hinvMpc,DeltaSigma_com_hMsun_pc2,sigma_up,lower_bar_clipped", fmt="%.6g")
# D2: Planck x HSC-Y3, stacked_model_fit.pdf; axes window x 74.26-501.12, y 17.28-317.4; legend marker at y 50.6
f2 = os.path.join(EXT, "src_2606.17984", "figures", "stacked_model_fit.pdf")
rows, cal = read(f2, 0, [(201.04, 1.0), (479.10, 10.0)], [(260.10, 1.0), (166.04, 10.0), (71.99, 100.0)], (0, 0, 0), (0, 0, 0), clip=(74.26, 17.28, 501.12, 317.4), legend_y=50.63, nitems=8, kind="c")
OUT["D2"] = dict(cal=cal, rows=rows)
np.savetxt(os.path.join(HERE, "data_D2.csv"), np.array([r[:3] + (int(r[3]),) for r in rows]), delimiter=",", header="R_com_hinvMpc,DeltaSigma_com_hMsun_pc2,sigma_up,lower_bar_clipped", fmt="%.6g")
json.dump(OUT, open(os.path.join(HERE, "extract.json"), "w"), indent=1)
for k, v in OUT.items():
    print(k, "n", v["cal"]["n"], "cal res (dex) x %.1e y %.1e" % (v["cal"]["xres"], v["cal"]["yres"]))
    for r in v["rows"]: print("   R %.3f  DS %.3f +- %.3f%s" % (r[0], r[1], r[2], "  (lower bar clipped)" if r[3] else ""))
