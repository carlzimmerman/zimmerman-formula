#!/usr/bin/env python3
"""CLD06 step 1: reads the vector figures of the KiDS paper (arXiv 2402.08456 v1, on disk). (a) relative difference points HSC / DES against KiDS, (b) posteriors of the three
count-rate relations: marginals and pairwise covariances from the contour paths.   python3 -I cld06_fig.py -> fig_part1.json (the shear points of the two shared-cluster figures; the contours are read by cld06_post.py).   kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, re
import numpy as np, fitz
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); IMG = os.path.join(REPO, "_external_data", "ocs1", "src_2402.08456", "Images"); L = []; RES = {}
def P(s=""): print(s, flush=True); L.append(s)
col = lambda c: None if c is None else tuple(round(float(x), 2) for x in c)
def ticks(pg, axis):
    """tick label words -> value, position of its centre"""
    return [(float(w[4]), (w[0] + w[2]) / 2, (w[1] + w[3]) / 2) for w in pg.get_text("words") if re.fullmatch(r"\d+\.\d+", w[4])]
def means(name):
    pg = fitz.open(os.path.join(IMG, name))[0]; D = pg.get_drawings(); C3 = [(0.12, 0.47, 0.71), (1.0, 0.5, 0.05), (0.17, 0.63, 0.17)]
    xt = sorted({round(d["items"][0][1].x, 2) for d in D if d["type"] == "fs" and len(d["items"]) == 1 and abs(d["items"][0][1].x - d["items"][0][2].x) < .01 and abs(d["items"][0][1].y - 252.0) < .5}); yt = sorted({round(d["items"][0][1].y, 2) for d in D if d["type"] == "fs" and len(d["items"]) == 1 and abs(d["items"][0][1].y - d["items"][0][2].y) < .01 and abs(d["items"][0][1].x - 54.0) < .5}, reverse=True)
    T = ticks(pg, 0); xv = sorted(v for v, x, y in T if y > 255); yl = sorted([(y, v) for v, x, y in T if x < 54], reverse=True); ax = np.polyfit(xt, xv, 1); zero = [d["items"][0][1].y for d in D if col(d.get("color")) == (0.5, 0.5, 0.5)][0]; step = abs(np.diff(yt)).mean(); unit = 0.5 / step; o = {}
    for b, c in zip((3, 4, 5), C3):
        v = [d["items"][0] for d in D if d["type"] == "s" and col(d.get("color")) == c and len(d["items"]) == 1 and abs(d["items"][0][1].x - d["items"][0][2].x) < .01]; v = [q for q in v if not (q[1].x > 316 and abs(abs(q[1].y - q[2].y) - 10) < .05)]; o[b] = [[float(np.polyval(ax, q[1].x)), float((zero - (q[1].y + q[2].y) / 2) * unit), float(abs(q[1].y - q[2].y) / 2 * unit)] for q in v][:6]
    return o, [w[4] for w in pg.get_text("words") if not re.fullmatch(r"[\d.]+", w[4])]
for tag, f, want in (("HSC", "comp_KiDS_HSC_means.pdf", (.212, .082)), ("DES", "comp_KiDS_DES_means.pdf", (-.117, .066))):
    o, words = means(f); A = np.array([o[b] for b in (3, 4, 5)]); y, e = A[..., 1], A[..., 2]; w = 1 / e ** 2; iv, sv = float((w * y).sum() / w.sum()), float(w.sum() ** -.5); pl = float(y.mean()); wr = A[..., 0] * w; m2 = float((wr * y).sum() / wr.sum())
    P(f"{tag} against KiDS ({' '.join(words)[:70]}): 18 points; inverse-variance mean {iv:+.3f} +- {sv:.3f}, plain mean {pl:+.3f}; printed {want[0]:+.3f} +- {want[1]:.3f}")
    P("   by KiDS bin: " + ", ".join(f"{b}: {float((w[i] * y[i]).sum() / w[i].sum()):+.3f} +- {float(w[i].sum() ** -.5):.3f}" for i, b in enumerate((3, 4, 5))) + " | by radius (Mpc/h " + " ".join(f"{x:.2f}" for x in A[0, :, 0]) + "): " + ", ".join(f"{float((w[:, j] * y[:, j]).sum() / w[:, j].sum()):+.2f} +- {float(w[:, j].sum() ** -.5):.2f}" for j in range(6)))
    RES[tag] = dict(points={b: o[b] for b in o}, iv=[iv, sv], plain=pl, printed=want, label=" ".join(words)[:120])
# ---------------- posteriors
pg = fitz.open(os.path.join(IMG, "SR_posterior_all.pdf"))[0]; D = pg.get_drawings(); BOX = sorted({tuple(round(v, 1) for v in d["items"][0][1]) for d in D if d["type"] == "f" and len(d["items"]) == 1 and d["items"][0][0] == "re" and col(d.get("fill")) == (1.0, 1.0, 1.0)}, key=lambda r: (r[1], r[0])); RES["boxes"] = BOX; P(f"\nposterior figure: {len(BOX)} panels")
json.dump(RES, open(os.path.join(HERE, "fig_part1.json"), "w"), indent=1)
W = [(w[4], round(w[0], 1), round(w[1], 1), round(w[2], 1), round(w[3], 1)) for w in pg.get_text("words")]
if __name__ == "__main__":
    for b in BOX: print("box", b)
    print(W[:60])
