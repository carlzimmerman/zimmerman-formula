"""TRN1 part 1, T2: a cold cloud out of round, flow without curl but with spin, settles by touches under its own push. Does it end up turning?
Fields are taken round (pull and push from what lies inside), so a pull never makes or takes spin: every change of spin is an error of the touches, every circulation at the end was made by streams that cross and touch.
python3 -B trn1_meet.py seed -> prints; python3 -B trn1_meet.py all -> trn1_meet.out     Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, subprocess
for k in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); G, KMS = 4.49852e-6, 1.022712; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; CON = 3.15576e16 ** 2 / 3.08568e19
def run(foot, seed, touch=True, N=40000, Mc=6e10, Mb=3e9, T=6., dt=.004):
    rng = np.random.default_rng(seed); a0 = A0[foot] * CON; D0, E0 = .0741, .08
    # an egg of even density, axes 60, 36, 48 kpc, tilted 35 degrees against the flow; flow v = S x with S even-handed (no curl) and small
    x = rng.normal(size=(N, 3)); x *= (rng.random(N) ** (1 / 3) / np.sqrt((x * x).sum(1)))[:, None]; x *= [60, 36, 48]; c, s = np.cos(.61), np.sin(.61); x = x @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1.]])
    S = np.array([[.35, 0, 0], [0, -.35, 0], [0, 0, 0.]]); v = x @ S; m = Mc / N; spin = lambda: m * np.cross(x, v).sum(0)
    def circ(rmin=3., rmax=25.):
        """circulation of the mean flow over 2 pi r v_c, from bits near the plane of the spin; with its chance error"""
        R = np.hypot(x[:, 0], x[:, 1]); k = (R > rmin) & (R < rmax) & (abs(x[:, 2]) < .5 * R); vp = (x[k, 0] * v[k, 1] - x[k, 1] * v[k, 0]) / R[k]; return vp.mean() / KMS, vp.std() / np.sqrt(k.sum()) / KMS, int(k.sum())
    def acc():
        r = np.sqrt((x * x).sum(1)); o = np.argsort(r); M = np.empty(N); M[o] = (np.arange(N) + .5) * m; gc = G * M / (r * r + .04); gb = G * Mb * (1 - (1 + r / 2) * np.exp(-r / 2)) / (r * r + .01); D = np.minimum(gc / a0, .985); h = np.where(D > D0, a0 * D / (1 - D), a0 * E0 * np.minimum(D / D0, 1)); return -x * ((gc + gb - h) / np.maximum(r, .05))[:, None]
    J0, C0 = spin(), circ(); a = acc(); K = 500 * 2.0891e-10 * 200 * KMS; nt = 0
    for i in range(int(T / dt)):
        v += .5 * dt * a; x += dt * v; a = acc(); v += .5 * dt * a
        if not touch: continue
        # touches: cells that follow the crowding (sort along a filling of boxes), neighbours in a box meet; both at (nearly) one place
        r = np.sqrt((x * x).sum(1)); w = np.maximum(.35, .11 * r); w = 2. ** np.round(np.log2(w)); off = rng.random(3); key = np.floor(x / w[:, None] + off).astype(np.int64); code = ((key[:, 0] + 4096) * 8192 + key[:, 1] + 4096) * 8192 + key[:, 2] + 4096 + (np.log2(w).astype(np.int64) + 8) * (1 << 45)
        o = np.lexsort((rng.random(N), code)); q = code[o]; st = np.r_[True, q[1:] != q[:-1]]; first = np.flatnonzero(st); cnt = np.diff(np.r_[first, N]); n = cnt[np.cumsum(st) - 1]; pos = np.arange(N) - first[np.cumsum(st) - 1]; i1 = np.flatnonzero((pos % 2 == 0) & (pos + 1 < n)); p1, p2 = o[i1], o[i1 + 1]
        P = K * (n[i1] - 1) * m / w[p1] ** 3 * dt; hit = rng.random(len(i1)) < P; p1, p2 = p1[hit], p2[hit]; dv = v[p1] - v[p2]; ok = (dv * dv).sum(1) < (900 * KMS) ** 2; dv = .5 * .15 * dv[ok]; v[p1[ok]] -= dv; v[p2[ok]] += dv; nt += ok.sum()
    r = np.sqrt((x * x).sum(1)); J1 = spin(); R = np.hypot(x[:, 0], x[:, 1]); k = r < 25; vr = (x * v).sum(1) / r; f = circ(); vc = np.sqrt(G * (Mb + m * (r < 14).sum()) / 14) / KMS
    return dict(foot=foot, seed=seed, touch=touch, spin0=J0[2], spin1=J1[2], change=np.linalg.norm(J1 - J0) / abs(J0[2]), start=C0, end=f, fall=float(vr[k].std() / KMS), vc=vc, touches=int(nt))
def line(d): return "%-9s seed %d %-10s spin %.4e -> %.4e (changed %.2f %%); mean turning at the start %.2f +- %.2f km/s, at the end %.2f +- %.2f km/s (%.0f errors, %d bits, 3 to 25 kpc), circular speed %.0f; left over in and out %.1f km/s; touches per bit %.0f" % (d["foot"], d["seed"], "touches" if d["touch"] else "no touches", d["spin0"], d["spin1"], 100 * d["change"], *d["start"][:2], *d["end"][:2], abs(d["end"][0]) / d["end"][1], d["end"][2], d["vc"], d["fall"], 2 * d["touches"] / 40000)
if __name__ == "__main__":
    if sys.argv[1] == "all":
        J = [(f, s, t) for f in A0 for s, t in ((1, 1), (2, 1), (1, 0))]; P = [subprocess.Popen(["nice", "-n", "8", sys.executable, "-W", "ignore", "-B", __file__, f, str(s), str(t)], stdout=subprocess.PIPE, text=True) for f, s, t in J]; o = [p.communicate()[0].strip() for p in P]; o = ["T2: AN EGG-SHAPED COLD CLOUD LET GO WITH A FLOW THAT HAS NO CURL (its matrix is the same turned over) BUT HAS SPIN"] + o + ["TRN1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"]; print("\n".join(o)); open(H + "/trn1_meet.out", "w").write("\n".join(o) + "\n")
    else: print(line(run(sys.argv[1], int(sys.argv[2]), sys.argv[3] == "1")), flush=True)
