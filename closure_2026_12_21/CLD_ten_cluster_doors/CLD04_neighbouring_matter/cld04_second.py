#!/usr/bin/env python3
"""CLD04 second route (PLAN.md section 8): the headline shifts by own code. No colossus, no ESH1 text: Eisenstein-Hu 1998 spectrum, growth integral, sigma(M), Tinker 2010 formula, J2 integral for the term,
own projection of form B's stored total profiles, own lens weights and stacking.     python3 -I cld04_second.py   -> second.json, cld04_second.out     kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.special import jv
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); SCR = os.environ.get("CLD04_SCRATCH", "/tmp/cld04"); ESH = os.path.join(REPO, "closure_2026_11_19", "ESH1_erass1_independent_shear_outer"); tz = np.trapz; OUT = []
def P(s): print(s, flush=True); OUT.append(s)
OM, OB, NSP, S8, TC = .3, .048, .96, .81, 2.7255; RC0 = 2.77536627e11     # h^2 M_sun / Mpc^3
def eh98(k, h):
    """Eisenstein and Hu 1998 transfer function with wiggles, k in h / Mpc"""
    k = k * h; om, ob = OM * h * h, OB * h * h; fb = ob / om; fc = 1 - fb; t = TC / 2.7; zeq = 2.5e4 * om * t ** -4; keq = .0746 * om * t ** -2; b1 = .313 * om ** -.419 * (1 + .607 * om ** .674); b2 = .238 * om ** .223; zd = 1291 * om ** .251 / (1 + .659 * om ** .828) * (1 + b1 * ob ** b2)
    Rf = lambda z: 31.5 * ob * t ** -4 * 1000 / z; Rd, Re = Rf(zd), Rf(zeq); s = 2 / (3 * keq) * math.sqrt(6 / Re) * math.log((math.sqrt(1 + Rd) + math.sqrt(Rd + Re)) / (1 + math.sqrt(Re))); ks = 1.6 * ob ** .52 * om ** .73 * (1 + (10.4 * om) ** -.95); q = k / (13.41 * keq)
    a1 = (46.9 * om) ** .67 * (1 + (32.1 * om) ** -.532); a2 = (12 * om) ** .424 * (1 + (45 * om) ** -.582); ac = a1 ** -fb * a2 ** -fb ** 3; bb1 = .944 / (1 + (458 * om) ** -.708); bb2 = (.395 * om) ** -.0266; bc = 1 / (1 + bb1 * (fc ** bb2 - 1))
    def T0(a, b): C = 14.2 / a + 386 / (1 + 69.9 * q ** 1.08); L = np.log(math.e + 1.8 * b * q); return L / (L + C * q * q)
    f = 1 / (1 + (k * s / 5.4) ** 4); Tc = f * T0(1, bc) + (1 - f) * T0(ac, bc); y = (1 + zeq) / (1 + zd); G = y * (-6 * math.sqrt(1 + y) + (2 + 3 * y) * math.log((math.sqrt(1 + y) + 1) / (math.sqrt(1 + y) - 1))); ab = 2.07 * keq * s * (1 + Rd) ** -.75 * G; be = .5 + fb + (3 - 2 * fb) * math.sqrt((17.2 * om) ** 2 + 1); bn = 8.41 * om ** .435; st = s / (1 + (bn / (k * s)) ** 3) ** (1 / 3)
    j0 = np.sinc(k * st / math.pi); Tb = (T0(1, 1) / (1 + (k * s / 5.2) ** 2) + ab / (1 + (be / (k * s)) ** 3) * np.exp(-(k / ks) ** 1.4)) * j0; return fb * Tb + fc * Tc
E_ = lambda a: np.sqrt(OM / a ** 3 + 1 - OM)
def growth(z): g = lambda a: E_(a) * tz(1 / (np.linspace(1e-6, a, 20001) * E_(np.linspace(1e-6, a, 20001))) ** 3, np.linspace(1e-6, a, 20001)); return g(1 / (1 + z)) / g(1.)
K = np.geomspace(1e-5, 200, 60000); W3 = lambda x: 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
class Lin:
    def __init__(s, h): s.h = h; p = K ** NSP * eh98(K, h) ** 2; s.P = p * S8 ** 2 / tz(p * W3(K * 8) ** 2 * K ** 3 / (2 * math.pi ** 2), np.log(K)); s.lM = np.linspace(12.5, 16, 60); s.sg = np.array([math.sqrt(tz(s.P * W3(K * (3 * 10 ** m / (4 * math.pi * RC0 * OM)) ** (1 / 3)) ** 2 * K ** 3 / (2 * math.pi ** 2), np.log(K))) for m in s.lM]); s.D = {}
    def d(s, z): return s.D.setdefault(round(z, 4), growth(z))
    def bias(s, M, z): nu = 1.686 / (np.interp(math.log10(M * s.h), s.lM, s.sg) * s.d(z)); y = math.log10(200); e = math.exp(-(4 / y) ** 4); A, a, B, b, C, c = 1 + .24 * y * e, .44 * y - .88, .183, 1.5, .019 + .107 * y + .19 * e, 2.4; return 1 - A * nu ** a / (nu ** a + 1.686 ** a) + B * nu ** b + C * nu ** c
    def ds(s, R, z): return np.array([tz(K ** 2 * s.P * jv(2, K * x * (1 + z) * s.h) * np.exp(-(K * .02) ** 2), np.log(K)) for x in np.atleast_1d(R)]) / (2 * math.pi) * RC0 * OM * s.d(z) ** 2 * s.h * (1 + z) ** 2 / 1e12
def m200m(r, M, z, h): th = 200 * OM * RC0 * h * h * (1 + z) ** 3 * 4 / 3 * math.pi; f = M / (th * r ** 3); i = np.where(f > 1)[0].max(); x = r[i] * (r[i + 1] / r[i]) ** (math.log(f[i]) / math.log(f[i] / f[i + 1])); return th * x ** 3
def halo(r, M, R):
    """Delta Sigma and Sigma from the cumulative mass: projected mass inside R minus the local column"""
    rm = np.sqrt(r[1:] * r[:-1]); dM = np.maximum(np.diff(M), 0); rho = dM / (4 / 3 * math.pi * np.diff(r ** 3)); o, s = [], []
    for x in np.atleast_1d(R): u = rm > x; cyl = np.interp(x, r, M) + (dM[u] * (1 - np.sqrt(1 - (x / rm[u]) ** 2))).sum(); l = np.geomspace(1e-4, r[-1], 4000); S = 2 * tz(np.interp(np.sqrt(x * x + l * l), rm, rho, right=0) * l, np.log(l)); o.append(cyl / (math.pi * x * x) - S); s.append(S)
    return np.array(o) / 1e12, np.array(s) / 1e12
RES = {}
for h in (.672, .686):
    L = Lin(h); t = L.bias(10 ** 14.546, .3) * L.ds([1.42, 2, 3], .3); P(f"h {h}: own spectrum, heavy third's median: b {L.bias(10 ** 14.546, .3):.3f}, term {t.round(3).tolist()}")
    # ---- KiDS outer heavy: bins 6 and 7, own projection at the bin centres, weights W of the measurement, no miscentring, no reduced-shear factor
    X = np.load(os.path.join(SCR, "kids_base.sum.npz")); j = 0 if h == .672 else 1; r = X["r"]; T3 = np.where(X["T3M"] == 2)[0]; a = b = 0; zg = np.linspace(.03, 1.3, 40); tab = np.array([L.ds(X["RC"][6:8], z) for z in zg]); bd = 0
    for i in T3: z = float(X["z"][j, i]); M = X["M"][j, i].astype(float); w = X["W"][j, i, 6:8]; bb = L.bias(m200m(r, M, z, h), z); bd = max(bd, abs(bb / X["b"][j, i] - 1)); a += (w * halo(r, M, X["RC"][6:8])[0]).sum(); b += (w * bb * np.array([np.interp(z, zg, tab[:, q]) for q in (0, 1)])).sum()
    dk = -math.log10(1 + b / a); ref = -math.log10(1 + (X["W"] * X["fr"] * X["add"])[j, T3, 6:8].sum() / (X["W"] * X["fr"] * X["Pp"])[j, T3, 6:8].sum())
    # ---- HSC outer: own lens weights, own stack
    DX = json.load(open(os.path.join(ESH, "esh1_extracted.json"))); CL = {c["name"]: c for c in json.load(open(os.path.join(ESH, "esh1_clusters.json")))["clusters"]}; Y = np.load(os.path.join(SCR, f"hsc_prof_{h}.npz")); ag = np.linspace(0, 4, 4001); chi = np.r_[0, np.cumsum(.5 * (1 / E_(1 / (1 + ag[1:])) + 1 / E_(1 / (1 + ag[:-1]))) * np.diff(ag))] * 2997.92458 / .7; zs = np.linspace(.01, 4, 400); nz = zs ** 2 * np.exp(-(zs / .6) ** 1.5); num = den = 0
    def lw(zl): m = zs > zl + .2; cl, cs = np.interp(zl, ag, chi), np.interp(zs[m], ag, chi); s = 4 * math.pi * 6.674e-11 / 2.998e8 ** 2 * cl / (1 + zl) * (cs - cl) / cs * 3.0857e22 * 1.989e30 / 3.0857e16 ** 2; nb = tz(nz * m, zs); Lz = tz(nz[m] * s, zs[m]) / nb; return Lz, nb * Lz ** 2 / (cl / (1 + zl)) ** 2
    for bn, lo, hi in (("H_z1", .1, .2), ("H_z2", .2, .4), ("H_z3", .4, 9)):
        rows = [q for q in DX[bn] if 1.9 <= q["r"] <= 3.05]; R = np.array([q["r"] for q in rows]); d = np.array([q["ds"] for q in rows]); s = np.array([q["sig_up"] if q.get("clipped_low") else .5 * (q["sig_up"] + q["sig_dn"]) for q in rows]); w = 1 / s ** 2; A = B = W = 0
        for n, M, zc, q in zip(Y["name"], Y["M"], Y["z"], Y["q"]):
            c = CL[str(n)]
            if not lo < c["z"] <= hi: continue
            Lz, wt = lw(c["z"]); ds, S = halo(Y["r"], M, q * R); T = L.bias(m200m(Y["r"], M, zc, h), zc) * L.ds(q * R, zc); A = A + wt * q * ds / (1 - Lz * q * S); B = B + wt * q * (ds + T) / (1 - Lz * q * S)
        dd = -math.log10((w * B).sum() / (w * A).sum()); sL = math.sqrt(1 / w.sum()) / ((w * d).sum() / w.sum()) / math.log(10); num += dd / sL ** 2; den += 1 / sL ** 2
    H = json.load(open(os.path.join(HERE, f"hsc_{h}.json"))); hr = H["formb|canonical|sum"]["out"][0] - H["formb|canonical|off"]["out"][0]; RES[str(h)] = dict(kids=[dk, ref], hsc=[num / den, hr], bias_max=float(bd))
    P(f"   KiDS outer heavy {dk:+.4f} against {ref:+.4f}; HSC outer {num / den:+.4f} against {hr:+.4f}; bias, largest difference {bd:.3f}: {'PASS' if max(abs(dk - ref), abs(num / den - hr)) <= .003 else 'FAIL'}")
json.dump(RES, open(os.path.join(HERE, "second.json"), "w"), indent=1); open(os.path.join(HERE, "cld04_second.out"), "w").write("\n".join(OUT) + "\n")
