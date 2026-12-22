#!/usr/bin/env python3
"""NWT32 part C (information only, after WORDS.md is committed): form B, the law alone and the law plus DCS1's halo on this lane's own profile of list V8, harness of G11a (KRR1 through ISO1) with V8's masses and neighbours.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from nwt32_lib import *
import json, math
P = Out("nwt32_c"); P(__doc__.split("\n")[0]); FOOTS = ("canonical", "alt"); LINE = 73.68
# ---- lens file for the harness: harness mass + 0.095 = V8's own mass (its + 0.056 flux scale is already a total-light mass)
l = np.load(os.path.join(C, "lens.npz")); from astropy.io import fits
L = fits.open(os.path.join(DD, "KiDS_DR4_brightsample_LePhare.fits"))[1].data; ur = np.array(L["MAG_ABS_u"], "f8")[l["row"]] - np.array(L["MAG_ABS_r"], "f8")[l["row"]]; typ = (ur > 2).astype(int); med = np.array(L["MASS_MED"], "f8")[l["row"]] + 0.245; g_ = np.isfinite(med) & (med > 7); P(f"V8 mass less (MASS_MED + 0.15 + 0.095): median {np.median((l['lM']-med)[g_]):+.3f} dex; early types {typ.mean():.3f}")
def lensfile(sh, name): lm = l["lM"] - sh; np.savez(os.path.join(C, name), logM=lm, Mgal=10 ** lm * (1 + 10 ** (-0.69 * lm + 6.63)), typ=typ, z=l["z"], ra=l["ra"], dec=l["dec"], chi=l["z"])
lensfile(0.095, "v8_a.npz"); lensfile(0.0, "v8_b.npz")
nb = [np.load(f) for f in sorted(glob.glob(os.path.join(C, "nb_?.npz")))]; old = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_nb_iso.npz"); o = dict(np.load(old)); o["ex230"] = sum(q["ex230"].astype("f8") for q in nb); o["Ng"] = sum(q["Ng"] for q in nb); np.savez(os.path.join(C, "nb_V8.npz"), **o)
# ---- harness
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.py"); src = open(ISO).read(); I = {"__file__": ISO, "__name__": "iso1_lib"}; av = sys.argv; sys.argv = [ISO, "main"]; exec(compile(src[:src.index("# ---------------- reproduction with the old inputs (main mode only)")], ISO, "exec"), I); sys.argv = av; SP = I["SRC_P"]
import re
def harness(lens, nbf, sh):
    if lens:
        a = 'np.load(os.path.join(DATA, "lr_lenses.npz"))'; assert SP.count(a) >= 1; q = SP.replace(a, f"np.load({os.path.join(C, lens)!r})"); e = "EDG = [8.5, 10.3, 10.6, 10.8, 11.0]"; assert e in q; I["SRC_P"] = q.replace(e, f"EDG = [v - {sh} for v in (8.5, 10.3, 10.6, 10.8, 11.0)]")
    else: I["SRC_P"] = SP
    NS = I["build"](nbf, None); assert NS["KA_OK"]; return NS
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; X = 5.41; Gm = 6.6743e-11 * 1.98847e30 / 3.0856775814913673e22 ** 2
def arms(NS):
    mn = lambda y: np.log1p(y) - y / (1 + y); base = NS["M3_formB"]; out = {}
    def m3(kind):
        def f(f_, Mb, z, k=3, sup="R6cX", mult=1.0, t1=False):
            c, R2 = NS["nfw_pars"]((1 + X) * Mb, 0.3); q = lambda r: A0[f_] / Gm * np.asarray(r, float) ** 2; lw = lambda r: 0.5 * Mb + np.sqrt(0.25 * Mb ** 2 + Mb * q(r)); d = lambda r: X * Mb * mn(np.minimum(np.asarray(r, float), R2) * c / R2) / mn(c); return lw if kind == "LAW" else (lambda r: lw(r) + d(r))
        return f
    for a, fn in (("form B", base), ("law alone", m3("LAW")), ("law + DCS1 halo", m3("DB"))):
        NS["M3_formB"] = fn; NS["_cache"].clear()
        for f in FOOTS: out[a, f] = np.asarray(NS["assemble"](NS["components"]("B", f, 3, "central", "R6cX"), a="a1", cF=0.013))
    NS["M3_formB"] = base; NS["_cache"].clear(); return out
N0 = harness(None, old, 0); M0 = arms(N0); GI, IX = N0["GIDX"], np.asarray(N0["ALLIDX"]); COV, DV = np.asarray(N0["COV"]), np.asarray(N0["dvec"]); GR = list(GI)
def grade(m, d, V, fac=1.0):
    iC = np.linalg.inv(V[np.ix_(IX, IX)]) * fac; r = (d - m)[IX]; o = dict(chi2=float(r @ iC @ r)); AA = {}
    for g in (GR[-2], GR[-1]):
        ix = np.asarray(GI[g]); Ci = np.linalg.inv(V[np.ix_(ix, ix)]); w = m[ix] @ Ci @ m[ix]; v = np.zeros(60); v[ix] = Ci @ m[ix] / w; a = float(v @ d); AA[g] = (a, v); o[g] = (float(np.log10(a)) if a > 0 else float("nan"), float((a - 1) * np.sqrt(w)))
    (a, va), (b, vb) = AA[GR[-2]], AA[GR[-1]]; dv = vb / b - va / a; o["slope"] = (float(np.log10(b / a)) if a > 0 and b > 0 else float("nan"), float(np.sqrt(dv @ V @ dv) / math.log(10))); return o
ref = {("form B", "canonical"): 199.1118, ("form B", "alt"): 195.8267, ("law alone", "canonical"): 127.03, ("law alone", "alt"): 95.08, ("law + DCS1 halo", "canonical"): 130.7, ("law + DCS1 halo", "alt"): 149.1}; ok = True
for k, v in ref.items(): c = grade(M0[k], DV, COV)["chi2"]; ok &= abs(c - v) < 0.06; P(f"  known grade {k[0]:16s} {k[1]:9s} {c:8.2f} (stored {v})")
P(f"harness and own grader return the stored grades: {'PASS' if ok else 'FAIL'}; groups {GR}")
NA = harness("v8_a.npz", os.path.join(C, "nb_V8.npz"), 0.095); MA = arms(NA); P("V8 bins: " + "; ".join(f"N {b['N']:,} z {b['z']:.3f} log Mgal {b['lmG_med']:.3f}" for b in NA["BINS"])); mass = lambda NS: ", ".join(f"{(n*NS['MJ'][None,:]).sum():.2e}" for n in NS["NCNT"]); P(f"neighbour baryons per lens and bin: W10 {mass(N0)}; V8 {mass(NA)}")
NBm = harness("v8_a.npz", old, 0.095); MO = arms(NBm); NH = harness("v8_b.npz", os.path.join(C, "nb_V8.npz"), 0.0); MH = arms(NH)
P("change of the law alone (canonical) from the recount, Msun/pc^2, mean over the points of a group (mean of the vector): " + ", ".join(f"{g} {np.mean((MA['law alone','canonical']-MO['law alone','canonical'])[GI[g]]):+.3f} ({np.mean(MA['law alone','canonical'][GI[g]]):.2f})" for g in GR))
# ---- data: m per Z_B bin divided out; Omega_m 0.2793
z = np.load(os.path.join(C, "A_acc.npz")); acc, SE2 = z["acc"], float(z["SE2"]); NP = acc.shape[1]; rnd = {}
for f in sorted(glob.glob(os.path.join(C, "B_D_P_*of4.npz"))):
    q = np.load(f)
    for c in ("P1", "P3"): rnd[c] = rnd.get(c, 0) + q[c]
def prof(a): S_, D_ = a[..., 5].sum(3), a[..., 0].sum(3); mm = 1 + (a[..., 0] * MB).sum((1, 3)) / a[..., 0].sum((1, 3)); full = S_.sum(1) / D_.sum(1) / mm; rep = (S_.sum(1)[:, None] - S_) / (D_.sum(1)[:, None] - D_) / mm[:, None]; sn = np.sqrt(a[..., 1].sum((1, 3)) * SE2) / D_.sum(1) / mm; return full, rep.transpose(1, 0, 2), sn
sp = np.sqrt(np.diag(COV)); COR = COV / np.outer(sp, sp); T = {}; D3 = {}; x, r, sn = prof(acc); D3["no randoms subtracted"] = (x, r, sn)
for c, t in (("P1", "footprint randoms (P1) subtracted"), ("P3", "lens-mask randoms (P3) subtracted")): xr, rr, sr = prof(rnd[c]); D3[t] = (x - xr, r - rr, np.hypot(sn, sr))
H = (NP - 48 - 2) / (NP - 1); P(f"\nPatches {NP}, Hartlap factor {H:.3f}; line {LINE} on 48 points. Groups: log10(data / model) (sigma) at 0.5-1.1 and 1.3-2.7 Mpc; slope = their difference")
RES = {}
def line(tag, m, d, V, fac=1.0): g = grade(m, d, V, fac); RES[tag] = g; P(f"  {tag:78s} chi2 {g['chi2']:6.1f} {'under' if g['chi2'] <= LINE else 'over ':5s} | " + " | ".join(f"{g[q][0]:+.3f} ({g[q][1]:+.1f})" for q in GR[-2:]) + f" | slope {g['slope'][0]:+.3f} +- {g['slope'][1]:.3f}")
for f in FOOTS:
    P(f"\n===== {f}")
    for a in ("form B", "law alone", "law + DCS1 halo"):
        line(f"{f}: {a}, published profile, W10 vectors", M0[a, f], DV, COV); line(f"{f}: {a}, published profile, V8 vectors", MA[a, f], DV, COV)
        for t, (d, r, s_) in D3.items():
            V = jcov(r); s_ = s_.reshape(60); S = COR * np.outer(s_, s_); line(f"{f}: {a}, {t}, sky errors", MA[a, f], d.reshape(60), V, H); line(f"{f}: {a}, {t}, shape noise", MA[a, f], d.reshape(60), S)
        if a == "law alone":
            d, r, s_ = D3["no randoms subtracted"]; S = COR * np.outer(s_.reshape(60), s_.reshape(60)); V = jcov(r)
            for t, M_ in (("W10's neighbour counts", MO), ("masses 0.095 dex higher", MH), ("W10 vectors", M0)): line(f"{f}: {a}, no randoms, {t}, sky errors", M_[a, f], d.reshape(60), V, H); line(f"{f}: {a}, no randoms, {t}, shape noise", M_[a, f], d.reshape(60), S)
json.dump(RES, open(os.path.join(HERE, "nwt32_c.json"), "w"), indent=1); P("\nInformation only; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); P.save(); sys.exit(0 if ok else 1)
