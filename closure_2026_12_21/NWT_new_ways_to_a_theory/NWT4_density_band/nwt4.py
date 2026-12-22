#!/usr/bin/env python3
"""NWT4: cold dark energy as its own field, stiff only in a density band, the switch paid by a vacuum drop (CANDIDATES.md, 704ab7d7d0).
    nice -n 10 python3 -B nwt4.py            -> nwt4.out / nwt4.json     (needs nwt4_g11a.json and nwt4_g13a.json)
    MUTATE=1 nice -n 10 python3 -B nwt4.py   -> nwt4_MUTATE.out / .json  (one premise changed: no cold share falls in; exit 1)
HSX3's hsx3.py is exec'd read-only for the SPARC grader, the linear grower and the collapsed fraction; XJ1R's reader gives R_3(M, z).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, io, json, math, contextlib, importlib.util
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
MUT = os.environ.pop("MUTATE", "") == "1"; sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from scipy.optimize import brentq
from scipy.special import erfc
HERE = os.path.dirname(os.path.abspath(__file__)); C21 = os.path.join(HERE, "..", ".."); REPO = os.path.abspath(os.path.join(C21, ".."))
TAG = "_MUTATE" if MUT else ""; OUT, FAILS, RES = [], [], dict(lane="NWT4", mutate=MUT)
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, msg):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {msg}")
    if not ok: FAILS.append(n)
H3 = os.path.join(C21, "HSX_healthy_screen_model_a", "HSX3_own_cold_field", "hsx3.py"); T = open(H3).read()
N = {"__file__": os.path.abspath(__file__), "__name__": "hsx3_lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(T[:T.index("# =========================================================================================== 3. C-a")], H3, "exec"), N)
    exec(compile(T[T.index("H0s = H0h * 1e5 / MPC"):T.index("for f in FEET:\n    zS, cr = ")], H3, "exec"), N)
    exec(compile(T[T.index("kv = np.geomspace"):T.index("for f in FEET:\n    zS = CB[f]")], H3, "exec"), N)
FEET, A0, G, MSUN, KPC, MPC, X, C = (N[k] for k in ("FEET", "A0", "G", "MSUN", "KPC", "MPC", "X", "C"))
RC, NBAR, GALS, UPS, pooled, f_law, Mb_nodes, rta_of, gd_P, grow, sig, Dz = (N[k] for k in
    ("RHOC0", "NBAR", "GALS", "UPS", "pooled", "f_law", "Mb_nodes", "rta_of", "gd_P", "grow", "sig", "Dz"))
U_DE = (1 - 0.315) * RC * C ** 2; RHOW = (3, 10, 30, 100, 300, 665, 2000); nb0 = NBAR(0) / RC; zof = lambda w: (w / nb0) ** (1 / 3) - 1
fmt = lambda d, p=".3f": " / ".join(format(d[f], p) for f in FEET)
P(f"NWT4{' MUTATE (no cold share falls in)' if MUT else ''}. Information only; footings never pooled (canonical / alt); kappa = 1/2, 5.41, L* FITTED")

P("\n== 0. Controls: plain dust against HSX3's stored S1")
h3 = json.load(open(os.path.join(os.path.dirname(H3), "hsx3.json")))
check("S1_G10a", all(abs(N["S1"][f] - h3["G10a"]["S1"][f]) < 1e-9 for f in FEET) and all(abs(N["S1"][f] - v) < 1e-3 for f, v in zip(FEET, (0.1051, 0.1199))), f"dust in SPARC {fmt(N['S1'], '.4f')}; law alone {fmt(N['K0'], '.4f')}")
J11, J13 = (json.load(open(os.path.join(HERE, f"nwt4_{g}.json"))) for g in ("g11a", "g13a"))
check("S1_G11a_G13a", J11["controls_ok"] and J13["controls_ok"], f"dust: G11a chi2 {fmt(J11['arms']['DL'], '.1f')}; G13a Z (h0672) " + " / ".join(f"{J13['dl'][f]['h0672']:+.2f}" for f in FEET))

P("\n== 1. Pressure balance and coexistence (sympy)")
r, K, D, rs, rw = sp.symbols("rho K dV rho_s rho_w", positive=True)
pq = lambda e: (sp.diff(e, r), sp.simplify(r * sp.diff(e, r) - e))
eV = K * r ** 2 / 2 - D; mV, pV = pq(eV); eQ = K * (r - rs) ** 2 / 2 - D; mQ, pQ = pq(eQ)
check("V_pressure", sp.simplify(pV - (K * r ** 2 / 2 + D)) == 0 and pV.subs(r, 0) == D, "V: P_B = K rho^2/2 + dV, at least dV > 0 = P_dust at every density, zero included: the new vacuum pushes into everything")
check("V_edge", sp.simplify(eV.subs(r, sp.sqrt(2 * D / K))) == 0, "V: upper edge rho_2 = sqrt(2 dV/K) follows from dV and K; there is no lower edge")
re = sp.sqrt(rs ** 2 - 2 * D / K); r1, r2 = rs - sp.sqrt(2 * D / K), rs + sp.sqrt(2 * D / K)
check("Q_zero_pressure", sp.simplify(pQ.subs(r, re)) == 0 and sp.simplify(re ** 2 - r1 * r2) == 0, "Q: B has zero pressure at rho_e = sqrt(rho_1 rho_2): a self-bound liquid inside the band")
check("Q_mu_negative", sp.simplify(mQ.subs(r, re) - eQ.subs(r, re) / re) == 0, "Q: there mu_B = eps_B / rho_e, which is negative inside the band: dust (mu = 0) in contact with B always converts")
P("   L: rho = rho_w, P is free, mu_B = (P - dV)/rho_w: at P = 0 mu_B = -dV/rho_w < 0, the same statement. General (Lean): P = 0 and eps_B < 0 give mu_B < 0.")
P("   So a vacuum-paid stiff phase has no lower edge as a stable boundary: V pushes through the web, L and Q turn every dust element they touch. Only a nucleation barrier (a further number) could hold the web back.")
P("   B0 (no payment): eps_B >= 0, so dust is never above B at zero pressure: nothing converts, and nothing pays for B either.")

P("\n== 2. Payment: B stands in a well only while mu_B <= 0, so dV >= rho_w dPhi")
W, dPm = {}, {}
for f in FEET:
    d = []
    for q in GALS:
        Mb = Mb_nodes(q)[int(np.argmin(abs(UPS - 0.5)))]; rr = np.geomspace(q["Rm"][-1], rta_of(Mb), 400); g = f_law(G * Mb * MSUN / rr ** 2, A0[f]); d.append(float(np.sum(0.5 * (g[1:] + g[:-1]) * np.diff(rr))))
    W[f] = np.array(d); dPm[f] = float(np.median(d)); check(f"well_{f}", abs(dPm[f] / h3["C-b"][f]["dPhi_median"] - 1) < 1e-6, f"median SPARC well {dPm[f]:.3e} m^2/s^2 = ({math.sqrt(dPm[f]) / 1e3:.0f} km/s)^2, equal to HSX3's")
RS = {f: h3["C-b"][f]["rho_S"] * MSUN / KPC ** 3 for f in FEET}                          # SPARC's tolerance, kg/m^3
RES["payment_over_DE"] = {f: RS[f] * dPm[f] / U_DE for f in FEET}
P(f"   dV needed at SPARC's largest wall density ({fmt({f: RS[f] / RC for f in FEET}, '.0f')} rho_crit): {fmt(RES['payment_over_DE'], '.1e')} of the dark-energy density. Paying is cheap; a cluster well (about 9e11) needs {RS['canonical'] * 9e11 / U_DE:.1e}")

P("\n== 3. The lead's estimate: rule 6's edge (R_3, XJ1R's shell runs) and CKC1's switch cost there")
sp_ = importlib.util.spec_from_file_location("xj1r_rk", os.path.join(REPO, "closure_2026_11_14", "XJ1R_blind_caustic_junction", "xj1r_rk.py")); RK = importlib.util.module_from_spec(sp_); sp_.loader.exec_module(RK)
MU = {"canonical": 1.00, "alt": 0.765}
def rho_law(R, lM, a0):
    Mb = 10 ** lM * MSUN; rM = math.sqrt(G * Mb / a0); x = R / rM; return Mb * (2 * x / math.sqrt(1 + 4 * x * x)) / rM / (4 * math.pi * R ** 2)
def cost(rho, f): return 2 * math.pi * G * rho / (MU[f] / MPC) ** 2 * rho                 # c_in rho, c_in = h_in / 2 = 2 pi G rho / mu_in^2
r94 = rho_law(RK.rk_kpc("canonical", 0.0, 9.4, 3) * KPC, 9.4, A0["canonical"]); cin = 2 * math.pi * G * r94 / (1.0 / MPC) ** 2
check("CKC1_cost", abs(math.sqrt(cin) / 1e3 / 1590 - 1) < 2e-3, f"c_in at log M_b 9.4, k 3, z 0: ({math.sqrt(cin) / 1e3:.0f} km/s)^2 vs CKC1's (1590 km/s)^2")
ZT = (0.0, 0.3, 1.0, 2.0, 2.2, 3.0, 4.4); LM = np.linspace(9.4, 10.9, 7); ED = {}
for f in FEET:
    ED[f] = {}
    for z in ZT:
        rh = np.array([rho_law(RK.rk_kpc(f, z, m, 3) * KPC, m, A0[f]) for m in LM]); r75 = rho_law(RK.rk_kpc(f, z, 10.75, 3) * KPC, 10.75, A0[f])
        ED[f][z] = dict(rho=r75, spread=float(rh.max() / rh.min()), cost=cost(r75, f), cost_DE=cost(r75, f) / U_DE, cost_DE_max=float(cost(rh.max(), f) / U_DE))
        P(f"[{f}] z {z:3.1f}: edge density at log M_b 10.75 {r75:.2e} kg/m^3 ({r75 / RC:.0f} rho_crit), spread over 9.4-10.9 x{ED[f][z]['spread']:.2f}; cost {ED[f][z]['cost']:.1e} J/m^3 = {ED[f][z]['cost_DE']:.1e} of dark energy (dwarf end {ED[f][z]['cost_DE_max']:.1e})")
RES["edge"] = ED
XJ = {"canonical": {0.5: 0.583, 0.75: 1.909, 1.0: 3.938, 2.0: 16.37, 3.0: 42.76}, "alt": {0.5: 0.794, 0.75: 2.584, 1.0: 5.366, 2.0: 25.73, 3.0: 78.36}}   # XJ1 RESULT.md section 2, flux level
def Redge(rho, lM, f): return math.exp(brentq(lambda u: math.log(rho_law(math.exp(u), lM, A0[f]) / rho), math.log(0.05 * KPC), math.log(5e4 * KPC))) / KPC
P("   One constant dV puts the edge at one density. Fixed at z0 (log M_b 10.75), where is it at the forest's epochs, in units of the first-fold radius? XJ1's flux table (line 4) read at the smallest value over z 2.2-4.4 and log M_b 9-11.5:")
VZ = {}
for f in FEET:
    for z0 in (0.0, 0.3):
        fr = {z: [Redge(ED[f][z0]["rho"], m, f) / RK.rk_kpc(f, z, m, 0) for m in np.linspace(9, 11.5, 11)] for z in (2.2, 3.0, 4.4)}
        lo = min(min(v) for v in fr.values()); d = math.exp(np.interp(math.log(lo), np.log(list(XJ[f])), np.log(list(XJ[f].values())))); VZ[f"{f}|{z0}"] = dict(f_min=lo, D=d)
        P(f"[{f}] dV fixed at z {z0}: edge / R_fold " + ", ".join(f"z {z}: {min(v):.2f}-{max(v):.2f}" for z, v in fr.items()) + f"; forest Delta chi^2 at least {d:.1f} (rule 6 itself 0.51 / 0.69; line 4)")
    m = 10.75; P(f"[{f}] dV fixed at z 2.2: edge today {Redge(ED[f][2.2]['rho'], m, f):.0f} kpc at log M_b 10.75 where rule 6 has {RK.rk_kpc(f, 0.0, m, 3):.0f}; z 1 / z 2 edge with dV fixed at z 0: x{Redge(ED[f][0.0]['rho'], m, f) / RK.rk_kpc(f, 1.0, m, 3):.2f} / x{Redge(ED[f][0.0]['rho'], m, f) / RK.rk_kpc(f, 2.0, m, 3):.2f} rule 6's")
RES["constant_dV_forest"] = VZ; edge_conf = {f: all(VZ[f"{f}|{z0}"]["D"] > 4 for z0 in (0.0, 0.3)) for f in FEET}
P(f"   conflict with the forest row on record: {fmt(edge_conf, '')}")

P("\n== 4. Own transfer (cold amplitude over dust's, z = 3; line 0.95 at k = 10 per Mpc) and G14 (z = 2, k 0.1 and 0.2, 2 per cent)")
_d = {}
def dust(k, z):
    if (k, z) not in _d: _d[k, z] = grow(k, lambda y: 0.0, zf=z)
    return _d[k, z]
def TF(cs, ks=(1.0, 3.0, 10.0)): return {k: grow(k, cs, zf=3.0) / dust(k, 3.0) for k in ks}
KS = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0); J3 = json.load(open(os.path.join(os.path.dirname(H3), "hsx3_g13a.json")))
def G14(cs): return max(abs(grow(k, cs, zf=2.0) / dust(k, 2.0) - 1) for k in (0.1, 0.2))
TR = {f: {} for f in FEET}
for f in FEET:
    zS = zof(RS[f] / RC)
    for nm, dP in (("half", dPm[f]), ("the shallowest quarter", float(np.percentile(W[f], 25)))):
        KK = dP / RS[f]; cs = lambda z: math.sqrt(KK * NBAR(z)) if z <= zS else 0.0; t = TF(cs); g = G14(cs); TR[f][f"V|{nm}"] = dict(T=t, G14=g)
        P(f"[{f}] V, least K that empties {nm} of SPARC (c_s {math.sqrt(KK * NBAR(2)) / 1e3:.0f} km/s on the mean at z 2; R13's line is 13), web stiff from z {zS:.1f}: k 1 {t[1.0]:.3f}, k 3 {t[3.0]:.3f}, k 10 {t[10.0]:+.3f}; growth off by {100 * g:.1f} % at z 2")
    for vs in (65, 130, 500, 2000, 4000, 5657, 8000, 11314):                               # K in HSX3's units: K = v_s^2 / (100 rho_crit, h 0.7); its cluster statics are V's own statics
        KK = (vs * 1e3) ** 2 / (100 * N["RHOC70"]); row = J3["scan"].get(str(vs)); nmax = (max(row[f]["cs_max_kms"], 0) / vs) ** 2 * 100 * N["RHOC70"] if row and row[f]["conv_max"] < 1e-6 else RS[f]
        z2 = zof(nmax / RC); cs = lambda z: math.sqrt(KK * NBAR(z)) if z <= z2 else 0.0; t = TF(cs, KS); g = G14(cs); z13 = "not in HSX3's scan" if row is None else ("no static cluster" if row[f]["conv_max"] > 1e-6 else "Z " + "/".join(f"{z:+.2f}" for z in row[f]["Z"].values()) + (" pass" if row[f]["passes"] else " fail"))
        TR[f][f"Vscan|{vs}"] = dict(T10=t[10.0], worst=min(t.values()), G14=g, z2=z2, g13a_pass=bool(row and row[f]["passes"]))
        P(f"[{f}] V, v_s {vs:5d}: densest point of its clusters (or SPARC's tolerance) sets rho_2, web stiff from z {z2:.1f}; k 10 {t[10.0]:+.3f}, worst over k 1-10 {min(t.values()):+.3f}; growth off by {100 * g:.1f} % at z 2; G13a {z13}")
    dq = float(np.percentile(W[f], 25)); best = (-9, None); bw = (-9, None); n10 = nb = 0
    for zw in (3.5, 5, 8, 12, 20, 40, 80, 160, 320, 640):
        for w in (0.3, 1.0, 3.0):                                                         # band width in ln rho; enthalpy step dq spread over it
            zlo = (1 + zw) * math.exp(-w / 3) - 1
            if zlo <= 3: continue
            t = TF(lambda z: math.sqrt(dq / w) if zlo <= z <= zw else 0.0, KS); nb += 1; n10 += t[10.0] >= 0.95
            if t[10.0] > best[0]: best = (t[10.0], (zw, w))
            if min(t.values()) > bw[0]: bw = (min(t.values()), (zw, w))
    TR[f]["B0"] = dict(best10=best[0], at=best[1], n10=n10, n=nb, best_worst=bw[0], best_worst_at=bw[1])
    P(f"[{f}] B0, any band with an enthalpy step equal to the shallow-quartile well: {nb} bands (z_w 3.5-640); at k 10 alone {n10} reach 0.95 (best {best[0]:+.3f} at (z_w, width) {best[1]}: a sound wave caught at a lucky phase); worst over k 1-10, the best band gives {bw[0]:+.3f} at {bw[1]}")
    LH = {}
    for w in RHOW:
        zw = zof(w)
        hs = lambda h: (lambda z: math.sqrt(2 * h / 3) * (1 + z) / (1 + zw) if z <= zw else 0.0)
        t = TF(hs(dq), (10.0,))[10.0]; g = G14(hs(dq)); hmax = float('inf') if zw < 3 else math.exp(brentq(lambda u: TF(hs(math.exp(u)), (10.0,))[10.0] - 0.95, math.log(1e3), math.log(1e11), xtol=0.02)); LH[w] = dict(z_w=zw, T10=t, G14=g, hmax=hmax)
        P(f"[{f}] L with the released energy kept as heat, rho_w {w} rho_crit (crossed at z {zw:.1f}): k 10 {t:+.3f}; growth off by {100 * g:.2f} % at z 2; " + ("crossed after z 3, so the line at z 3 cannot see it" if zw < 3 else f"heat allowed ({math.sqrt(hmax) / 1e3:.1f} km/s)^2 against ({math.sqrt(dq) / 1e3:.0f} km/s)^2 released"))
    TR[f]["L_heat"] = LH
P("   L with the released energy taken away by a further field: dust before the crossing, drops at zero pressure after it, so the transfer is dust's (1.000) by construction. One more ingredient. Walls at 3, 10, 30 and 100 rho_crit" + f" are crossed at z {', '.join(f'{zof(w):.1f}' for w in (3, 10, 30, 100))}")
P(f"   Released energy over the cold rest energy: {dPm['canonical'] / C ** 2:.1e}; dV over dark energy above: the background and the CMB do not notice either.")
RES["transfer"] = {f: {k: ({str(a): b for a, b in v.items()} if isinstance(v, dict) else v) for k, v in TR[f].items()} for f in FEET}

# the arms below leave out the soft remnant named in CANDIDATES item 6 (DEPARTURES D7); the 25th percentile above is the shallowest quarter of the wells
P("\n== 5. G10a with the smallest soft halo derived (line 0.0660)")
Hsi = lambda z: 67.4e3 / MPC * math.sqrt(0.315 * (1 + z) ** 3 + 0.685); G10 = {f: {} for f in FEET}
for f in FEET:
    zw = zof(RS[f] / RC); v = math.sqrt(dPm[f]); Mfl = v ** 3 / (10 * G * Hsi(zw)) / MSUN; sg = sig((3 * Mfl / (4 * math.pi * N["rhom"])) ** (1 / 3)); fk = float(erfc(1.686 / (math.sqrt(2) * sg * Dz(zw)))); G10[f]["floor"] = dict(M=Mfl, f_coll=fk)
    P(f"[{f}] with payment |mu_B| = the median well, soft halos bound by less than ({v / 1e3:.0f} km/s)^2 convert on contact: at the crossing (z {zw:.1f}) that is every halo below {Mfl:.1e} Msun; share in larger ones {fk:.1e}. HSX3 needed 1e6")
    P(f"[{f}] without payment nothing converts and halos formed as dust before the crossing: no floor. HSX3's value at 1e-6 Msun then stands: {h3['C-b2'][f]['1e-06']['rms_min']:.4f} FAILS")
    for lay in ("ball", "core"):
        for w in RHOW:
            def gd(i, q):
                Rm = q["Rm"][:, None]; sph = 4 * math.pi * G / 3 * w * RC * Rm; full = G * X * Mb_nodes(q)[None, :] * MSUN / Rm ** 2 if lay == "ball" else gd_P(q); return np.minimum(sph, full)
            G10[f][f"{lay}{w}"] = pooled(gd, A0[f])
        P(f"[{f}] {lay}: rms at rho_w " + ", ".join(f"{w}: {G10[f][f'{lay}{w}']:.4f}" for w in RHOW))
RES["G10a"] = G10

P("\n== 6. G11a and G13a (nwt4_g11a.py, nwt4_g13a.py) beside G10a")
FB = {"canonical": 199.11, "alt": 195.83}; WIN = {f: [] for f in FEET}; TAB = {}
for f in FEET:
    for lay in ("ball", "core"):
        for w in RHOW:
            k = f"{lay}{w}"; arm = "LAW" if MUT else k; c2 = J11["arms"][arm][f]; Z = J13["law" if MUT else k][f]; r10 = N["K0"][f] if MUT else G10[f][k]
            ok = dict(G10a=r10 <= 0.0660, G11a=c2 <= FB[f], G13a=all(abs(z) <= 2 for z in Z.values())); TAB[f"{f}|{k}"] = ok
            P(f"[{f}] {k:9s} G10a {r10:.4f} {'pass' if ok['G10a'] else 'FAIL'}; G11a {c2:8.1f} {'not worse' if ok['G11a'] else 'FAIL'} (form B {FB[f]}); G13a Z " + ", ".join(f"{z:+.2f}" for z in Z.values()) + (" pass" if ok["G13a"] else " FAIL"))
            if all(ok.values()): WIN[f].append(k)
P(f"   dust end (wells deeper than |mu_B| go back to dust): G13a Z {J13['dl']['canonical']['h0672']:+.2f} / {J13['dl']['alt']['h0672']:+.2f}; no share at all: {J13['law']['canonical']['h0672']:+.2f} / {J13['law']['alt']['h0672']:+.2f}")
RES["windows"] = WIN; RES["rows"] = TAB

P("\n== 7. Words")
P("   The spreading part of the word comes from the lemma of section 1 (for L also the premise that dust converts on contact), not from a computed number; MUTATE does not test it.")
WD = {}; KEYS = [f"{l}{w}" for l in ("ball", "core") for w in RHOW]
for f in FEET:
    Lrows = [g for g in ("G10a", "G11a", "G13a") if not any(TAB[f"{f}|{k}"][g] for k in KEYS)]
    heat = [w for w in RHOW if TR[f]["L_heat"][w]["T10"] < 0.95]; both = [k for k in KEYS if TAB[f"{f}|{k}"]["G10a"] and TAB[f"{f}|{k}"]["G13a"]]
    Vs = [v for k, v in TR[f].items() if k.startswith("Vscan")]; Vt = all(v["T10"] < 0.95 or v["G14"] > 0.02 for v in Vs); late = [round(v["z2"], 1) for v in Vs if v["T10"] >= 0.95]; Vg = all(v["G14"] > 0.02 for v in Vs if v["g13a_pass"])
    P(f"[{f}] L: rows failed at every setting {Lrows}; settings passing G10a and G13a together {both}; with heat the transfer fails for walls {heat}")
    P(f"[{f}] V: at every K tried the transfer at k 10 is below 0.95 or the growth at z 2 is off by more than 2 %: {Vt} (webs that turn stiff only after z 3, and so miss the transfer line: z {late}); where G13a passes ({sum(v['g13a_pass'] for v in Vs)} K) G14 also fails: {Vg}")
    WD[f] = "CARRIER FOUND" if WIN[f] and not Lrows else "FAILS AT spreading (both forms); L at " + (", ".join(Lrows) or "no single row") + "; V at " + ("own transfer or G14" if Vt else "no single row"); P(f"   {f}: {WD[f]}")
RES["words"] = WD
if MUT: check("MUTATE_word_unchanged", all("G11a" in WD[f] for f in FEET), "with no share falling in, G11a no longer fails (this must FAIL)")
else: check("word_G11a", all("G11a" in WD[f] for f in FEET), "G11a fails for every wall density and both layouts, both footings")
P(f"\n{len(FAILS)} FAIL {FAILS}")
json.dump(RES, open(os.path.join(HERE, f"nwt4{TAG}.json"), "w"), indent=1, default=float); open(os.path.join(HERE, f"nwt4{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if FAILS else 0)
