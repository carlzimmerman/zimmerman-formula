#!/usr/bin/env python3
"""JLS1 grade (FROZEN_CRITERIA.md sections 3-6): controls, G13a responses, the per-candidate search, side rows, words, cards.
Reads parts/ (jls1_run.py). Writes jls1_grade.json / jls1_grade.out.
  nice -n 15 python3 -I -B jls1_grade.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "2"
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, HERE)
import numpy as np
import jls1_core as C
import jls1_run as R
PARTS = os.path.join(HERE, "parts"); T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
FOOTS = C.FOOTS; HK = C.HK_OF
RES = dict(lane="JLS1", controls={}, candidates={}, info={})

# ======================================================== 0. load
G = C.load_g11(); NS = G["NS"]; E = G["E"]; node = G["node"]
m13, info13 = C.load_g13()
GROUPS = NS["GROUPS"]; GIDX = NS["GIDX"]; ALLIDX = NS["ALLIDX"]; COV = NS["COV"]; d = NS["dvec"]; RR = NS["RR"]; NR = len(RR)
CHI2 = NS["CHI2"]
P(f"JLS1 grade. harness + mc_g13a loaded [{time.time() - T0:.0f} s]")
def part(tag, f):
    fn = os.path.join(PARTS, f"G11_{tag}_{f}.json")
    if not os.path.exists(fn): raise SystemExit(f"missing part {fn}: run jls1_run.py first")
    j = json.load(open(fn)); return np.array(j["v"]), np.array(j["base"])
V0 = {f: part("zero", f)[0] for f in FOOTS}; B0 = {f: part("zero", f)[1] for f in FOOTS}
_RC = {}
def resp(tag, f):
    if (tag, f) not in _RC: v, b = part(tag, f); _RC[(tag, f)] = (v - V0[f], b - B0[f])
    return _RC[(tag, f)]

CI = {g: np.linalg.inv(COV[np.ix_(ix, ix)]) for g, ix in GIDX.items()}; CI["all"] = np.linalg.inv(COV[np.ix_(ALLIDX, ALLIDX)])
# ======================================================== 1. the fast grader: quadratic forms in the amplitudes
class Fast:
    """model = v0 + sum_k a_k R_k; reproduces NS['grade'] (checked)."""
    def __init__(s, v0, Rs):
        s.B = [v0] + list(Rs); s.n = len(s.B); s.g = {}
        for g, ix in GIDX.items():
            Ci = CI[g]; M = np.array([[b[ix] @ Ci @ c[ix] for c in s.B] for b in s.B]); q = np.array([b[ix] @ Ci @ d[ix] for b in s.B])
            s.g[g] = (M, q)
        Ca = CI["all"]; da = d[ALLIDX]
        s.cM = np.array([[b[ALLIDX] @ Ca @ c[ALLIDX] for c in s.B] for b in s.B]); s.cq = np.array([b[ALLIDX] @ Ca @ da for b in s.B]); s.cdd = float(da @ Ca @ da)
        s.nn = len(ALLIDX)
    def grade(s, amps):
        """amps: array (npts, n-1). Returns dict of arrays."""
        a = np.column_stack([np.ones(len(amps)), np.asarray(amps, float).reshape(len(amps), -1)])
        out = {}; ok = np.ones(len(a), bool)
        for g, (M, q) in s.g.items():
            w = np.einsum("pi,ij,pj->p", a, M, a); nq = a @ q; A = nq / w; sg = 1 / np.sqrt(w)
            ns = (A - 1) / sg; ins = np.abs(A - 1) <= 2 * sg; ok &= ins
            out[g] = dict(A=A, sigma=sg, logA=np.log10(np.where(A > 0, A, np.nan)), nsig=ns, inside=ins)
        c2 = s.cdd - 2 * (a @ s.cq) + np.einsum("pi,ij,pj->p", a, s.cM, a); pv = CHI2.sf(c2, s.nn)
        out["chi2"] = c2; out["p"] = pv; out["pass"] = ok & (pv >= 0.01); out["d11"] = np.max([np.abs(out[g]["nsig"]) for g in GROUPS], 0) / 2
        return out
def pick(o, i):
    return dict(chi2=float(o["chi2"][i]), p=float(o["p"][i]), row_pass=bool(o["pass"][i]),
                groups={g: dict(logA=float(o[g]["logA"][i]), nsig=float(o[g]["nsig"][i]), inside=bool(o[g]["inside"][i])) for g in GROUPS})
def gtxt(s):
    return " ".join(f"{g} {s['groups'][g]['logA']:+.3f}({s['groups'][g]['nsig']:+.1f}s){'' if s['groups'][g]['inside'] else '*'}" for g in GROUPS) + f" | chi2 {s['chi2']:.1f} p {s['p']:.1e}{' ROW PASSES' if s['row_pass'] else ''}"

# ======================================================== 2. K0
REF11 = {"canonical": 319.0076962026908, "alt": 316.8995892535}
REFZ = {"h0672": 4.408133798720584, "h0686": 4.073680705868256}
ok0 = True; REC = {}
for f in FOOTS:
    s = NS["grade"](V0[f]); rel = abs(s["chi2"] / REF11[f] - 1); ok0 &= rel <= 1e-9
    fz = Fast(V0[f], []).grade(np.zeros((1, 0))); okf = abs(fz["chi2"][0] - s["chi2"]) / s["chi2"] < 1e-9 and all(abs(fz[g]["A"][0] - s[g]["A"]) < 1e-9 for g in GROUPS)
    ok0 &= okf; REC[f] = pick(fz, 0)
    P(f"K0 G11a [{f}] chi2 {s['chi2']:.10f} vs record {REF11[f]} (rel {rel:.1e}); fast grader agrees: {okf}")
    P(f"   record: {gtxt(REC[f])}")
Z0co = C.g13_resp(dict(type="zero")); Z0 = C.g13_Z(Z0co)
for f in FOOTS:
    hk = HK[f]; dz = abs(Z0[hk]["out"] - REFZ[hk]); ok0 &= dz <= 1e-9
    P(f"K0 G13a [{f} <-> {hk}] Z_out {Z0[hk]['out']:+.12f} vs {REFZ[hk]:+.12f} (|dZ| {dz:.1e}); Z_mid {Z0[hk]['mid']:+.4f}")
RES["controls"]["K0"] = bool(ok0); RES["record"] = dict(g11=REC, g13={hk: Z0[hk] for hk in Z0})

# ======================================================== 3. K1: the conformal pair cancels from phi + psi; MUTATE reads phi only
beta2, mK = 1.224744871391589 ** 2, 0.4
phi, psi = {}, {}
for hk in m13.HK:
    phi[hk] = []; psi[hk] = []
    for a, i in enumerate(m13.IDS):
        Mb = m13.GLOB[hk]["MB3"][a]; dM = np.diff(Mb, prepend=0.0)
        ker = (1.0 + mK * m13.RG) * np.exp(-np.minimum(mK * m13.RG, 700.0)); Y = 2.0 * beta2 * np.cumsum(ker * dM)
        phi[hk].append(Y); psi[hk].append(-Y)
ZK1 = C.g13_Z(C.g13_resp(dict(type="pair", phi=phi, psi=psi)))
ZMU = C.g13_Z(C.g13_resp(dict(type="pair", phi=phi, psi=psi, mutate_phi_only=True)))
AUD = {"h0672": 0.5205101631952198, "h0686": 0.38114182104456773}
k1a = max(abs(ZK1[hk]["out"] - Z0[hk]["out"]) for hk in m13.HK); k1b = max(abs(ZMU[hk]["out"] - AUD[hk]) for hk in m13.HK)
okK1 = k1a <= 1e-12 and k1b <= 1e-3; okMU = min(abs(ZMU[hk]["out"] - Z0[hk]["out"]) for hk in m13.HK) >= 1.0
P(f"K1 conformal pair (MUT2 chameleon beta^2 {beta2:.3f}, m {mK}/Mpc): light reads (phi+psi)/2 = 0 -> Z_out " + " / ".join(f"{ZK1[hk]['out']:+.12f}" for hk in m13.HK)
  + f" (max |dZ| vs K0 {k1a:.1e}); read as dynamics (phi only) " + " / ".join(f"{ZMU[hk]['out']:+.4f}" for hk in m13.HK) + f" vs audit +0.5205 / +0.3811 (max dev {k1b:.1e}) -> {'PASS' if okK1 else 'FAIL'}")
P(f"MUTATE (light := phi only on K1): Z_out moves by " + " / ".join(f"{ZMU[hk]['out'] - Z0[hk]['out']:+.3f}" for hk in m13.HK) + f" -> {'BITES' if okMU else 'DOES NOT BITE'}")
RES["controls"].update(K1=bool(okK1), MUTATE=bool(okMU), K1_detail=dict(Z_conformal={hk: ZK1[hk] for hk in ZK1}, Z_phi_only={hk: ZMU[hk] for hk in ZMU}))

# ======================================================== 4. G13a unit responses
SH = R.shapes_e2(); TAGS_E2 = [R.tag_e2(s) for s in SH]
import jls1_run13 as R13
CO = {}
for t, cnd in R13.jobs13():
    fn = os.path.join(PARTS, f"G13_{t}.json")
    if not os.path.exists(fn): raise SystemExit(f"missing {fn}: run jls1_run13.py first")
    CO[t] = {hk: {b: tuple(v) for b, v in d.items()} for hk, d in json.load(open(fn))["co"].items()}
P(f"G13a unit responses: {len(CO)} [{time.time() - T0:.0f} s]")
def u13(tag, hk, band="outer"): b, du = CO[tag][hk][band]; return du / b
def Zlin(hk, terms):
    """terms: list of (amp_array, tag). Returns Z_out, Z_mid arrays."""
    c, cm = m13.ZN4[hk]["G-OUT-M3"], m13.ZN4[hk]["G-MID-T3"]
    ro = 1.0 + sum(np.asarray(a, float) * u13(t, hk) for a, t in terms); rm = 1.0 + sum(np.asarray(a, float) * u13(t, hk, "mid") for a, t in terms)
    return (c["meas"] - c["pred"] * ro) / c["s"], (cm["meas"] - cm["pred"] * rm) / cm["s"]

# ======================================================== 5. linearity, K2, K3
okL = True; LIN = {}
for f in FOOTS:
    for t2, t1, k in (("lin_d2_rs0.5_x2", "d2_rs0.5", 2.0), ("lin_e2T_0.1_0.5_1.5_x2", "e2T_0.1_0.5_1.5", 2.0)):
        r2, _ = resp(t2, f); r1, _ = resp(t1, f); rel = float(np.max(np.abs(r2 - k * r1)) / np.max(np.abs(r2))); okL &= rel <= 1e-9
        hk = HK[f]; rel13 = abs(u13(t2, hk) - k * u13(t1, hk)) / abs(u13(t2, hk)); okL &= rel13 <= 1e-9
        fam = "d2" if t1.startswith("d2") else "e2"; LIN[(fam, "g11")] = LIN.get((fam, "g11"), True) and rel <= 1e-9; LIN[(fam, "g13")] = LIN.get((fam, "g13"), True) and rel13 <= 1e-9
        P(f"linearity [{f}] {t1}: G11a max rel {rel:.1e}, G13a rel {rel13:.1e}")
RES["controls"]["linearity"] = bool(okL)
okK2 = True
for f in FOOTS:
    r1, _ = resp("d2_rs0.5", f); dsyn = V0[f] + 0.2 * r1
    Ca = np.linalg.inv(COV[np.ix_(ALLIDX, ALLIDX)]); x = r1[ALLIDX]; eh = float(x @ Ca @ (dsyn - V0[f])[ALLIDX] / (x @ Ca @ x))
    hk = HK[f]; c = m13.ZN4[hk]["G-OUT-M3"]; meas = c["pred"] * (1 + 0.2 * u13("d2_rs0.5", hk)); e13 = (meas / c["pred"] - 1) / u13("d2_rs0.5", hk)
    okK2 &= abs(eh - 0.2) <= 1e-3 and abs(e13 - 0.2) <= 1e-3
    P(f"K2(i) planted slip eps 0.2 rs 0.5 [{f}]: recovered G11a {eh:.6f}, G13a {e13:.6f}")
    _, bp = resp("K2_point1e11", f)
    wsum = [sum(float(np.sum(b["h"][t][0])) for t in (0, 1)) for b in NS["BINS"]]
    sel = (RR >= 0.1) & (RR <= 2.7); dev = 0.0
    for ib in range(4):
        ex = wsum[ib] * 1e11 / (math.pi * RR ** 2) / 1e12; got = bp[ib * NR:(ib + 1) * NR]; dev = max(dev, float(np.max(np.abs(got[sel] / ex[sel] - 1))))
    okK2 &= dev <= 0.01; P(f"K2(ii) point mass 1e11 at every lens centre [{f}]: base stack vs sum_w M/(pi R^2), max |ratio - 1| at 0.1-2.7 Mpc {dev:.2e}")
RES["controls"]["K2"] = bool(okK2)
okK3 = True; k3 = {}
for f in FOOTS:
    r3, _ = resp("K3_uniform", f); ix = ALLIDX; rel = float(np.max(np.abs(r3[ix]) / np.abs(V0[f][ix]))); k3[f] = rel; okK3 &= rel <= 1e-6
    # diagnosis printed beside: a uniform sphere truncated at the projection grid's 100 Mpc edge has Delta Sigma = rho R^2 / (2 L)
    an = 1e12 * RR ** 2 / (2 * 100.0) / 1e12
    P(f"K3 uniform sheet [{f}]: max |Delta ESD| / model at graded radii {rel:.2e} (line 1e-6); truncated-sphere rho R^2/(2L) at 1 Mpc {np.interp(1.0, RR, an):.3e}, got {np.interp(1.0, RR, r3[:NR]) / max(1e-300, sum(float(np.sum(NS['BINS'][0]['h'][t][0])) for t in (0, 1))):.3e} Msun/pc^2 per unit weight")
RES["controls"]["K3"] = bool(okK3); RES["controls"]["K3_detail"] = k3
CTRL = ok0 and okK1 and okMU and okK2
# section 5: a failed control makes the words of the AFFECTED row NOT EVALUABLE (per candidate family)
def evaluable(name):
    if not CTRL: return False
    if name.startswith("e1"): return bool(okK3)
    fams = [x for x in ("d2", "e2") if (x == "d2" and name.startswith(("c_", "d1", "d2", "f_"))) or (x == "e2" and name.startswith(("e2", "f_")))]
    return all(LIN[(x, "g11")] and LIN[(x, "g13")] for x in fams)
P("per-family linearity: " + ", ".join(f"{a} {b} {'PASS' if v else 'FAIL'}" for (a, b), v in LIN.items()))

# ======================================================== 6. shared physics numbers
MPC = 3.0856775814913673e22; MSUN = 1.98847e30; Gn = 6.67430e-11; cc = 299792458.0
def lens_M3(f, lg): return G["M3_rule6"](f, 10 ** lg, 0.3, 3, "R6cX")
def slip_frac(f, lg, rs, r):
    M = lens_M3(f, lg)(C.TG); Ab = C.anti_yukawa(M, C.TG, rs); return np.interp(r, C.TG, Ab / M)
def rta_of(f, lg): p = node(f, "c", lg); return p["xta"] * NS["rM_Mpc"](10 ** lg, NS["A0"][f])
# (c) GW170817 Shapiro bound: 2 Delta M_L / M <= 2.6e-7 averaged over 0.1-1 Mpc of a Milky-Way-like body (log M_b 10.8)
RB = np.geomspace(0.1, 1.0, 50)
KBAR = {f: {rs: float(np.mean(slip_frac(f, 10.8, rs, RB))) for rs in R.RS} for f in FOOTS}
EPSC = {f: {rs: 1.3e-7 / KBAR[f][rs] for rs in R.RS} for f in FOOTS}     # in d2 units: Delta M_L = eps_equiv A_rs[M], D = 2 eps_equiv
# Shapiro delay a 'needed' amplitude would give through the Milky Way (point mass 1e12 Msun incl. its lensing mass, path 0.1-40 Mpc)
def shapiro_extra(eps, rs):
    r = np.geomspace(0.1, 40.0, 4000); fr = eps * (1 - (1 + r / rs) * np.exp(-r / rs))
    return float(2 * Gn * 1e12 * MSUN / cc ** 3 * np.trapz(fr / r, r))
# feasibility of e2 per shape: A_max (lens histograms, CENTRAL shifts, both types; clusters per h)
RHO_B0 = 6.2045e9                                                          # Msun / Mpc^3 (mc_common RHO_B0), comoving
def amax_shape(sh, f):
    best = math.inf
    for b in NS["BINS"]:
        z = b["z"]; rho_mean = C.CHG * RHO_B0 * (1 + z) ** 3
        for t in (0, 1):
            wg = b["h"][t][0]; sh_ = 0.095 + (0.15 if t == 1 else 0.0)
            for j in np.where(wg > 0)[0]:
                lg = NS["HC"][j] + sh_; Mb = 10 ** lg; p = node(f, "c", lg); rM = NS["rM_Mpc"](Mb, NS["A0"][f]); rta = p["xta"] * rM
                r1, r2, rc = C.shape_radii(sh, rta); rr = np.linspace(r2, rc, 200)
                cold = Mb * E.M3(p, rr / rM); rho_l = np.gradient(cold, rr) / (4 * math.pi * rr ** 2)
                avail = np.where(rr < rta, np.maximum(rho_l, 0.0), rho_mean)
                req = C.CHG * Mb / (4 / 3 * math.pi * (rc ** 3 - r2 ** 3)); best = min(best, float(np.min(avail)) / req)
    hk = HK[f]
    for a, i in enumerate(m13.IDS):
        z = float(m13.zc[i]); rw = info13[hk][a]; r1, r2, rc = C.shape_radii(sh, rw["rta"]); rr = np.linspace(r2, rc, 200)
        S1c = C.CHG * m13.GLOB[hk]["MB3"][a] / MSUN; rho_s = np.interp(rr, m13.RG, np.gradient(S1c, m13.RG) / (4 * math.pi * m13.RG ** 2))
        avail = np.maximum(rho_s, 0.0) + C.CHG * RHO_B0 * (1 + z) ** 3
        req = C.CHG * rw["Mb"] / (4 / 3 * math.pi * (rc ** 3 - r2 ** 3)); best = min(best, float(np.min(avail)) / req)
    return best
AMAX = {f: {t: amax_shape(s, f) for s, t in zip(SH, TAGS_E2)} for f in FOOTS}
P(f"e2 feasibility: A_max over shapes, median {np.median(list(AMAX['canonical'].values())):.3g}, max {max(AMAX['canonical'].values()):.3g} (canonical) [{time.time() - T0:.0f} s]")

# ======================================================== 7. the search
def evaluate(f, terms_g11, terms_g13, amps):
    """amps (npts, k); terms lists of tags aligned with amps columns. Returns arrays."""
    Rs = [resp(t, f)[0] for t in terms_g11]; o = Fast(V0[f], Rs).grade(amps)
    zo, zm = Zlin(HK[f], [(amps[:, k], t) for k, t in enumerate(terms_g13)])
    npt = len(amps); zo = np.broadcast_to(np.asarray(zo, float), (npt,)).copy(); zm = np.broadcast_to(np.asarray(zm, float), (npt,)).copy()
    o["Zout"] = zo; o["Zmid"] = zm; o["g13pass"] = np.abs(zo) <= 2; o["d13"] = np.abs(zo) / 2
    o["npass"] = o["pass"].astype(int) + o["g13pass"].astype(int); o["dist"] = np.maximum(o["d11"], o["d13"])
    return o
def best_of(o):
    key = np.lexsort((o["dist"], -o["npass"])); return int(key[0])
def word(o, i, rec_g11, z0):
    p11, p13 = bool(o["pass"][i]), bool(o["g13pass"][i])
    if p11 and p13: return "CLOSES G11a AND G13a"
    if p11: return "CLOSES ONE (G11a)"
    if p13: return "CLOSES ONE (G13a)"
    mv = {g: float(o[g]["logA"][i]) - rec_g11["groups"][g]["logA"] for g in GROUPS}; dz = float(o["Zout"][i]) - z0
    if max(abs(x) for x in mv.values()) >= 0.02 or abs(dz) >= 0.2:
        dirs = [f"{g} {'toward' if abs(float(o[g]['logA'][i])) < abs(rec_g11['groups'][g]['logA']) else 'away'}" for g, x in mv.items() if abs(x) >= 0.02]
        if abs(dz) >= 0.2: dirs.append(f"G13a Z {'toward' if abs(float(o['Zout'][i])) < abs(z0) else 'away'}")
        return "MOVES (" + ", ".join(dirs) + ")"
    return "DOES NOT MOVE"
def card_point(o, i):
    return dict(g11=pick(o, i), Zout=float(o["Zout"][i]), Zmid=float(o["Zmid"][i]), g13_pass=bool(o["g13pass"][i]))
EPS = np.round(np.arange(0, 1.0001, 0.005), 6)

# ---- auditor's pair-weighted regrade (information): transfer f_g on the record's CENTRAL model
AUDJ = json.load(open(os.path.join(REPO, "deepseek_push/AGENTS_2026_12_10/MUT2/audit_astra_2026_12_09/kids_pair_regrade/raw11_w10_pair_regrade.json")))
def aud(f, dv):
    a = AUDJ["K1000"]["RAW11_D8_reweighted"][f]["pairweighted"]; out = {}; ok = True
    for g, ix in GIDX.items():
        Ci = np.linalg.inv(COV[np.ix_(ix, ix)]); m = V0[f][ix]; fg = float(m @ Ci @ dv[ix] / (m @ Ci @ m))
        A = a[g]["A"] / (1 + fg); s = a[g]["sigma"] / (1 + fg); ins = abs(A - 1) <= 2 * s; ok &= ins
        out[g] = dict(logA=math.log10(A), nsig=(A - 1) / s, inside=bool(ins), f_g=fg)
    out["all_groups_inside"] = bool(ok); return out
def audtxt(a): return " ".join(f"{g} {a[g]['logA']:+.3f}({a[g]['nsig']:+.1f}s){'' if a[g]['inside'] else '*'}" for g in GROUPS) + (" ALL INSIDE" if a["all_groups_inside"] else "")
for f in FOOTS:
    P(f"auditor's pair-weighted regrade as on disk [{f}] (information): {audtxt(aud(f, np.zeros(60)))}")

CAND = {}
def report(name, f, o, i, extra, rec):
    ws = word(o, i, rec, Z0[HK[f]]["out"]); ev = evaluable(name); w = ws if ev else "NOT EVALUABLE"
    pt = card_point(o, i); pt.update(extra); pt["word"] = w; pt["word_substance"] = ws; pt["evaluable"] = ev
    CAND.setdefault(name, {})[f] = pt
    P(f"  [{name} | {f}] {w}{'' if ev else '   (in substance: ' + ws + ')'} at {json.dumps(extra)}")
    P(f"     G11a {gtxt(pt['g11'])}")
    P(f"     G13a Z_out {pt['Zout']:+.3f} (line |Z|<=2), Z_mid {pt['Zmid']:+.3f}")
    return pt
P("\n==== (a) form B and (b) MUT1's member (chg null; screens at <= 89 pc): Delta = 0 at Mpc")
for name in ("a_formB", "b_MUT1_member"):
    for f in FOOTS:
        o = evaluate(f, [], [], np.zeros((1, 0))); report(name, f, o, 0, dict(note="zero perturbation"), REC[f])

P("\n==== (c) disformal: graded at D_max from GW170817's Shapiro test")
for f in FOOTS:
    rows = []
    for rs in R.RS:
        e = EPSC[f][rs]; o = evaluate(f, [f"d2_rs{rs:g}"], [f"d2_rs{rs:g}"], np.array([[e]])); rows.append((rs, e, o))
    for rs_, e_, o_ in rows:
        zz, _ = Zlin(HK[f], [(EPS, f"d2_rs{rs_:g}")]); ok_ = np.abs(zz) <= 2
        nd = float(2 * EPS[np.argmax(ok_)]) if ok_.any() else None
        P(f"     r_s {rs_:g}: D_max {2 * e_:.2e} (kbar {KBAR[f][rs_]:.3e}); D needed for G13a " + (f"{nd:.3f} = {nd / (2 * e_):.1e} x D_max, photon-GW Shapiro through the Milky Way {shapiro_extra(nd / 2, rs_) / 86400:.0f} days vs 1.74 s" if nd else "none with D <= 2"))
        RES["info"].setdefault("c_table", {}).setdefault(f, {})[f"rs{rs_:g}"] = dict(D_max=2 * e_, D_needed=nd, shapiro_days=(shapiro_extra(nd / 2, rs_) / 86400 if nd else None))
    i_best = max(range(len(rows)), key=lambda k: abs(rows[k][2]["G1M"]["logA"][0] - REC[f]["groups"]["G1M"]["logA"]) + abs(rows[k][2]["Zout"][0] - Z0[HK[f]]["out"]))
    rs, e, o = rows[i_best]
    report("c_disformal", f, o, 0, dict(rs_Mpc=rs, D_max=2 * e, kbar=KBAR[f][rs]), REC[f])
    # needed amplitude (information): smallest eps closing G13a for this rs
    zo, _ = Zlin(HK[f], [(EPS, f"d2_rs{rs:g}")]); need = EPS[np.argmax(np.abs(zo) <= 2)] if np.any(np.abs(zo) <= 2) else None
    if need is not None:
        P(f"     needed for G13a: D = {2 * need:.3f} (= {2 * need / (2 * e):.2e} x D_max); its photon-GW Shapiro delay through the Milky Way ~ {shapiro_extra(need, rs) / 86400:.1f} days against the observed 1.74 s")
        CAND["c_disformal"][f].update(D_needed_g13=2 * need, ratio_to_Dmax=float(need / e), shapiro_days=shapiro_extra(need, rs) / 86400)

P("\n==== (d1) the khronon's own slip, graded at |eta - 1| = 1e-4")
for f in FOOTS:
    best = None
    for rs in R.RS:
        o = evaluate(f, [f"d2_rs{rs:g}"], [f"d2_rs{rs:g}"], np.array([[1e-4]]))
        mv = abs(o["G1M"]["logA"][0] - REC[f]["groups"]["G1M"]["logA"]) + abs(o["Zout"][0] - Z0[HK[f]]["out"])
        if best is None or mv > best[0]: best = (mv, rs, o)
    report("d1_khronon_slip", f, best[2], 0, dict(rs_Mpc=best[1], slip=1e-4), REC[f])

P("\n==== (d2) slip envelope: eps in [0, 1], r_s grid")
for f in FOOTS:
    allr = []
    for rs in R.RS:
        o = evaluate(f, [f"d2_rs{rs:g}"], [f"d2_rs{rs:g}"], EPS[:, None]); i = best_of(o); allr.append((o["npass"][i], -o["dist"][i], rs, i, o))
        P(f"     r_s {rs:g}: best eps {EPS[i]:.3f}, npass {o['npass'][i]}, G1M {o['G1M']['logA'][i]:+.3f}, G3M {o['G3M']['logA'][i]:+.3f}, Z_out {o['Zout'][i]:+.2f}; "
          f"first eps closing G13a {EPS[np.argmax(o['g13pass'])] if o['g13pass'].any() else None}")
    mins = []
    for rs_ in R.RS:
        zz, _ = Zlin(HK[f], [(EPS, f"d2_rs{rs_:g}")]); ok_ = np.abs(zz) <= 2
        if ok_.any():
            e_ = float(EPS[np.argmax(ok_)]); el_ = e_ * (1 / rs_) ** 2 / (0.05 ** 2 + (1 / rs_) ** 2); mins.append((e_, rs_, el_))
    e_, rs_, el_ = min(mins); P(f"     info: smallest eps closing G13a {e_:.3f} at r_s {rs_:g}; its CMB-lensing amplitude 1 + {el_:.3f} against 0.993 +- 0.024 = {(1 + el_ - 0.993) / 0.024:.1f} sigma (line 2)")
    RES["info"].setdefault("d2_min_eps", {})[f] = dict(eps=e_, rs=rs_, eps_lin=el_, cmb_sigma=(1 + el_ - 0.993) / 0.024)
    allr.sort(key=lambda x: (x[0], x[1]), reverse=True); _, _, rs, i, o = allr[0]
    report("d2_slip_envelope", f, o, i, dict(rs_Mpc=rs, eps=float(EPS[i])), REC[f])
    # information: the auditor's regrade along the same family
    for rs_ in (0.3, 0.5, 1.0):
        r1, _ = resp(f"d2_rs{rs_:g}", f); o2 = evaluate(f, [f"d2_rs{rs_:g}"], [f"d2_rs{rs_:g}"], EPS[:, None])
        ok = [k for k in range(len(EPS)) if aud(f, EPS[k] * r1)["all_groups_inside"] and o2["g13pass"][k]]
        P(f"     info r_s {rs_:g}: eps passing the auditor's regrade (all groups) AND G13a: " + (f"{EPS[ok[0]]:.3f}-{EPS[ok[-1]]:.3f}" if ok else "none"))
        RES["info"].setdefault("d2_auditor", {}).setdefault(f, {})[f"rs{rs_:g}"] = [float(EPS[ok[0]]), float(EPS[ok[-1]])] if ok else None

P("\n==== (e1) cold-sector pressure / stress: a uniform sheet (K3) and the audit's <= 6e-6")
for f in FOOTS:
    o = evaluate(f, [], [], np.zeros((1, 0)))
    pt = report("e1_cold_stress", f, o, 0, dict(note="static w<0 component is uniform to 1e-5 -> Delta Sigma 0; scalar stress <= 6e-6 (audit)", K3_max_rel=k3[f]), REC[f])
    if not okK3: pt["word"] = "NOT EVALUABLE"; pt["word_note"] = "K3 failed (D2); in substance DOES NOT MOVE (information)"; P(f"     -> NOT EVALUABLE (K3 failed, D2); information: DOES NOT MOVE")

P("\n==== (e2) cold redistribution: per shape A in [0, A_max]")
ZMIN = {}
def rule6_frac(sh, rta):
    """Net cold charge moved INTO the region r < r_ta, per unit of 5.41 M_b (0 = rule 6's region budget kept)."""
    r1, r2, rc = C.shape_radii(sh, rta); return float(C.redistribution(np.array([rta]), r1, r2, rc)[0])
def g13_direct(terms):
    """G13a without amplitude scaling: each term's response computed at its own amplitude, then summed."""
    cos = [C.g13_resp(cd) for cd in terms]; out = {}
    for hk in m13.HK:
        c = m13.ZN4[hk]["G-OUT-M3"]; base = cos[0][hk]["outer"][0]; du = sum(co[hk]["outer"][1] for co in cos)
        out[hk] = (c["meas"] - c["pred"] * (1 + du / base)) / c["s"]
    return out
def agrid(am):
    g = list(np.linspace(0, am, 201)) if np.isfinite(am) else []
    if (not np.isfinite(am)) or am > 3: g += list(np.linspace(0, 3.0, 201))
    return np.array(sorted(set(round(x, 9) for x in g)))
for f in FOOTS:
    allr = []
    for s, t in zip(SH, TAGS_E2):
        A = agrid(AMAX[f][t]); A = A[A <= AMAX[f][t] + 1e-12]; o = evaluate(f, [t], [t], A[:, None]); i = best_of(o); allr.append((o["npass"][i], -o["dist"][i], t, float(A[i]), i, o, s))
        j = int(np.argmin(np.abs(o["Zout"]))); ZMIN.setdefault(f, []).append((abs(float(o["Zout"][j])), t, float(A[j]), pick(o, j), float(o["Zout"][j]), float(o["Zmid"][j]), s))
    allr.sort(key=lambda x: (x[0], x[1]), reverse=True)
    for k in range(5):
        npz, nd, t, a, i, o, s = allr[k]
        P(f"     #{k + 1} {t} A {a:.4f} (A_max {AMAX[f][t]:.3g}): npass {npz}, G1M {o['G1M']['logA'][i]:+.3f}, G3M {o['G3M']['logA'][i]:+.3f}, chi2 {o['chi2'][i]:.1f}, Z_out {o['Zout'][i]:+.2f}")
    _, _, t, a, i, o, s = allr[0]
    r6 = [rule6_frac(s, rta_of(f, lg)) * a for lg in (10.5, 11.0)]
    rule6 = "consistent" if max(abs(x) for x in r6) < 1e-9 else f"BROKEN for galaxies: region charge raised by {r6[0]:+.3f} / {r6[1]:+.3f} x 5.41 M_b (log M_b 10.5 / 11.0)"
    pt = report("e2_cold_redistribution", f, o, i, dict(shape=s, A=a, A_max=AMAX[f][t], rule6=rule6), REC[f])
    pt["Zout_direct"] = g13_direct([dict(type="redis", A=a, shape=s)])[HK[f]] if a > 0 else pt["Zout"]; P(f"     G13a direct (unscaled): Z_out {pt['Zout_direct']:+.4f}; rule 6: {rule6}")
    # best rule-6-consistent shape (key T, xc <= 1)
    cons = [x for x in allr if x[6]["key"] == "T" and x[6]["xc"] <= 1.0]
    if cons:
        _, _, t, a, i, o, s = cons[0]
        report("e2_cold_redistribution_rule6_consistent", f, o, i, dict(shape=s, A=a, A_max=AMAX[f][t], rule6="consistent"), REC[f])
    n13 = sum(1 for x in allr if x[0] >= 1); P(f"     shapes reaching at least one pass: {n13} of {len(allr)}")
    zm = sorted(ZMIN[f], key=lambda x: x[0])[:3]
    for zz, t_, a_, g_, zo_, zmid_, s_ in zm:
        dz = g13_direct([dict(type="redis", A=a_, shape=s_)])[HK[f]]
        r6 = [rule6_frac(s_, rta_of(f, lg)) * a_ for lg in (10.5, 11.0)] + [rule6_frac(s_, float(np.median([r["rta"] for r in info13[HK[f]]]))) * a_]
        P(f"     info (smallest |Z_out| inside feasibility): {t_} A {a_:.4f}: Z_out {zo_:+.3f} (direct, unscaled {dz:+.3f}), Z_mid {zmid_:+.3f}; G11a G1M {g_['groups']['G1M']['logA']:+.3f} G3M {g_['groups']['G3M']['logA']:+.3f}; "
          f"region charge moved into r < r_ta per 5.41 M_b: log M_b 10.5 {r6[0]:+.3f}, 11.0 {r6[1]:+.3f}, median cluster {r6[2]:+.3f}")
    RES["info"].setdefault("e2_min_Zout", {})[f] = [dict(tag=t_, A=a_, Zout=zo_, Zmid=zmid_, g11=g_) for zz, t_, a_, g_, zo_, zmid_, s_ in zm]

P("\n==== (f) d2 + e2, one parameter set")
EP2 = np.round(np.arange(0, 1.0001, 0.02), 4)
for f in FOOTS:
    best = None
    for rs in R.RS:
        for s, t in zip(SH, TAGS_E2):
            am = AMAX[f][t]; A = np.linspace(0, min(am, 3.0) if np.isfinite(am) else 3.0, 51)
            ee, aa = np.meshgrid(EP2, A, indexing="ij"); amps = np.column_stack([ee.ravel(), aa.ravel()])
            o = evaluate(f, [f"d2_rs{rs:g}", t], [f"d2_rs{rs:g}", t], amps); i = best_of(o)
            k = (o["npass"][i], -o["dist"][i])
            if best is None or k > best[0]: best = (k, rs, s, t, float(amps[i, 0]), float(amps[i, 1]), i, o)
    _, rs, s, t, e, a, i, o = best
    r6 = [rule6_frac(s, rta_of(f, lg)) * a for lg in (10.5, 11.0)]
    rule6 = "consistent" if max(abs(x) for x in r6) < 1e-9 else f"BROKEN for galaxies: region charge raised by {r6[0]:+.3f} / {r6[1]:+.3f} x 5.41 M_b (log M_b 10.5 / 11.0)"
    pt = report("f_combined", f, o, i, dict(rs_Mpc=rs, eps=e, shape=s, A=a, A_max=AMAX[f][t], rule6=rule6), REC[f])
    terms = [dict(type="redis", A=a, shape=s)] + ([dict(type="slip", eps=e, rs=rs)] if e > 0 else [])
    pt["Zout_direct"] = g13_direct(terms)[HK[f]]; P(f"     G13a direct (unscaled): Z_out {pt['Zout_direct']:+.4f}; rule 6: {rule6}")
P(f"search done [{time.time() - T0:.0f} s]")

# ======================================================== 8. side rows at each best point
D1 = {"canonical": (1.129, 0.206), "alt": (1.035, 0.187)}; D2 = {"canonical": (0.974, 0.248), "alt": (0.890, 0.227)}
AU = 1.495978707e11 / MPC
def side(name, f, pt):
    out = {}; eps = pt.get("eps", 0.0); rs = pt.get("rs_Mpc")
    if name == "c_disformal": eps = pt["D_max"] / 2
    if name == "d1_khronon_slip": eps = pt["slip"]
    sl = eps if rs else 0.0
    # G5: theory slip on a log M_b 10.7 lens, 30-310 kpc, against W3's D1 and D2
    s5 = float(np.mean(slip_frac(f, 10.7, rs, np.geomspace(0.03, 0.31, 40)))) * sl if rs else 0.0
    if name == "c_disformal": s5_slip = -s5     # dynamics get D, light D/2: lensing / dynamics - 1 = (1 + D k/2)/(1 + D k) - 1
    else: s5_slip = s5
    okD = all(abs(A / (1 + s5_slip) - 1) <= 2 * sg for A, sg in (D1[f], D2[f]))
    out["G5"] = dict(slip=s5_slip, word="PASSES" if okD else "FAILS")
    # G14: CMB-lensing line 0.993 +- 0.024
    el = sl * (1 / rs) ** 2 / (0.05 ** 2 + (1 / rs) ** 2) if rs and name in ("d2_slip_envelope", "f_combined", "d1_khronon_slip") else 0.0
    if name == "c_disformal": el = 0.0      # static disformal: no linear-scale lensing; cosmological branch bounded at 1e-15 (G4)
    out["G14"] = dict(eps_lin=el, word="PASSES" if abs(0.993 - (1 + el)) <= 2 * 0.024 else "FAILS (CMB lensing)")
    # G1/G3: the Sun, 1-30 AU (point mass)
    r = np.geomspace(AU, 30 * AU, 20)
    gam = float(np.max(2 * sl * (1 - (1 + r / rs) * np.exp(-r / rs)))) if rs else 0.0
    out["G1_G3"] = dict(gamma_minus_1=gam, word="PASSES" if gam <= 2.3e-5 else "FAILS")
    # G10a / G2 / Pal 4: Delta M_phi inside 100 kpc
    if name.startswith("e2") or name == "f_combined":
        sh = pt["shape"]; lgs = (8.0, 10.8)
        r1s = {lg: C.shape_radii(sh, rta_of(f, lg))[0] for lg in lgs}
        inside = any(r1s[lg] < 0.1 for lg in lgs)
        mw = C.shape_radii(sh, rta_of(f, 10.8)); dmw = pt["A"] * C.CHG * 10 ** 10.8 * float(C.redistribution(np.array([0.1]), *mw)[0])
        out["G10a"] = dict(r1_kpc={str(k): v * 1e3 for k, v in r1s.items()}, word="PASSES (unchanged: lobe outside 100 kpc)" if r1s[8.0] >= 0.1 else "NOT GRADED (lobe inside 100 kpc for log M_b 8; PD1 not rerun)")
        out["G2_Pal4"] = dict(dM_phi_MW_100kpc=dmw, word="unchanged" if dmw == 0.0 else "Pal 4 field shifted (printed); G6 NOT GRADED")
    elif name == "c_disformal":
        dphi = float(np.max(slip_frac(f, 10.8, rs, np.geomspace(1e-3, 0.1, 30)))) * pt["D_max"]
        out["G10a"] = dict(dM_phi_over_M_max_100kpc=dphi, word="PASSES (shift <= 1e-7)" if dphi <= 1e-7 else "NOT GRADED")
        out["G2_Pal4"] = dict(word="unchanged to <= 1e-7")
    else:
        out["G10a"] = dict(word="PASSES (Delta M_phi = 0: unchanged identically)"); out["G2_Pal4"] = dict(word="unchanged (Delta M_phi = 0)")
    out["G7"] = "PASSES (no particle dark matter added)"
    if name == "d2_slip_envelope" or (name == "f_combined" and pt.get("eps", 0) > 0): out["G0a_G4_G8_G9"] = "NOT GRADED (no covariant action for the slip envelope)"
    elif name == "c_disformal": out["G0a_G4_G8_G9"] = "G4 PASSES at D_max (cosmological branch bounded at 1e-15); others carried"
    else: out["G0a_G4_G8_G9"] = "carried from the base"
    return out
for name, per in CAND.items():
    for f, pt in per.items():
        pt["side"] = side(name, f, pt) if not name.startswith(("a_", "b_", "e1_")) else dict(note="unchanged (no Delta M at Mpc)")
        if "side" in pt and "G5" in pt["side"]:
            sd = pt["side"]; P(f"  side [{name} | {f}]: G5 slip {sd['G5']['slip']:+.2e} {sd['G5']['word']}; G14 eps_lin {sd['G14']['eps_lin']:.3f} {sd['G14']['word']}; "
                               f"G1/G3 gamma-1 {sd['G1_G3']['gamma_minus_1']:.1e}; G10a {sd['G10a']['word']}; G2/Pal4 {sd['G2_Pal4']['word']}; {sd['G0a_G4_G8_G9']}")
        pt["auditor_info"] = None
for name in ("d2_slip_envelope", "e2_cold_redistribution", "f_combined"):
    for f in FOOTS:
        pt = CAND[name][f]; terms = []
        if "rs_Mpc" in pt: terms.append((pt["eps"], f"d2_rs{pt['rs_Mpc']:g}"))
        if "shape" in pt: terms.append((pt["A"], R.tag_e2(pt["shape"])))
        dv = sum(a * resp(t, f)[0] for a, t in terms); a_ = aud(f, dv); pt["auditor_info"] = a_
        P(f"  auditor's regrade at [{name} | {f}] best point (information): {audtxt(a_)}")

# ======================================================== 9. cards
BASE = {r: "PASSES" for r in ("G1", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G12", "G14")}
BASE.update({r: "FAILS" for r in ("G0", "G2", "G10", "G11", "G13")}); BASE.update({r: "NOT DECIDED" for r in ("G15", "G16")})
def card(name, pt, base="formB"):
    c = dict(BASE)
    if base == "MUT1": c["G2"] = "PASSES"
    c["G11"] = "PASSES" if pt["g11"]["row_pass"] else "FAILS"; c["G13"] = "PASSES" if pt["g13_pass"] else "FAILS"
    sd = pt.get("side", {})
    if "G5" in sd and sd["G5"]["word"] == "FAILS": c["G5"] = "FAILS"
    if "G14" in sd and sd["G14"]["word"].startswith("FAILS"): c["G14"] = "FAILS"
    if "G1_G3" in sd and sd["G1_G3"]["word"] == "FAILS": c["G1"] = c["G3"] = "FAILS"
    if "G10a" in sd and sd["G10a"]["word"].startswith("NOT GRADED"): c["G10"] = "FAILS"     # G10 already FAILS (G10c); stays FAILS
    if "G2_Pal4" in sd and "NOT GRADED" in sd["G2_Pal4"]["word"]: c["G6"] = "NOT GRADED"
    if name == "d2_slip_envelope" or (name == "f_combined" and pt.get("eps", 0) > 0):
        for r in ("G4", "G8", "G9"): c[r] = "NOT GRADED"
    t = [sum(1 for v in c.values() if v == w) for w in ("PASSES", "FAILS", "NOT DECIDED", "NOT GRADED")]
    return c, t
P("\n==== CARDS (pass / fail / not decided / not graded)")
for name, per in CAND.items():
    for f, pt in per.items():
        c, t = card(name, pt); cM, tM = card(name, pt, "MUT1")
        pt["card_formB"] = dict(rows=c, tally=t); pt["card_MUT1"] = dict(rows=cM, tally=tM)
        P(f"  {name:42s} [{f:9s}] {pt['word']:22s} | substance: {pt['word_substance']:40s} on form B {t[0]}/{t[1]}/{t[2]}/{t[3]}; on MUT1's member {tM[0]}/{tM[1]}/{tM[2]}/{tM[3]}")
RES["candidates"] = CAND; RES["AMAX"] = AMAX; RES["EPS_c"] = EPSC; RES["KBAR"] = KBAR
RES["controls"]["all_required"] = bool(CTRL)
RES["log"] = LOG; RES["seconds"] = round(time.time() - T0, 1)
def clean(o):
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    if isinstance(o, np.ndarray): return o.tolist()
    return str(o)
json.dump(RES, open(os.path.join(HERE, "jls1_grade.json"), "w"), indent=1, default=clean)
open(os.path.join(HERE, "jls1_grade.out"), "w").write("\n".join(LOG) + "\n")
P(f"written [{time.time() - T0:.0f} s]")
