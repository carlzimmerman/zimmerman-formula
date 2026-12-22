#!/usr/bin/env python3
"""NWT27 step 1, rows G10a (SPARC), X-COP inside R500, groups at R2500, and who sits near v_c. Rules: CANDIDATES.md.
    nice -n 10 python3 -B nwt27_hot.py   -> nwt27_hot.json / .out     (exit 0 iff the controls pass)
Loaders exec'd read-only: NWT7's nwt7_g10a.py, QX5's xcop() and ellipticals() (the harness behind GB1's row).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, io, json, math, contextlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ.pop("MUTATE", None); sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); sys.path.insert(0, os.path.join(HERE, "..", "NWT7_capped_cold"))
import nwt7_g10a as T
FEET, A0, G, MSUN, MPC, X, RC, GALS, f_law, lg, Mb_nodes = (getattr(T, k) for k in ("FEET", "A0", "G", "MSUN", "MPC", "X", "RC", "GALS", "f_law", "lg", "Mb_nodes"))
UPS = np.asarray(T.N["UPS"], float); KPC = MPC / 1e3; m = T.m
OUT = []; RES = {}; BAD = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def control(n, ok, msg):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {msg}")
    if not ok: BAD.append(n)
VC = {"canonical": (250, 300, 353, 425, 500), "alt": (250, 300, 372, 425, 500)}; COLD = ("none", "core30", "core100", "core300")
vf = lambda Mb, a0: (G * np.asarray(Mb, float) * MSUN * a0) ** 0.25 / 1e3
def med(v, seed=5): v = np.array(v); r = np.random.default_rng(seed); return float(np.median(v)), float(np.std(np.median(v[r.integers(0, len(v), (4000, len(v)))], 1)))   # FLP1's
# ---------------------------------------------------------------- G10a
def rms(vc, cold, a0, fixed=False, swap=False, detail=None):
    wr2 = ws = 0.0; arm = "LAW" if cold == "none" else cold
    for q in GALS:
        v = vf(Mb_nodes(q), a0); v = np.full_like(v, np.interp(0.5, UPS, v)) if fixed else v; law = (v < vc) != swap
        g = np.where(law[None, :], f_law(q["GB"], a0) + T.g_cold(arm, q, a0), np.maximum(q["GB"], 0) + T.g_cold("DB", q, a0))
        OK, W = q["OK"], q["W"]; r = np.where(OK, np.log10(q["GO"])[:, None] - lg(g), 0.0); Wm = np.where(OK, W[:, None], 0.0)
        a2, s = (Wm * r * r).sum(0), Wm.sum(0); k = int(np.argmin(a2 / np.maximum(s, 1e-300))); wr2 += a2[k]; ws += s[k]
        if detail is not None: detail.append((q, float(v[k]), float(np.interp(0.5, UPS, v)), bool(law[k]), float(UPS[k]), math.sqrt(a2[k] / s[k]), float(v.min()), float(v.max())))
    return math.sqrt(wr2 / ws)
# ---------------------------------------------------------------- hot systems: M_b(r) and the cold halo, reading L
E2 = lambda z: 0.315 * (1 + z) ** 3 + 0.685; RC70 = T.RC70
def halo(Mb500, R500, slope, Mst500, z, mode):
    """returns cold(<r) in Msun, r in kpc. L: 5.41 M_b(R200), gas slope beyond R500, stars constant. M5: M_b(R500) is everything. tr: traces (caller)"""
    rc = RC70 * E2(z); gas = Mb500 - Mst500; R2 = 1.5 * R500
    for _ in range(200):
        Mb2 = gas * (max(R2, R500) / R500) ** slope + Mst500 if mode != "M5" else Mb500; Rn = (3 * (1 + X) * Mb2 * MSUN / (800 * math.pi * rc)) ** (1 / 3) / KPC
        if abs(Rn / R2 - 1) < 1e-10: break
        R2 = math.sqrt(R2 * Rn)
    M200 = (1 + X) * Mb2; c = 5.71 * (M200 / (2e12 / 0.7)) ** -0.084 * (1 + z) ** -0.47
    return (lambda r: X * Mb2 * m(np.minimum(r, R2) * c / R2) / m(c)), R2, Mb2
def model(Mb, r, a0, v, vc, cold, H, swap=False):
    """total mass (Msun) at r kpc with baryons Mb inside; H = halo function"""
    law = (v < vc) != swap
    if not law: return Mb + float(H(r))
    M = 0.5 * Mb + math.sqrt(0.25 * Mb ** 2 + Mb * a0 * (r * KPC) ** 2 / G / MSUN)
    return M if cold == "none" else M + min(float(H(r)), 4 * math.pi / 3 * float(cold[4:]) * RC * (r * KPC) ** 3 / MSUN)
# groups, Lovisari+15
_l = [q.rstrip("\n").split("\t") for q in open(os.path.join(REPO, "real_research", "data", "lovisari2015_groups.tsv")) if not q.startswith("#")]; LOV = [dict(zip(_l[0], r)) for r in _l[1:]]
kvm = lambda M: 1.7e12 * (M / 1e14) ** 0.6
GRP = []
for d in LOV:
    f = {k: float(d[k]) for k in ("z", "R500_kpc", "M500_1e13", "Mgas500_1e12", "R2500_kpc", "M2500_1e13", "Mgas2500_1e12")}
    GRP.append(dict(name=d["name"], z=f["z"], R5=f["R500_kpc"], M5=f["M500_1e13"] * 1e13, g5=f["Mgas500_1e12"] * 1e12, R25=f["R2500_kpc"], M25=f["M2500_1e13"] * 1e13, g25=f["Mgas2500_1e12"] * 1e12))
FGAS = np.polyfit([math.log10(q["g5"]) for q in GRP], [math.log10(q["M5"]) for q in GRP], 1)          # LFX1's relation: log M500 on log Mgas500
def haloH(Mg500, R500, z, Mbf=None):                                                                    # reading H: M500 from FGAS, total NFW, cold = total - baryons
    M5 = 10 ** np.polyval(FGAS, math.log10(Mg500)); rc = RC70 * E2(z); R5 = (3 * M5 * MSUN / (2000 * math.pi * rc)) ** (1 / 3); M2 = 1.4 * M5
    for _ in range(200):
        c = 5.71 * (M2 / (2e12 / 0.7)) ** -0.084 * (1 + z) ** -0.47; R2 = (3 * M2 * MSUN / (800 * math.pi * rc)) ** (1 / 3); M2 = M5 * m(c) / m(R5 * c / R2)
    return lambda r: M2 * m(r * KPC * c / R2) / m(c)
def group_E(a0, vc, cold, s=0.75, low=0.0, mode="L", swap=False, R="25"):
    E = {}
    for q in GRP:
        st = kvm(q["M5"]); Mb5 = q["g5"] + st * max(1.0, s); v = float(vf(Mb5, a0)); r = q["R25"] if R == "25" else q["R5"]
        Mb = (q["g25"] + s * st) if R == "25" else Mb5; Mo = (q["M25"] if R == "25" else q["M5"]) * (1 - low); sl = math.log(q["g5"] / q["g25"]) / math.log(q["R5"] / q["R25"])
        if mode == "H": hf = haloH(q["g5"], q["R5"], q["z"]); H = lambda x: max(float(hf(x)) - Mb, 0.0)
        elif mode == "tr": H = lambda x: X * Mb
        else: H = halo(Mb5, q["R5"], sl, st * max(1.0, s), q["z"], mode)[0]
        E[q["name"]] = math.log10(Mo / model(Mb, r, a0, v, vc, cold, H, swap))
    return E
def gline(Ef, names=None):
    """FLP1's part 4 words on E(s, low)"""
    st = lambda E: (lambda a: (a[0], math.hypot(a[1], .05)))(med([E[n] for n in (names or E)])); B = {"s 0.5": st(Ef(s=.5)), "s 0.75": st(Ef()), "s 1": st(Ef(s=1.0)), "s 1.5": st(Ef(s=1.5)), "20 % lower": st(Ef(low=.2))}
    br = lambda q: q[0] > .10 and q[0] >= 3 * q[1]; fo = lambda q: abs(q[0]) <= .10 or abs(q[0]) <= 2 * q[1]
    return B, "BREAK" if all(br(v) for v in B.values()) else "FOLLOW" if fo(B["s 0.75"]) and fo(B["s 1"]) else "NO VERDICT"
# X-COP
QS = os.path.join(REPO, "closure_2026_11_06", "QX5_cluster_terms", "qx5.py"); src = open(QS).read(); Q = {"__file__": QS, "__name__": "qx5_lib"}; _a = sys.argv; sys.argv = [QS]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:src.index("XC, SP, EL, LE, GR = ")], QS, "exec"), Q)
sys.argv = _a; XC = Q["xcop"](); EL = Q["ellipticals"](); INFO = json.load(open(os.path.join(REPO, "real_research", "data", "xcop", "xcop_r500_ettori2019.json")))
from astropy.io import fits
XS = {}
for n in sorted({p["name"] for p in XC}):
    base = os.path.join(REPO, "real_research", "data", "xcop", n)
    with fits.open(f"{base}/{n}_fgas_profile.fits") as h: g = h[1].data; r5 = h[1].header["R500"]; gr, gM = np.array(g["RADIUS"], float) * r5, np.array(g["MGAS"], float)
    with fits.open(f"{base}/{n}_mstar.fits") as h: s_ = h[2].data; sr, sM = np.array(s_["RADIUS"], float), np.array(s_["MSTAR"], float)
    with fits.open(f"{base}/{n}_hydro_mass.fits") as h: hm = h[1].data; hr, hM = np.array(hm["RADIUS"], float), np.array(hm["M_FORW"], float)
    li = lambda x, X_, Y_: float(np.exp(np.interp(math.log(x), np.log(X_), np.log(Y_)))); g5 = li(r5, gr, gM); s5 = li(r5, sr, sM); lo = max(gr[0], 0.4 * r5); hi = min(gr[-1], r5)
    XS[n] = dict(R5=r5, z=INFO[n]["z"], Mb5=g5 + s5, st5=s5, g5=g5, slope=math.log(li(hi, gr, gM) / li(lo, gr, gM)) / math.log(hi / lo), R25=0.0, f=lambda x, gr=gr, gM=gM, sr=sr, sM=sM, li=li: li(x, gr, gM) + li(x, sr, sM), hr=hr, hM=hM, li=li)
def xcop(a0, vc, cold, mode="L", swap=False):
    o = []
    for p in XC:
        q = XS[p["name"]]; v = float(vf(q["Mb5"], a0))
        if mode == "H": hf = haloH(q["g5"], q["R5"], q["z"]); H = lambda x: max(float(hf(x)) - p["M_b"], 0.0)
        elif mode == "tr": H = lambda x: X * p["M_b"]
        else: H = halo(q["Mb5"], q["R5"], q["slope"], q["st5"], q["z"], mode)[0]
        o.append(math.log10(p["M_obs"] / model(p["M_b"], p["r_kpc"], a0, v, vc, cold, H, swap)))
    return np.array(o)
if __name__ == "__main__":
    P("NWT27 step 1, rows without a long harness. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n\n== controls")
    st7 = json.load(open(os.path.join(HERE, "..", "NWT7_capped_cold", "nwt7_g10a.json")))
    for f in FEET:
        a0 = A0[f]; d = max(abs(rms(1e9, c, a0) - st7["LAW" if c == "none" else c][f]) for c in COLD); control(f"G10a_vc_inf_{f}", d < 1e-9, f"NWT7's four stored values, worst {d:.1e}")
        ref = {"canonical": .467499, "alt": .434523}[f]; x0 = float(xcop(a0, 1e9, "none").mean()); control(f"XCOP_law_{f}", abs(x0 - ref) < 1e-3, f"law alone {x0:+.4f} vs GB1 {ref:+.4f}")
        fl = json.load(open(os.path.join(REPO, "closure_2026_12_21", "FLP1_flip_shape_galaxies_clusters", "flp1_a1.json")))["footings"][f]["per"]; E0 = group_E(a0, 1e9, "none"); d = max(abs(E0[n] - fl[n]["in"]["E"]) for n in E0); control(f"groups_law_{f}", d < 5e-4, f"law alone against FLP1's 20 groups, worst {d:.1e}; median {np.median(list(E0.values())):+.3f}")
    RN = json.load(open(os.path.join(REPO, "closure_2026_11_30", "RNP1_no_power_rows_reread", "rnp1_groups.json")))["foot"]
    for f in FEET:
        a0 = A0[f]; R = RES[f] = dict(grid={}); per = {q["name"]: q for q in RN[f]["primary"]["per"]}; SUB = [q["name"] for q in GRP if q["R25"] < (per[q["name"]]["R3"] or 0) and not per[q["name"]]["above"]]
        det = []; rms(1e9, "none", a0, detail=det); vS = np.array([t[2] for t in det]); vG = np.array([float(vf(q["g5"] + kvm(q["M5"]), a0)) for q in GRP]); vX = np.array([float(vf(q["Mb5"], a0)) for q in XS.values()])
        P(f"\n[{f}] law speeds: SPARC (Upsilon 0.5) fastest {np.sort(vS)[-6:].round(0)}; groups {np.sort(vG).round(0)}; X-COP {np.sort(vX).round(0)}"); R["v"] = dict(sparc=np.sort(vS)[-15:].tolist(), groups=vG.tolist(), xcop=vX.tolist())
        P(f"[{f}] vc   cold    | G10a (0.0660) side by node / fixed | X-COP mean (0.05) | groups median +- err at s 0.75, s 1 -> word (FLP1's subset of {len(SUB)}: median) | near v_c within 15 %: SPARC, groups, X-COP")
        for vc in VC[f]:
            near = [int((abs(v / vc - 1) <= .15).sum()) for v in (vS, vG, vX)]; side = [int((v >= vc).sum()) for v in (vS, vG, vX)]
            for c in COLD:
                g, gf = rms(vc, c, a0), rms(vc, c, a0, fixed=True); x = float(xcop(a0, vc, c).mean()); B, w = gline(lambda **k: group_E(a0, vc, c, **k)); sb = float(np.median([group_E(a0, vc, c)[n] for n in SUB]))
                R["grid"][f"{vc}|{c}"] = dict(g10a=g, g10a_fixed=gf, xcop=x, groups=B, gword=w, near=near, above=side)
                P(f"[{f}] {vc} {c:7s} | {g:.4f} / {gf:.4f} | {x:+.3f} | {B['s 0.75'][0]:+.3f} +- {B['s 0.75'][1]:.3f}, {B['s 1'][0]:+.3f} -> {w} ({sb:+.3f}) | {near} above v_c {side}")
        P(f"[{f}] at 353 / 372, cold none, other cold amounts (information):"); vc = VC[f][2]
        for mode, nm in (("L", "L: 5.41 M_b(R200)"), ("M5", "M_b(R500) is all the baryons"), ("tr", "cold traces the baryons"), ("H", "H: gas-scaled halo (fitted to these groups)")):
            B, w = gline(lambda **k: group_E(a0, vc, "none", mode=mode, **k)); y = xcop(a0, vc, "none", mode); e5 = float(np.median(list(group_E(a0, vc, "none", mode=mode, R="5").values()))); R["mode_" + mode] = dict(groups=B, gword=w, xcop=float(y.mean()), xrms=float(np.sqrt((y ** 2).mean())), g500=e5)
            bx = {k: float(np.mean([v for v, p in zip(y, XC) if abs(p["r_kpc"] / XS[p["name"]]["R5"] - k) < .03])) for k in (.1, .2, .3, .5, .7)}
            P(f"   {nm:44s} groups R2500 " + ", ".join(f"{k} {v[0]:+.3f}" for k, v in B.items()) + f" -> {w}; R500 {e5:+.3f} | X-COP mean {y.mean():+.3f} rms {np.sqrt((y**2).mean()):.3f}; by radius " + " ".join(f"{k}: {v:+.3f}" for k, v in bx.items()))
        # single galaxies near the step
        P(f"[{f}] single SPARC galaxies the step can reach (some Upsilon node above v_c 250 or 300): rms law everywhere -> with the step, side taken at the best node and at Upsilon 0.5")
        for vc in (250, 300):
            a, b = [], []; rms(vc, "none", a0, detail=a); rms(vc, "none", a0, fixed=True, detail=b); l = []
            for t0, ta, tb in zip(det, a, b):
                if t0[7] >= vc: l.append(f"{t0[0]['meta'].get('name', t0[0].get('name', '?'))} v {t0[2]:.0f} [{t0[6]:.0f}-{t0[7]:.0f}] {t0[5]:.3f} -> {ta[5]:.3f} (U {t0[4]:.2f} -> {ta[4]:.2f}, {'law' if ta[3] else 'cold'}); fixed {tb[5]:.3f} ({'law' if tb[3] else 'cold'})")
            P(f"   v_c {vc}: {len(l)} galaxies: " + "; ".join(l)); R[f"single_{vc}"] = l
        # the jump at v_c
        P(f"[{f}] the jump at v_c: log10 of total mass just above over just below, point baryons, z 0; radii 30, 100, 300 kpc and R200; law without cold (and with core100)")
        for vc in VC[f]:
            Mb = (vc * 1e3) ** 4 / (G * a0) / MSUN; H, R2, _ = halo(Mb, 1.0, 0.0, 0.0, 0.0, "M5"); J = {}
            for c in ("none", "core100"): J[c] = [math.log10(model(Mb, r, a0, 2, 1, c, H) / model(Mb, r, a0, 0, 1, c, H)) for r in (30, 100, 300, R2)]
            P(f"   {vc}: lg M_b {math.log10(Mb):.2f}, R200 {R2:.0f} kpc: " + " ".join(f"{v:+.3f}" for v in J["none"]) + "  (" + " ".join(f"{v:+.3f}" for v in J["core100"]) + ")"); R.setdefault("jump", {})[vc] = J
        e = np.array(list(group_E(a0, VC[f][2], "none").values())); P(f"   real scatter: groups' E at R2500 {1.4826*np.median(abs(e-np.median(e))):.3f} dex, SPARC rms {rms(1e9,'none',a0):.3f} dex")
        # central galaxies: X-ray ellipticals
        P(f"[{f}] X-ray ellipticals (QX5's seven, all centres of hot haloes), log10 M_obs / M_model at 2, 4, 8 R_e: whose v_f counts?"); oo = {}
        for e_ in EL:
            Mb = e_["Mbar"](1e9); v = float(vf(Mb, a0)); H = halo(Mb, 1.0, 0.0, 0.0, 0.0, "M5")[0]; k = [x_ * e_["Re"] for x_ in (2, 4, 8)]; ob = [e_["Mtot"](r) for r in k]
            oo[e_["name"]] = (v, [math.log10(o / model(e_["Mbar"](r), r, a0, 0, 1, "none", H)) for o, r in zip(ob, k)], [math.log10(o / model(e_["Mbar"](r), r, a0, 2, 1, "none", H)) for o, r in zip(ob, k)])
        P("   " + "; ".join(f"{n} v {v:.0f}: law " + "/".join(f"{x:+.2f}" for x in a) + ", Newton + own share " + "/".join(f"{x:+.2f}" for x in b) for n, (v, a, b) in oo.items())); P(f"   median: law {np.median([x for v, a, b in oo.values() for x in a]):+.3f}, Newton + own share {np.median([x for v, a, b in oo.values() for x in b]):+.3f}"); R["ell"] = oo
    RES["controls_bad"] = BAD; json.dump(RES, open(os.path.join(HERE, "nwt27_hot.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "nwt27_hot.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
