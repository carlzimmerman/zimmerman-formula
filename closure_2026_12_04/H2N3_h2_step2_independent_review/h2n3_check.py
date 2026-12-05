#!/usr/bin/env python3
"""H2N3 own numerical check of H2N2's bound V >= G (criteria FROZEN_CRITERIA.md, 3a8b8fdf5b, section 2).

Own finite-volume code; imports nothing from H2N1 / H2N2 / SSG1 / V3X / LSB1. Reads only:
  closure_2026_12_04/H2N2_h2_step2_analytic_bound/ckpt/bg_B{4,5}_<foot>_npd1000.npz (sha256 checked)
  action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json (f'' pieces, evaluated in mpmath)
  closure_2026_12_04/H2N1_h2_nonradial_pi6_at_p9/ckpt/spec_<foot>_<bg>_nd<nd>_l<l>_lo_dps30.json (V_min, R5 only)
Units (H2N1's for B4 / B5): lengths L*, K = 1, gamma_L = 1/2, q = Z / Z_b, M_T = 1/(1-|Y|), M_L = 1/(1-|Y|)^2.
Operator per l (cell values u, volumes W): V-form = W (A^-1 - L^-1) W + W diag(G), A with the TRUE anisotropic,
position-dependent H; A^-1 - L^-1 computed as Amat^-1 Dmat Lmat^-1 with Dmat = Lmat - Amat built from its own
coefficients (no cancellation).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys, json, math, hashlib, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
H2N2 = os.path.join(ROOT, "closure_2026_12_04", "H2N2_h2_step2_analytic_bound")
H2N1CK = os.path.join(ROOT, "closure_2026_12_04", "H2N1_h2_nonradial_pi6_at_p9", "ckpt")
FORM = os.path.join(ROOT, "action_search_2026_11_05", "AC21_smooth_3d", "iter_6_fast_decay", "form.json")
EPS = np.finfo(float).eps
DOM = {"B4": (1e-2, 1e4), "B5": (1.0, 1e6)}
C_H2N2 = {("B4", "canonical"): 2.727e-12, ("B4", "alt"): 5.691e-13, ("B5", "canonical"): 6.817e-7, ("B5", "alt"): 1.423e-7}
GAM = 0.5
LS = (1, 2, 3, 4, 8)
NDS = (16, 32, 64)

# ------------------------------------------------------------------------------------------- blend f'' (exact pieces)
mp.mp.dps = 50
_q = sp.symbols("q")
_form = json.load(open(FORM))
PIECES = []
for lo, hi, ex in _form["pieces"]:
    coeffs = sp.Poly(sp.sympify(ex), _q).all_coeffs()
    PIECES.append((mp.mpf(sp.Rational(lo).p) / sp.Rational(lo).q, mp.mpf(sp.Rational(hi).p) / sp.Rational(hi).q,
                   [mp.mpf(sp.Rational(c).p) / sp.Rational(c).q for c in coeffs]))


def fpp(qv):
    out = np.empty(len(qv))
    for i, qq in enumerate(qv):
        x = mp.mpf(float(qq))
        if x <= 0:
            out[i] = 0.0
        elif x >= 1:
            out[i] = 1.0
        else:
            for lo, hi, cs in PIECES:
                if lo < x <= hi:
                    out[i] = float(mp.polyval(cs, x))
                    break
    return out


# ------------------------------------------------------------------------------------------- backgrounds
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def load_bg(bg, foot):
    p = os.path.join(H2N2, "ckpt", f"bg_{bg}_{foot}_npd1000.npz")
    listed = {}
    for line in open(os.path.join(H2N2, "bg_copies_sha256.txt")):
        h, f = line.split()
        listed[os.path.basename(f)] = h
    ok = listed.get(os.path.basename(p)) == sha(p)
    d = dict(np.load(p, allow_pickle=False))
    return d, ok


def grid(r_in, r_out, nd):
    nc = int(round(math.log10(r_out / r_in) * nd))
    xf = np.linspace(math.log(r_in), math.log(r_out), nc + 1)
    return np.exp(xf), np.exp(0.5 * (xf[1:] + xf[:-1]))


def loginterp(xn, yn, xq):
    if np.all(yn > 0):
        return np.exp(np.interp(np.log(xq), np.log(xn), np.log(yn)))
    return np.interp(np.log(xq), np.log(xn), yn)


def profiles(B, bg, nd):
    slo, shi = DOM[bg]
    s, Y, sm, Zm, Zb = B["s"], B["Y"], B["smid"], B["Zm"], float(B["Zb"])
    rf, rc = grid(slo, shi, nd)
    sel = (sm >= slo / 2) & (sm <= shi * 2)
    q_c = loginterp(sm[sel], Zm[sel], rc) / Zb
    q_edge = float(loginterp(sm[sel], Zm[sel], np.array([shi]))[0] / Zb)
    seln = (s > 0) & (s >= slo / 2) & (s <= shi * 2)
    aY = np.abs(Y)
    Yf = np.interp(np.log(rf), np.log(s[seln]), aY[seln])
    Yc = np.interp(np.log(rc), np.log(s[seln]), aY[seln])
    # H2N1's bracket definition (for R5 only): mid-node |Y|, min over the domain of 1/(1-|Y|)
    Ym = np.abs(0.5 * (Y[1:] + Y[:-1]))
    dsel = (sm >= slo) & (sm <= shi)
    Mlo = float((1 / (1 - Ym[dsel])).min())
    raw = (s >= slo) & (s <= shi)
    return dict(rf=rf, rc=rc, q_c=q_c, q_edge=q_edge, Yf=Yf, Yc=Yc, Mlo=Mlo, maxY_raw=float(aY[raw].max()),
                maxY_grid=float(max(Yf.max(), Yc.max())))


def stiff(rf, rc, af, ac, l):
    """FV stiffness of -div(a grad) + l(l+1) b / r^2 (angular part factored), Neumann inner, Dirichlet outer."""
    n = len(rc)
    S = np.zeros((n, n))
    for k in range(1, n):
        c = af[k] * rf[k] ** 2 / (rc[k] - rc[k - 1])
        S[k - 1, k - 1] += c; S[k, k] += c; S[k - 1, k] -= c; S[k, k - 1] -= c
    S[n - 1, n - 1] += af[n] * rf[n] ** 2 / (rf[n] - rc[n - 1])
    S[np.arange(n), np.arange(n)] += ac * l * (l + 1) * (rf[1:] - rf[:-1])
    return S


def sym(X):
    return 0.5 * (X + X.T)


def case(P, l, G, mode="true", Mconst=None):
    rf, rc = P["rf"], P["rc"]
    n = len(rc)
    W = (rf[1:] ** 3 - rf[:-1] ** 3) / 3
    Wh = np.sqrt(W)
    Lm = stiff(rf, rc, np.ones(n + 1), np.ones(n), l)
    if mode == "true":
        Yf, Yc = P["Yf"], P["Yc"]
        Am = stiff(rf, rc, (1 - Yf) ** 2, 1 - Yc, l)
        Dm = stiff(rf, rc, Yf * (2 - Yf), Yc, l)
        Csc = Wh[:, None] * np.linalg.solve(Am, Dm @ np.linalg.solve(Lm, np.diag(Wh)))
    elif mode == "twinH":                                    # coefficients 1/M -> M: H = K/M <= K
        Yf, Yc = P["Yf"], P["Yc"]
        Am = stiff(rf, rc, 1 / (1 - Yf) ** 2, 1 / (1 - Yc), l)
        Dm = stiff(rf, rc, -Yf * (2 - Yf) / (1 - Yf) ** 2, -Yc / (1 - Yc), l)
        Csc = Wh[:, None] * np.linalg.solve(Am, Dm @ np.linalg.solve(Lm, np.diag(Wh)))
    elif mode == "bracket":                                  # H2N1's constant-M operator (M - 1) L-hat^-1
        Csc = (Mconst - 1) * Wh[:, None] * np.linalg.solve(Lm, np.diag(Wh))
    Csc = sym(Csc)
    V2 = Csc + np.diag(G)
    ev2 = np.linalg.eigvalsh(V2)
    lam2 = float(ev2[0]); d2 = n * EPS * float(np.abs(ev2).max())
    out = dict(n=n, lam2=lam2, delta2=d2)
    if np.all(G > 0):
        Sg = 1 / np.sqrt(G)
        evw = np.linalg.eigvalsh(sym(Sg[:, None] * Csc * Sg[None, :]))
        out.update(lamw=1 + float(evw[0]), deltaw=n * EPS * float(np.abs(evw).max()))
    return out


def h2n1_vmin(foot, bg, nd, l):
    p = os.path.join(H2N1CK, f"spec_{foot}_{bg}_nd{nd}_l{l}_lo_dps30.json")
    if not os.path.exists(p):
        return None
    return float(json.load(open(p))["V_min"])


def main(outp):
    t0 = time.time()
    res = dict(cases=[], calib=[], twins=[], bg={}, lines={})
    lines_ok = dict(R1=True, R2=True, R3=True, R4=True, R5=True)
    bite = {}
    for foot in ("canonical", "alt"):
        for bg in ("B4", "B5"):
            B, shaok = load_bg(bg, foot)
            P0 = profiles(B, bg, 16)
            c_edge = GAM * float(fpp(np.array([P0["q_edge"]]))[0])
            relc = abs(c_edge - C_H2N2[(bg, foot)]) / C_H2N2[(bg, foot)]
            res["bg"][f"{bg}|{foot}"] = dict(sha256_ok=shaok, q_edge=P0["q_edge"], c_edge=c_edge, c_H2N2=C_H2N2[(bg, foot)],
                                             c_rel=relc, maxY_raw=P0["maxY_raw"], Mlo=P0["Mlo"])
            if not (relc <= 0.01): lines_ok["R4"] = False
            if not (P0["maxY_raw"] < 1): lines_ok["R1"] = False
            bite[(bg, foot)] = dict(H_w=False, H_neg=0, H_n=0, G_all=True)
            for nd in NDS:
                P = profiles(B, bg, nd)
                if not (P["maxY_grid"] < 1): lines_ok["R1"] = False
                G = GAM * fpp(P["q_c"])
                cgrid = float(G.min())
                for l in LS:
                    o = case(P, l, G, "true")
                    r2 = o["lamw"] >= 1 - max(1e-9, 10 * o["deltaw"])
                    r3 = (o["lam2"] > 0) and (o["lam2"] >= cgrid * (1 - 1e-9) - 10 * o["delta2"])
                    lines_ok["R2"] &= bool(r2); lines_ok["R3"] &= bool(r3)
                    ob = case(P, l, G, "bracket", Mconst=P["Mlo"])
                    rec = dict(foot=foot, bg=bg, nd=nd, l=l, n=o["n"], c_grid=cgrid, lam2_true=o["lam2"], delta2=o["delta2"],
                               lamw_true=o["lamw"], deltaw=o["deltaw"], lam2_bracket_lo=ob["lam2"], R2=bool(r2), R3=bool(r3),
                               maxY_grid=P["maxY_grid"])
                    res["cases"].append(rec)
                    print(f"{foot:9s} {bg} nd{nd:3d} l{l} n{o['n']:4d} c_grid {cgrid:.4e} lam2 {o['lam2']:.6e} (d {o['delta2']:.1e}) "
                          f"lamw {o['lamw']:.12f} (d {o['deltaw']:.1e}) lam2_lo {ob['lam2']:.6e} R2 {r2} R3 {r3}", flush=True)
                    th = case(P, l, G, "twinH")
                    tg = case(P, l, -G, "true")
                    res["twins"].append(dict(foot=foot, bg=bg, nd=nd, l=l, twinH_lamw=th["lamw"], twinH_lam2=th["lam2"],
                                             twinG_lam2=tg["lam2"]))
                    bite[(bg, foot)]["H_w"] |= th["lamw"] < 1 - 1e-6
                    bite[(bg, foot)]["H_neg"] += int(th["lam2"] < 0); bite[(bg, foot)]["H_n"] += 1
                    bite[(bg, foot)]["G_all"] &= tg["lam2"] < 0
            # R5 calibration against H2N1's stored V_min (nd 16, 24; lo bracket; H2N1's grid formula)
            for nd in (16, 24):
                P = profiles(B, bg, nd)
                G = GAM * fpp(P["q_c"])
                for l in LS:
                    ref = h2n1_vmin(foot, bg, nd, l)
                    ob = case(P, l, G, "bracket", Mconst=P["Mlo"])
                    rel = None if ref is None else abs(ob["lam2"] - ref) / abs(ref)
                    ok = rel is not None and rel <= 1e-5
                    lines_ok["R5"] &= bool(ok)
                    res["calib"].append(dict(foot=foot, bg=bg, nd=nd, l=l, mine=ob["lam2"], h2n1=ref, rel=rel, ok=bool(ok)))
                    print(f"R5 {foot} {bg} nd{nd} l{l}: mine {ob['lam2']:.10e} H2N1 {ref} rel {rel}", flush=True)
    res["twin_bite"] = {f"{k[0]}|{k[1]}": v for k, v in bite.items()}
    twH = all(v["H_w"] for v in bite.values()); twG = all(v["G_all"] for v in bite.values())
    res["lines"] = dict(**lines_ok, TW_H_bites=bool(twH), TW_G_bites=bool(twG))
    res["seconds"] = round(time.time() - t0, 1)
    print("BG", json.dumps(res["bg"], indent=1))
    print("TWIN", json.dumps(res["twin_bite"], indent=1))
    print("LINES", res["lines"], "seconds", res["seconds"])
    json.dump(res, open(outp, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "h2n3_check.json"))
