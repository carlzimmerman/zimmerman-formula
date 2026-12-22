#!/usr/bin/env python3
"""TTG1 G14, second calculation (C4), sharing no program with the first except the likelihood: own growth equations for ordinary matter and cold dark energy below the horizon,
own line-of-sight sum for the lensing of the CMB (Limber), CAMB's lensing of its own unlensed spectra.     TTG1_SCRATCH=... python3 -B ttg1_lens.py  -> ttg1_lens.out ; exit 1 if a check fails.
Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json
sys.dont_write_bytecode = True
from ttg1_lib import *
import camb
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_07/F1A_primary_cmb_audit")); import f1a
OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
L6 = json.load(open(os.path.join(REPO, "closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_L6P.json"))); p = L6["pars"]; h = p["h"]; ob, oc = p["ob"], p["oc"]; Om = (ob + oc) / h ** 2; fb = ob / (ob + oc); Or = 4.18e-5 / h ** 2; ZI = 40.0
def cam(red=None, lens=True, nl=False):
    q = camb.CAMBparams(); q.set_cosmology(H0=100 * h, ombh2=ob, omch2=oc, tau=p["tau"], mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255); q.InitPower.set_params(As=math.exp(p["lnA"]) * 1e-10, ns=p["ns"]);
    if red is not None: q.set_matter_power(redshifts=red, kmax=60.0)
    if lens: q.set_for_lmax(7000, lens_potential_accuracy=1)      # as the record's own theory
    q.NonLinear = camb.model.NonLinear_lens if nl else camb.model.NonLinear_none      # after set_for_lmax, which otherwise switches it on
    return camb.get_results(q)
P("TTG1 second calculation of the law's effect on the CMB. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
r = cam([ZI * 1.02, ZI, ZI / 1.02, 0.0], lens=False); T = r.get_matter_transfer_data(); zz = np.array(r.transfer_redshifts); kh = T.transfer_data[0, :, 0] * h; iz = [int(np.argmin(abs(zz - q))) for q in (ZI * 1.02, ZI, ZI / 1.02, 0.0)]
tb, tc = [[T.transfer_data[j, :, i] * kh ** 2 for i in iz] for j in (2, 1)]                      # CAMB columns: 1 = cold, 2 = baryons (index from 0: k/h, cdm, b)
dx = math.log((1 + ZI / 1.02) / (1 + ZI * 1.02)); y0 = np.array([tb[1], (tb[2] - tb[0]) / -dx, tc[1], (tc[2] - tc[0]) / -dx])      # contrasts and their slopes in ln a at z = 40
k0 = np.geomspace(1e-4, 50, 160); Y0 = np.array([np.interp(np.log(k0), np.log(kh), q) for q in y0]); E2 = lambda a: Om / a ** 3 + Or / a ** 4 + 1 - Om - Or
r0 = r.get_matter_power_spectrum(minkh=1e-5, maxkh=85, npoints=3000); PR = np.interp(np.log(k0), np.log(r0[0] * h), r0[2][0] / h ** 3) / np.interp(np.log(k0), np.log(kh), fb * tb[3] + (1 - fb) * tc[3]) ** 2      # power per squared contrast, today
def grow(foot=None, n=8, w=1.0, off_range=False):
    """contrasts on (ln a, k); u over the standard pull per unit"""
    xs = np.linspace(-math.log(1 + ZI), 0, 241); last = [1.0]
    def extra(a, yb):
        """law's share for every wave; the slope is read at |grad phi| of ordinary matter's own waves yb (range term's weakening included), found here by its own loop"""
        if foot is None: return 0 * k0
        t = T4(h / 0.674 * math.sqrt(E2(a)), foot, n) * (0 if off_range else 1) * a ** 2; c = w * 1.5 * (h * 1e5 / MPC) ** 2 * ob / h ** 2 * MPC / a ** 2 / A0[foot] / math.sqrt(2 * math.pi ** 2); W = last[0]
        for _ in range(200):
            q = PR * yb ** 2 / (1 + t * W / k0 ** 2) ** 2; Wn = float(WM(max(c * math.sqrt(float(np.sum(0.5 * (q[1:] + q[:-1]) * np.diff(k0)))), 1e-30)))
            if abs(Wn / W - 1) < 1e-7: break
            W = math.sqrt(W * Wn)
        last[0] = W; return W / (1 + W * t / k0 ** 2)
    def f(x, y):
        a = math.exp(x); y = y.reshape(4, -1); e = E2(a); dl = -(3 * Om / a ** 3 + 4 * Or / a ** 4) / (2 * e); src = 1.5 * Om / a ** 3 / e; all_ = src * (fb * y[0] + (1 - fb) * y[2]); fr = 2 + dl
        return np.concatenate([y[1], -fr * y[1] + all_ + src * fb * y[0] * extra(a, y[0]), y[3], -fr * y[3] + all_])
    s = solve_ivp(f, (xs[0], 0), Y0.ravel(), t_eval=xs, method="DOP853", rtol=1e-7, atol=1e-12 * np.abs(Y0).max()); y = s.y.reshape(4, len(k0), len(xs)); ex = np.array([extra(math.exp(x), y[0][:, i]) for i, x in enumerate(xs)]).T
    return xs, y, fb * y[0] * (1 + ex) + (1 - fb) * y[2]
xs, S, pS = grow(); dm = lambda y: fb * y[0] + (1 - fb) * y[2]; tm0 = np.interp(np.log(k0), np.log(kh), fb * tb[3] + (1 - fb) * tc[3]); q = dm(S)[:, -1] / tm0; m = (k0 > 5e-3) & (k0 < 20); check("own growth, law off", abs(q[m] - 1).max() < 0.01, f"against CAMB today, k 0.005 to 20 per Mpc: within {100 * abs(q[m] - 1).max():.2f} per cent")
R = cam(np.concatenate([[0], np.geomspace(0.02, 30, 60)])); PK = R.get_matter_power_interpolator(nonlinear=False, hubble_units=False, k_hunit=False, var1="Weyl", var2="Weyl"); chis = np.linspace(0, R.conformal_time(0) - R.tau_maxvis, 2500); zs = R.redshift_at_comoving_radial_distance(chis); dc = chis[1] - chis[0]; cs, chis, zs = chis[-1], chis[1:-1], zs[1:-1]; ok = zs < 29.9
ls = np.unique(np.round(np.geomspace(2, 9000, 90)).astype(int)); win = ((cs - chis) / (chis ** 2 * cs)) ** 2
def share(ratio2):
    o = []
    for l in ls:
        k = (l + 0.5) / chis; g = ok & (k < 50) & (k > 1.1e-4); w_ = win[g] * PK.P(zs[g], k[g], grid=False) / k[g] ** 4; o.append(np.sum(w_ * ratio2(k[g], zs[g])) / np.sum(w_))
    return np.array(o)
RL = cam(); RN = cam(nl=True); X0 = {k: np.array(v) for k, v in L6["chi2"]["nuis"].items()}
def lensed(ra, R_=None):
    R_ = R_ or RL; clpp = R_.get_lens_potential_cls(R_.Params.max_l)[:, 0]; L_ = np.arange(len(clpp)); c = R_.get_lensed_cls_with_spectrum(clpp * np.interp(np.log(np.maximum(L_, 1)), np.log(ls), ra), lmax=7000, CMB_unit="muK"); return {"tt": c[:, 0], "ee": c[:, 1], "te": c[:, 3]}
def score(ra, R_=None): return f1a.PA(lensed(ra, R_), X0)
b = score(np.ones(len(ls))); bN = score(np.ones(len(ls)), RN); check("standard", abs(b["PA"] - L6["chi2"]["PA"]) < 0.05, f"chi^2 with an unchanged lensing spectrum {b['PA']:.3f} (record, linear lensing: {L6['chi2']['PA']:.3f}); with standard non-linear lensing {bN['PA']:.3f}")
SAVE = {}
RES = {}
EXTRA = "extra" in sys.argv        # only the variants of the web (web_<tag>.json in scratch) -> lens_ratio_extra.npz
for f in (() if EXTRA else FOOT):
    for n, w in ((8, 1.0), (8, 1 / 3), (8, 3.0), (10, 1.0)):
        x, y, pL = grow(f, n, w); rr = np.clip(pL / pS, 1e-3, None); sp = RectBivariateSpline(np.log(k0), x, np.log(rr)); ra = share(lambda k, z: np.exp(2 * sp(np.log(k), -np.log1p(z), grid=False))); g = score(ra); gN = score(ra, RN); SAVE[f"lin_{f}_n{n}_w{w:.4g}"] = ra; RES[f"{f}_n{n}_w{w:.4g}"] = dict(dchi2=g["PA"] - b["PA"], dchi2_nonlinear=gN["PA"] - bN["PA"], lens={int(l): float(np.interp(math.log(l), np.log(ls), ra)) for l in (30, 100, 200, 400, 800, 1500)})
        gm = {(k, z): 100 * float(np.interp(math.log(k), np.log(k0), (dm(y) / dm(S))[:, int(np.argmin(abs(x + math.log1p(z))))]) - 1) for k in (0.05, 0.2) for z in (2, 0)}; gg = 100 * float(np.interp(math.log(3), np.log(k0), (y[0] / S[0])[:, int(np.argmin(abs(x + math.log1p(3))))]) - 1); RES[f"{f}_n{n}_w{w:.4g}"].update(growth={f"{k}_{z}": v for (k, z), v in gm.items()}, gas=gg)
        P(f"[{f}] n {n}, web pull x {w:.2g}: chi^2 change {g['PA'] - b['PA']:+.3f} (on top of standard non-linear lensing {gN['PA'] - bN['PA']:+.3f}); lensing power over standard at L 30/100/200/400/800/1500: " + " / ".join(f"{v:.3f}" for v in RES[f'{f}_n{n}_w{w:.4g}']["lens"].values()) + f"; matter, per cent: k 0.05 z 2 {gm[.05, 2]:+.3f}, today {gm[.05, 0]:+.3f}, k 0.2 z 2 {gm[.2, 2]:+.3f}, today {gm[.2, 0]:+.3f}; gas k 3 z 3 {gg:+.3f}")
P("\nThe same with the law's pull read off the non-linear boxes (ttg1_web.json; above z 1.5 the linear recipe times the boxes' ratio to it at z 1.5), on standard non-linear lensing")
WB_ = json.load(open(os.path.join(HERE, "ttg1_web.json"))); kb, zb = np.log(np.array(WB_["k"])), np.array(WB_["z"]);
RQ = cam(np.concatenate([[0], np.geomspace(0.02, 30, 60)]), nl=True); RQ.Params.NonLinear = camb.model.NonLinear_both; PN = RQ.get_matter_power_interpolator(nonlinear=True, hubble_units=False, k_hunit=False, var1="Weyl", var2="Weyl")
def share_nl(lnR):
    o = []
    for l in ls:
        k = (l + 0.5) / chis; g = ok & (k < 50) & (k > 1.1e-4); w_ = win[g] * PN.P(zs[g], k[g], grid=False) / k[g] ** 4; o.append(np.sum(w_ * np.exp(lnR(np.log(k[g]), zs[g]))) / np.sum(w_))
    return np.array(o)
import glob as _g
for f, tag, WB_ in ([(f, "", WB_) for f in FOOT] if not EXTRA else [(f, "_" + os.path.basename(q)[4:-5], json.load(open(q))) for q in sorted(_g.glob(os.path.join(SCR, "web_*.json"))) for f in FOOT]):
    x, y, pL = grow(f, 8, 1.0); sp = RectBivariateSpline(np.log(k0), x, 2 * np.log(np.clip(pL / pS, 1e-3, None))); o_ = np.argsort(zb); T_ = np.array(WB_[f])[o_]; zo = zb[o_]
    def lnR(lk, z, T_=T_, zo=zo, sp=sp, join=True):
        lin = sp(lk, -np.log1p(z), grid=False); i = np.clip(np.interp(np.clip(lk, kb[0], kb[-1]), kb, np.arange(len(kb))), 0, len(kb) - 1.001); j = np.clip(np.interp(z, zo, np.arange(len(zo))), 0, len(zo) - 1.001); a, c = i.astype(int), j.astype(int); u, v = i - a, j - c; box = (1 - v) * ((1 - u) * T_[c, a] + u * T_[c, a + 1]) + v * ((1 - u) * T_[c + 1, a] + u * T_[c + 1, a + 1]); box = np.where(lk < kb[0], box * np.exp(2 * (lk - kb[0])), box); edge = sp(lk, np.full_like(z, -math.log1p(zo[-1])), grid=False); return np.where(z <= zo[-1], box, lin * (np.clip(box / np.maximum(edge, 1e-9), 0.3, 6.0) if join else 1.0))      # below the box the extra falls as k^2 (range term); beyond z 1.5 "box" holds its value at z 1.5
    ra = share_nl(lnR); SAVE[f"box_{f}{tag}"] = ra
    if EXTRA: print(f"box_{f}{tag}: lensing power over standard at L 100/200/400/800: " + " / ".join(f"{float(np.interp(math.log(l), np.log(ls), ra)):.3f}" for l in (100, 200, 400, 800)), flush=True); continue
    g = score(ra, RN); RES[f"box_{f}"] = dict(dchi2_nonlinear=g["PA"] - bN["PA"], lens={int(l): float(np.interp(math.log(l), np.log(ls), ra)) for l in (30, 100, 200, 400, 800, 1500)})
    ra0 = share_nl(lambda lk, z: lnR(lk, z, join=False)); P(f"[{f}] (with the plain linear recipe above z 1.5: " + " / ".join(f"{float(np.interp(math.log(l), np.log(ls), ra0)):.3f}" for l in (30, 100, 200, 400, 800, 1500)) + ")")
    P(f"[{f}] chi^2 change at the standard numbers {g['PA'] - bN['PA']:+.3f}; lensing power over standard at L 30/100/200/400/800/1500: " + " / ".join(f"{v:.3f}" for v in RES[f"box_{f}"]["lens"].values()))
if EXTRA: np.savez(os.path.join(SCR, "lens_ratio_extra.npz"), L=ls, **SAVE); sys.exit(0)
np.savez(os.path.join(SCR, "lens_ratio.npz"), L=ls, **SAVE); json.dump(RES, open(os.path.join(HERE, "ttg1_lens.json"), "w"), indent=1); P(f"checks failed: {BAD}"); open(os.path.join(HERE, "ttg1_lens.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
