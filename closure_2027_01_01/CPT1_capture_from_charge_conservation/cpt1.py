#!/usr/bin/env python3
"""CPT1 (FROZEN_CRITERIA.md, 8f71478973): capture from the conservation of charge. Known answers K1 to K5, T1 (loose pull over the threshold at turnaround, both footings),
T2 (SSP1's grade with the worst-case kept share, alt votes), rows shown, the word. Reads MTL1's program (and through it SSP1's) and FLS1's, read only.
python3 -B cpt1.py [S1|S2]     S1: threshold zero; S2: share lost 0.9 (sabotages)
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, os, sys
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); SAB = sys.argv[1] if len(sys.argv) > 1 else ""
LOG, OK = [], []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))
rng = np.random.default_rng(20270101)

# ---- the record's numbers
NAT, OM, H = 5.41, .315, .674; OL = 1 - OM; D0 = .08 / 1.08 * (0 if SAB == "S1" else 1)
GSI, MSUN, KPC = 6.6743e-11, 1.98892e30, 3.0856776e19; H0 = H * 100e3 / (KPC * 1e3); RHOC = 3 * H0**2 / (8 * math.pi * GSI)
A0 = dict(alt=1.1312e-10, canonical=9.3603e-11)
E_of = lambda z: math.sqrt(OM * (1 + z)**3 + OL)
t_of = lambda z: 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM) * (1 + z)**-1.5)
def z_turn(zf): tt = t_of(zf) / 2; return brentq(lambda z: t_of(z) - tt, zf, 1e4)
TH = 9 * math.pi**2 / 16
def ratio(Mp_sun, zf, foot):
    """loose charge's own pull at the edge of the top hat at turnaround, less its cosmic mean, over the threshold there"""
    zt = z_turn(zf); rho = TH * OM * RHOC * (1 + zt)**3; M = Mp_sun * MSUN; R = (3 * M / (4 * math.pi * rho))**(1 / 3)
    D = GSI * M * (NAT / (1 + NAT)) * (1 - 1 / TH) / R**2 / A0[foot]; thr = D0 * E_of(zt)
    return (D / thr if thr > 0 else float("inf")), zt, D, thr

# ---- K1: top hat in a matter-only universe (G = 1, background density 1/(6 pi t^2))
def tophat(di=1e-4, ti=1e-6):
    rb = lambda t: 1 / (6 * math.pi * t * t); Ri = 1.; M = 4 * math.pi / 3 * rb(ti) * (1 + di) * Ri**3; Hi = 2 / (3 * ti); vi = Hi * Ri * (1 - di / 3)
    f = lambda t, y: [y[1], -M / y[0]**2]; ta = lambda t, y: y[1]; ta.terminal, ta.direction = True, -1
    s1 = solve_ivp(f, [ti, 1e9], [Ri, vi], events=ta, rtol=1e-11, atol=1e-14); t1 = s1.t_events[0][0]; R1 = s1.y_events[0][0][0]
    cr = lambda t, y: y[0] - 1e-5 * R1; cr.terminal = True
    s2 = solve_ivp(f, [t1, 1e9], [R1, 0.], events=cr, rtol=1e-11, atol=1e-16); t2 = s2.t_events[0][0]
    return (M / (4 * math.pi / 3 * R1**3)) / rb(t1), t1 / t2

# ---- K2: E(D) as CAN1 writes it, and the source of y_0 on a sample field
EPS = .003
def Efun(D, d0):
    D = np.asarray(D, float); out = np.zeros_like(D)
    for i, x in np.ndenumerate(D):
        if x <= d0: continue
        g = lambda E: max(d0, E / (1 + E)) + EPS * E - x; out[i] = brentq(g, 0, 1e6)
    return out
def source(scale, d0=.0741):
    x = np.linspace(-5, 5, 201); X, Y = np.meshgrid(x, x, indexing="ij"); r2 = X**2 + Y**2
    Dx, Dy = -scale * X * np.exp(-r2 / 2), -scale * Y * np.exp(-r2 / 2); Dm = np.hypot(Dx, Dy) + 1e-300; E = Efun(Dm, d0)
    h = x[1] - x[0]; div = np.gradient(E * Dx / Dm, h, axis=0) + np.gradient(E * Dy / Dm, h, axis=1); return float(np.abs(div).max()), float(Dm.max())

# ---- K3: shells of cold and gas, one pull (Newton, round), same start; then a pressure on the gas
def shells(push=0., n=60, T=3.):
    r0 = np.linspace(.2, 1., n); mc = np.full(n, NAT / n / (1 + NAT)); mb = np.full(n, 1 / n / (1 + NAT))
    def f(t, y):
        rc, vc, rb_, vb = y[:n], y[n:2*n], y[2*n:3*n], y[3*n:]; ra = np.concatenate([rc, rb_]); ma = np.concatenate([mc, mb]); o = np.argsort(ra, kind="stable"); rs = ra[o]; cum = np.cumsum(ma[o]); Min = cum[np.searchsorted(rs, ra, side="right") - 1]     # all mass at this radius or inside (DEPARTURES.md, 1)
        g = -Min / np.maximum(ra, 1e-3)**2; return np.concatenate([vc, g[:n], vb, g[n:] + push / np.maximum(rb_, 1e-3)])
    v0 = .9 * np.sqrt(1 / r0); y0 = np.concatenate([r0, v0, r0, v0]); s = solve_ivp(f, [0, T], y0, rtol=1e-10, atol=1e-12, dense_output=True)
    worst_same, worst_ratio = 0., float("inf")
    for t in np.linspace(0, T, 61):
        y = s.sol(t); rc, rb_ = y[:n], y[2*n:3*n]; worst_same = max(worst_same, float(np.abs(rc - rb_).max()))
        for j in range(5, n):                                          # patch: the cold inside cold shell j, the gas inside that radius
            R = rc[j]; c = mc[rc <= R].sum(); b = mb[rb_ <= R].sum(); worst_ratio = min(worst_ratio, c / b if b > 0 else float("inf"))
    return worst_same, worst_ratio

# ---- D5: share of bits unbound by a sudden loss of a share f of the pull, isotropic; truncated singular isothermal sphere, Hernquist sphere
def lost_sis(f, n=400000):
    r = rng.uniform(0, 1, n) + 1e-9; phi = np.log(r) - 1.                     # V_c = 1, edge at 1, phi(1) = -1
    v = rng.normal(0, math.sqrt(.5), (n, 3)); v2 = (v**2).sum(1); b = v2 / 2 + phi < 0
    return float(((v2 / 2 + (1 - f) * phi > 0) & b).sum() / b.sum())
def _hern_sample(n):
    u = rng.uniform(0, 1, 4 * n); s = np.sqrt(u); r = s / (1 - s); r = r[r < 200][:n]; psi = 1 / (1 + r)     # G = M = a = 1
    fq = lambda q: (1 - q*q)**-2.5 * (3 * np.arcsin(q) + q * np.sqrt(1 - q*q) * (1 - 2*q*q) * (8*q**4 - 8*q*q - 3))
    out = np.empty(len(r)); todo = np.arange(len(r))
    while len(todo):
        vm = np.sqrt(2 * psi[todo]); x = rng.uniform(0, 1, len(todo)); v = x * vm; E = psi[todo] - v*v / 2
        w = x*x * fq(np.sqrt(np.clip(E, 1e-12, 1 - 1e-12))); wm = fq(np.sqrt(np.clip(psi[todo], 0, 1 - 1e-9)))
        ok = rng.uniform(0, 1, len(todo)) * wm < w; out[todo[ok]] = v[ok]; todo = todo[~ok]
    return r, out, psi
_HR = None
def lost_hern(f):
    global _HR
    if _HR is None: _HR = _hern_sample(200000)
    r, v, psi = _HR; return float((v*v / 2 - (1 - f) * psi > 0).mean())
FG = np.linspace(0, .95, 39); LS_SIS = np.array([lost_sis(f) for f in FG]); LS_HERN = np.array([lost_hern(f) for f in FG])
kept = lambda f, kind="sis": 1 - float(np.interp(f, FG, LS_SIS if kind == "sis" else LS_HERN))

# ---- MTL1's program, read only (its head up to its first printed line), and through it SSP1's
p = os.path.join(HERE, "..", "MTL1_what_the_metals_say_was_lost", "mtl1.py"); sys.argv = ["mtl1.py"]; M = {"__file__": p, "__name__": "mtl1_lib"}
exec(compile(open(p).read().split('P("MTL1: cold field')[0], p, "exec"), M)
name, Zs, NEED, amount, row, fw = M["name"], M["Zs"], M["NEED"], M["amount"], M["row"], M["fw"]
fin = {n: amount(n) / NAT for n in name}                                  # fell in over stars of today, MTL1's main count
share = lambda n: (.9 if SAB == "S2" else (1 - 1 / fin[n]) / (1 + NAT))

P("CPT1: capture from the conservation of charge; MTL1's bodies%s" % ("   SABOTAGE " + SAB if SAB else ""))
if not SAB:
    P("\nknown answers")
    d, t = tophat(); check("K1 top hat, matter only: turnaround at %.4f times the background density (9 pi^2/16 = %.4f), at %.4f of the collapse time" % (d, TH, t), abs(d / TH - 1) < .005 and abs(t - .5) < .005)
    lo, dlo = source(.05); hi, dhi = source(.5); check("K2 y_0's source: largest pull %.3f (below 0.0741): %.2e; largest pull %.3f (above): %.2e" % (dlo, lo, dhi, hi), lo == 0 and hi > 1e-3)
    ws, wr = shells(0.); check("K3 same pull, same start: cold and gas shells apart by at most %.1e; cold over gas in every patch at least %.6f (5.41)" % (ws, wr), ws < 1e-10 and abs(wr - NAT) < 1e-9)
    ws2, wr2 = shells(.15); check("K3 with a pressure on the gas: shells apart by up to %.3f; cold over gas in every patch at least %.4f (must be >= 5.41)" % (ws2, wr2), wr2 >= NAT - 1e-9 and ws2 > 1e-3)
    r_rest = 1 - 0; c_half = lost_sis(0.)
    Gk, Mk, rk = 1., 1., 1.; circ = lambda f: (Gk*Mk/rk)/2 - (1-f)*Gk*Mk/rk
    check("K4 circular orbit: energy after a loss of 0.499, 0.500, 0.501: %+.4f, %+.4f, %+.4f; a bit at rest after 0.99: %+.3f; SIS with no loss loses %.4f" % (circ(.499), circ(.5), circ(.501), -(1-.99)*Gk*Mk/rk, c_half), circ(.499) < 0 <= circ(.5) and circ(.501) > 0 and c_half == 0)
    g, n, w, s, off = row("", [amount(k) for k in name], show=False); check("K5 kept share 1 gives back MTL1's main row: G %+.3f, %d far off (+0.086, 3)" % (g, n), abs(g - .086) < .0015 and n == 3)

P("\nD5, worst case: share of bits unbound by a sudden loss of a share f of the pull, isotropic")
for f in (.05, .1, .156, .3, .5, .9): P("  f %.3f: truncated isothermal sphere %.4f, Hernquist sphere %.4f" % (f, 1 - kept(f), 1 - kept(f, "hern")))

P("\nT1: loose pull over the threshold at turnaround (z_f 6 ultra-faint, 3 classical)")
T1 = {}
for foot in ("alt", "canonical"):
    worst = {}
    for lab, mp in (("MTL1's count", lambda n, z: (1 + NAT) * fin[n] * z["Ms"]), ("need for 2 per cent", lambda n, z: (1 + NAT) / NAT * NEED[n][0] * z["Ms"]), ("10 x the need", lambda n, z: 10 * (1 + NAT) / NAT * NEED[n][0] * z["Ms"])):
        rs = [(ratio(mp(n, z), 3 if z["classical"] else 6, foot), n) for n, z in zip(name, Zs)]; mx = max(rs, key=lambda q: q[0][0]); worst[lab] = mx[0][0]
        P("  %-9s %-20s largest %.4f (%s: patch %.2e Msun, turnaround z %.1f, pull %.4f a0, threshold %.3f); smallest %.5f" % (foot, lab, mx[0][0], mx[1], mp(mx[1], Zs[name.index(mx[1])]), mx[0][1], mx[0][2], mx[0][3], min(q[0][0] for q in rs)))
    T1[foot] = worst
t1_ok = all(T1[f]["MTL1's count"] < 1 for f in T1); t1_frag = all(T1[f]["10 x the need"] < 1 for f in T1)

P("\nT2: SSP1's grade with the worst-case kept share")
Xw = [amount(k) * kept(share(k)) for k in name]; Xh = [amount(k) * kept(share(k), "hern") for k in name]
P("  share lost f: %.4f to %.4f, kept (isothermal) %.4f to %.4f" % (min(share(k) for k in name), max(share(k) for k in name), min(kept(share(k)) for k in name), max(kept(share(k)) for k in name)))
g, n, w, s, off = row("", Xw, show=False); P("  alt, isothermal worst case: G %+.3f (measured over predicted %.2f), %d of 26 far off: %s" % (g, 10**g, n, w))
pays = lambda g, w: w == "THE WEIGHT COMES OUT" and abs(g - .078) <= .02; t2_ok = pays(g, w)
gh, nh, wh, _, _ = row("", Xh, show=False); P("  alt, Hernquist worst case:  G %+.3f (%.2f), %d far off: %s" % (gh, 10**gh, nh, wh)); t2_frag = pays(gh, wh) == t2_ok
if SAB == "S2": P("SABOTAGE S2: %s (must be TOO LIGHT)" % w); open(os.path.join(HERE, "cpt1_S2.out"), "w").write("\n".join(LOG) + "\n"); sys.exit()
P("  satellite          stars      fell in/stars  share lost  kept   X by the rule   X worst case   need 2 %")
for i in sorted(range(26), key=lambda i: -Zs[i]["Ms"]): k = name[i]; P("  %-17s %9.3g   %8.0f      %.4f    %.4f   %7.0f        %7.0f       %5d" % (k, Zs[i]["Ms"], fin[k], share(k), kept(share(k)), amount(k), Xw[i], NEED[k][0]))
deriv = os.path.exists(os.path.join(HERE, "build.out")) and "exit 0" in open(os.path.join(HERE, "build.out")).read() and "sorry" not in open(os.path.join(HERE, "CPT1.lean")).read().replace("lines with sorry", "")
if SAB == "S1": W = "CAPTURE NOT DERIVED" if not t1_ok else "CAPTURE DERIVED"; P("SABOTAGE S1: %s (must be CAPTURE NOT DERIVED)" % W); open(os.path.join(HERE, "cpt1_S1.out"), "w").write("\n".join(LOG) + "\n"); sys.exit()

P("\nshown, no vote")
gc, nc, wc, _, _ = row("", Xw, "canonical", show=False); P("  canonical, isothermal worst case: G %+.3f (%.2f), %d far off: %s" % (gc, 10**gc, nc, wc))
gc0, nc0, wc0, _, _ = row("", [amount(k) for k in name], "canonical", show=False); P("  canonical, kept share 1: G %+.3f (%.2f), %d far off: %s" % (gc0, 10**gc0, nc0, wc0))
# FLS1's 31
p2 = os.path.join(HERE, "..", "FLS1_where_the_satellites_floor_ends", "fls1.py"); sys.argv = ["fls1.py"]; F = {"__file__": p2, "__name__": "fls1_lib"}; exec(compile(open(p2).read().split("\ndef save():")[0], p2, "exec"), F)
def metal(z):
    x = z["row"]; nn = F["num"]; f = nn(x["metallicity_spectroscopic"]); s_ = nn(x["metallicity_spectroscopic_sigma"]); u = nn(x["metallicity_spectroscopic_sigma_ul"]); s_ = s_ if s_ == s_ else u if u == u else .4
    return NAT * max(1., .97 / .6 / (10**(f + .4) * math.exp((math.log(10) * s_)**2 / 2)))
Z31 = F["vary"](F["table"]()); a0 = F["FOOT"]["alt"]; X31 = [metal(z) for z in Z31]; X31w = [x * kept((1 - NAT / x) / (1 + NAT)) for x in X31]
cls = lambda z: bool(z.get("classical", z["Ms"] > 1e5))
for foot in ("alt", "canonical"): r31 = [(ratio((1 + NAT) * x / NAT * z["Ms"], 3 if cls(z) else 6, foot)[0], z["name"]) for z, x in zip(Z31, X31)]; P("  FLS1's 31, T1 %s: largest %.4f (%s)" % (foot, *max(r31)))
s31 = [F["spread_mc"](z, F["parts"](z, a0), np.minimum(F["parts"](z, a0)["mcF"], x * z["Ms"])) for z, x in zip(Z31, X31w)]; g31, n31, N31, c31 = F["carry"](Z31, s31)
P("  FLS1's 31, alt, isothermal worst case: %.2f (G %+.3f), %d far off: %s (MTL1 with kept share 1: 1.26, +0.099, 5, does not carry)" % (10**g31, g31, n31, "carries" if c31 else "does not carry"))
for k in ("crater_2", "antlia_2"):
    i = [z["name"] for z in Z31].index(k); P("  %s: X by metals %.0f, worst case kept %.0f; its stars ask for %s. Gas blown out cannot take charge away (D5); only tides could" % (k, X31[i], X31w[i], {"crater_2": 7, "antlia_2": 29}[k]))
# Milky Way, cluster
for lab, y in (("low yield", .97), ("high yield", 2.05)):
    Ms_, Mg_ = 54e9, 12e9; Min = max(Ms_ + Mg_, y / .6 * Ms_); mp = (1 + NAT) * Min
    for foot in ("alt", "canonical"): q = ratio(mp, 1, foot); P("  Milky Way, %s, %s: patch %.2e Msun, turnaround z %.2f, T1 %.4f; share lost %.3f, kept %.4f" % (lab, foot, mp, q[1], q[0], (1 - (Ms_ + Mg_) / Min) / (1 + NAT), kept((1 - (Ms_ + Mg_) / Min) / (1 + NAT))))
for foot in ("alt", "canonical"): q = ratio(1e15, 1, foot); P("  X-COP cluster 1e15 Msun, z_f 1, %s: turnaround z %.2f, T1 %.3f (LPT1's late crossing is after turnaround, inside the body)" % (foot, q[1], q[0]))
for foot in ("alt", "canonical"): q = ratio(1e11, 1, foot); P("  gas-rich ultra-diffuse galaxy, patch 1e11 Msun, z_f 1, %s: T1 %.4f; capture gives X >= 5.41, measured 2.1 (1.1 to 3.6): BROKEN unless tides or tilts" % (foot, q[0]))

ALL = all(OK)
if not ALL: W = "NOT EVALUABLE"
elif not (deriv and t1_ok): W = "CAPTURE NOT DERIVED"
elif t2_ok: W = "CAPTURE DERIVED, AND IT PAYS"
else: W = "CAPTURE DERIVED, BUT IT DOES NOT PAY"
frag = [] if t1_frag else ["T1 at 10 x the need"]; frag += [] if t2_frag else ["Hernquist kept share"]
P("\nLean build clean: %s; T1 below 1 for all 26 on both footings: %s; T2 pays: %s" % (deriv, t1_ok, t2_ok))
P("WORD: %s%s" % (W, ", FRAGILE (%s)" % "; ".join(frag) if frag and ALL else "")); P("checks: %d of %d pass" % (sum(OK), len(OK)))
P("CPT1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(os.path.join(HERE, "cpt1.out"), "w").write("\n".join(LOG) + "\n")
