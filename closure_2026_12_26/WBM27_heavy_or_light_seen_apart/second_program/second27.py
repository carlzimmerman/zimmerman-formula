"""WBM27, second program, written blind from FROZEN_CRITERIA.md alone. Mass ratios of companions Gaia DR4 shows apart. No motions are read. Information only; adopts nothing."""
import sys, pathlib; sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.stats import chi2
ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "closure_2026_12_25/WBM20_companion_census"))
from wbm20_hide import mass  # MG to suns; nothing else is used from there
G = np.random.default_rng(2727); OLD, HVY = .35, .59; BINS = np.array([.1, .3, .5, .7, .9, 1.0])

# ---------- stars and companions
z = np.load(ROOT / "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract/stage_A.npz")
p = z["parallax"]; k = p > 10; ra, de, p, ep, g, c = (z[n][k].astype(float) for n in ("ra", "dec", "parallax", "parallax_error", "phot_g_mean_mag", "bp_rp"))
MG = g + 5 * np.log10(p / 100)
star = np.where((p > 1000 / 70) & (ep < .02 * p) & (MG > 4) & (MG < 12) & (g > 5) & (MG > 2.1 * c + .4) & (MG < 9.5 + 2.9 * c))[0]
print(f"stars {len(star)} (page: 57276)")
xyz = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
AS = np.pi / 648000; tree = cKDTree(xyz(ra, de))

def pairs(shift=0., once=True):
    pos = xyz(ra[star], de[star] + shift); got = tree.query_ball_point(pos, 1000 * p[star] / 1000 * AS)
    i = np.repeat(star, [len(x) for x in got]); j = np.concatenate([np.array(x, int) for x in got]); w = np.repeat(np.arange(len(star)), [len(x) for x in got])
    sep = 2 * np.arcsin(np.linalg.norm(pos[w] - tree.data[j], axis=1) / 2) / AS; au = sep * 1000 / p[i]
    ok = (i != j) & (g[j] > g[i]) & (g[j] - g[i] < 7) & (sep >= 1.3) & (au >= 25) & (au < 1000) & (abs(p[i] - p[j]) < 6 * np.hypot(ep[i], ep[j]) + .1 * p[i])
    i, j, sep, au = i[ok], j[ok], sep[ok], au[ok]; o = np.lexsort((sep, j)); u = o[np.r_[True, np.diff(j[o]) > 0]] if once else np.arange(len(j)); return i[u], j[u], sep[u], au[u]  # each companion once, for the star nearest to it on the sky

ZONES = [(25, 50), (50, 100), (100, 200), (200, 500), (500, 1000)]
I, J, SEP, AU = pairs(); cnt = lambda a: [int(((a >= l) & (a < h)).sum()) for l, h in ZONES]
print("companions at", ZONES, ":", cnt(AU), "(page: 68, 632, 1229, 1492, 877); moved by one degree:", cnt(pairs(1.)[3]), "(page: 0 0 0 3 2)")
print("the same, a companion counted for every brighter star near it:", cnt(pairs(0., False)[3]))
D = 1000 / p[I]; M1 = mass(MG[I]); mj = g[J] + 5 * np.log10(p[I] / 100); Q = mass(mj) / M1; DM = g[J] - g[I]
WD = mj > 9.5 + 2.9 * c[J]  # no colour: False, kept
print(f"white-dwarf-looking companions {WD.sum()}, companions without colour {np.isnan(c[J]).sum()}")

# ---------- the law: share 1-t as q^g on 0.1 to 1, share t even on 0.9 to 1; both shares are of companions between 0.1 and 1
F = lambda a, b, s: np.where(abs(s + 1) < 1e-7, np.log(b / a), (b ** (s + 1) - a ** (s + 1)) / np.where(abs(s + 1) < 1e-7, 1, s + 1))
def over(x, s, t): return (1 - t) * F(np.maximum(x, .1), 1., s) / F(.1, 1., s) + t * np.clip((1 - np.asarray(x)) / .1, 0, 1)
def lnl(q, L, s, t): return np.log((1 - t) * q ** s / F(.1, 1., s) + t * 10 * (q > .9)) - np.log(over(L, s, t))
gs, ts = np.arange(-3, 4.01, .1), np.arange(0, .7, .02)
def fit(q, L):
    A = np.array([[lnl(q, L, s, t).sum() for t in ts] for s in gs]); a, b = np.unravel_index(A.argmax(), A.shape)
    r = minimize(lambda x: -lnl(q, L, x[0], x[1]).sum(), [gs[a], ts[b]], bounds=[(-4, 5), (0, .9)], method="L-BFGS-B"); s, t = r.x
    W = np.exp(A - A.max()); W /= W.sum(); S_ = np.array([[over(.5, s_, t_) for t_ in ts] for s_ in gs])
    sd = lambda X: np.sqrt((W * X ** 2).sum() - (W * X).sum() ** 2)
    return dict(S=float(over(.5, s, t)), g=s, t=t, eS=sd(S_), eg=sd(gs[:, None] + 0 * ts), et=sd(ts + 0 * gs[:, None]), n=len(q))
def take(lo, hi, m=(.4, 1.), sep=1.3, dm=7., f=1., wd=True, dist=(0, 99)):
    q = np.minimum(Q * f, 1); L = np.maximum(np.maximum(.1, .08 / M1), f * mass(MG[I] + dm) / M1)
    k = (AU >= lo) & (AU < hi) & (M1 >= m[0]) & (M1 < m[1]) & (SEP >= sep) & (DM < dm) & (q >= L) & (L < .9) & (wd | ~WD) & (D >= dist[0]) & (D < dist[1])
    return q[k], L[k]
def nolaw(q, L):
    """share over 0.5 AMONG THOSE OVER THE LOWEST LIMIT OF ANY STAR (about 0.2 here, not 0.1), no law: product-limit (Lynden-Bell) estimate; at each q only the stars whose lowest q lies under it are asked"""
    x = np.sort(q[q <= .5]); R = np.searchsorted(np.sort(L), x, "right") - np.searchsorted(np.sort(q), x, "left"); return np.prod(1 - 1 / np.maximum(R, 2))
def binned(q, L):
    """the same bin by bin: five bins, each flat inside, each raised by the part of it the stars' limits leave open; nan if the lowest bin is open to under 10 per cent on average (or a bin holds nothing to weigh)"""
    lo, hi = BINS[:-1], BINS[1:]; C = np.clip((hi - np.maximum(L[:, None], lo)) / (hi - lo), 0, 1); n = np.histogram(q, np.r_[lo, 1.0001])[0]; P = n / n.sum()
    if C[:, 0].mean() < .1: return np.nan
    for _ in range(500): P = n / (C / (C @ P)[:, None]).sum(0); P /= P.sum()
    return P[2:].sum()
def boot(f, q, L): return f(q, L), np.nanstd([f(q[i], L[i]) for i in G.integers(0, len(q), (200, len(q)))])
def k2(q, L, r):
    P = np.array([(over(np.maximum(a, L), r["g"], r["t"]) - over(np.maximum(b, L), r["g"], r["t"])) / over(L, r["g"], r["t"]) for a, b in zip(BINS[:-1], BINS[1:])]).sum(1)
    n = np.histogram(q, np.r_[BINS[:-1], 1.0001])[0]; x = ((n - P) ** 2 / P).sum(); return n, P, x, chi2.sf(x, 2)

VAR = dict(two_arcsec=dict(sep=2.), no_white_dwarfs=dict(wd=False), under_5_mag=dict(dm=5.), masses_up_10=dict(f=1.1), masses_down_10=dict(f=.9))
line = lambda r: f"n {r['n']:5d}  S {r['S']:.3f} +- {r['eS']:.3f}  g {r['g']:+.2f} +- {r['eg']:.2f}  t {r['t']:.3f} +- {r['et']:.3f}"
def word(S, e):
    a, b = abs(S - OLD) / e, abs(S - HVY) / e
    return "AS THE OLD LAW" if a <= 2 and b >= 3 else "HEAVY, AS WBM23 SAID" if b <= 2 and a >= 3 else "BETWEEN" if min(a, b) >= 3 and OLD < S < HVY else "CANNOT TELL"
RES = {}
print("\nstars of 0.4 to 1.0 suns; the total error counts the rows of section 3 (half their range, the main fit among them)")
for lo, hi in [(25, 100), (100, 200), (200, 500), (500, 1000), (100, 500)]:
    q, L = take(lo, hi); r = fit(q, L); rows = {n: fit(*take(lo, hi, **v)) for n, v in VAR.items()}; s = [r["S"]] + [x["S"] for x in rows.values()]
    r["sys"] = (max(s) - min(s)) / 2; r["tot"] = np.hypot(r["eS"], r["sys"]); r["rows"] = rows; RES[lo, hi] = r; n, P, x, pr = k2(q, L, r); a, e = boot(binned, q, L); kl, ke = boot(nolaw, q, L)
    r["p"] = pr; r["free"] = a, e
    s = [a] + [binned(*take(lo, hi, **v)) for v in VAR.values()]; r["fsys"] = (np.nanmax(s) - np.nanmin(s)) / 2; lm = L.min()
    print(f"{lo:4d}-{hi:<4d} {line(r)}  rows {r['sys']:.3f}  total {r['tot']:.3f}\n          bins {n.tolist()}  law {np.round(P, 1).tolist()}  chi2 {x:.2f}, chance {pr:.4f}; raw share over 0.5 {np.mean(q > .5):.3f}\n          counted, bin by bin: {a:.3f} +- {e:.3f}, rows {r['fsys']:.3f}, total {np.hypot(e, r['fsys']):.3f}; lowest limit of any star {lm:.2f}, middle one {np.median(L):.2f}: share over 0.5 of those over {lm:.2f}, product-limit {kl:.3f} +- {ke:.3f}, the fitted law says {over(.5, r['g'], r['t']) / over(lm, r['g'], r['t']):.3f}")
m = RES[25, 100]

q, L = take(25, 100); from scipy.optimize import brentq
for n, S in (("0.35", OLD), ("0.59", HVY)):
    s_ = brentq(lambda s: over(.5, s, 0.) - S, -2, 2); _, P, x, pr = k2(q, L, dict(g=s_, t=0.)); print(f"a plain law with S {n} (g {s_:+.2f}, t 0) would show, 25-100: {np.round(P, 1).tolist()}, share over 0.5 {P[2:].sum() / P.sum():.3f} (seen {np.mean(q > .5):.3f})")
print("\nK1 planted laws, 60 made-up samples each, with the 25 to 100 au stars' own limits"); _, L0 = take(25, 100); K1 = True
def draw(L, s, t):  # by rejection of the law on 0.1 to 1
    q = np.zeros(len(L)); w = np.arange(len(L))
    while len(w):
        u = G.random(len(w)); x = np.where(G.random(len(w)) < t, G.uniform(.9, 1, len(w)), (.1 ** (s + 1) + u * (1 - .1 ** (s + 1))) ** (1 / (s + 1))); ok = x >= L[w]; q[w[ok]] = x[ok]; w = w[~ok]
    return q
def quick(q, L):
    r = min((minimize(lambda x: -lnl(q, L, *x).sum(), x0, bounds=[(-4, 5), (0, .9)], method="L-BFGS-B") for x0 in ((-.5, .05), (.5, .2))), key=lambda r: r.fun); return float(over(.5, *r.x))
for s in (-.9, -.4, .1):
    for t in (0., .1):
        S = [quick(draw(L0, s, t), L0) for _ in range(60)]; d = np.mean(S) - over(.5, s, t); K1 &= abs(d) < .03; print(f"  g {s:+.1f} t {t:.1f}: put in {over(.5, s, t):.3f}, back {np.mean(S):.3f}, scatter {np.std(S):.3f}, off {d:+.3f}")
a, b = fit(*take(100, 500, dist=(0, 40))), fit(*take(100, 500, dist=(40, 99))); k3 = (a["S"] - b["S"]) / np.hypot(a["eS"], b["eS"])
print(f"K1 {'pass' if K1 else 'FAIL'}\nK2 chance {m['p']:.4f} {'pass' if m['p'] > .01 else 'FAIL: the count bin by bin is used'}\nK3 {'pass' if abs(k3) < 2.5 else 'FAIL'}: under 40 pc {line(a)}\n         beyond      {line(b)}; {k3:+.2f} errors")

law = m["p"] > .01; good = K1 and abs(k3) < 2.5; ROWS = {**VAR, **dict(all_masses=dict(m=(0, 9)), suns_02_04=dict(m=(.2, .4)), au_50_100=dict(lo=50))}
print("\nrows, 25 to 100 au; error of a row: its own and the rows term of the main sample")
for name, use in (("with the law", True), ("counted share, bin by bin", False)):
    y = m["sys"] if use else m["fsys"]; S0, e0 = (m["S"], m["eS"]) if use else m["free"]; T = np.hypot(e0, y); W = word(S0, T) if good else "CANNOT TELL"; frag = []
    print(f" {name}: main {S0:.3f} +- {T:.3f}  {W}")
    for n, v in ROWS.items():
        v = dict(v); q, L = take(v.pop("lo", 25), 100, **v); r = fit(q, L); a, e = (r["S"], r["eS"]) if use else boot(binned, q, L); w = "cannot be counted: lowest bin shut" if np.isnan(a) else word(a, np.hypot(e, y)) if good else "CANNOT TELL"; frag += [n] if w != W and not np.isnan(a) else []
        print(f"   {n:16s} {line(r) if use else f'n {len(q):5d}  S {a:.3f} +- {e:.3f}'}  {w}")
    print(f"   {'WORD' if use == law else '(not the one section 4 asks for)'}: {W}{', FRAGILE (' + ', '.join(frag) + ')' if frag else ''}; {(S0 - OLD) / T:+.1f} errors from 0.35, {(S0 - HVY) / T:+.1f} from 0.59")
o = RES[100, 500]; print(f"run with separation S(25-100) - S(100-500) = {m['S'] - o['S']:+.3f}: {(m['S'] - o['S']) / np.hypot(m['eS'], o['eS']):+.2f} fit errors, {(m['S'] - o['S']) / np.hypot(m['tot'], o['tot']):+.2f} total errors")
# the other way to read "a share t of near twins": a share of those over the star's own lowest q
def alt(q, L): r = minimize(lambda x: -np.log((1 - x[1]) * q ** x[0] / F(L, 1., x[0]) + x[1] * 10 * (q > .9)).sum(), [-.3, .05], bounds=[(-4, 5), (0, .9)], method="L-BFGS-B").x; return float(over(.5, *r)), *r
print("t read as a share of companions over each star's own limit, 25-100: S %.3f g %+.2f t %.3f; 100-500: S %.3f g %+.2f t %.3f" % (*alt(*take(25, 100)), *alt(*take(100, 500))))
