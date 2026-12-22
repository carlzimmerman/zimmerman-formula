#!/usr/bin/env python3
"""NWT6 graded run of one member per footing, the same at all three fields:  nwt6.py canonical|alt [MUTATE]
F = Q(a) + |b - beta(a) a|^2 (sigma = +1), beta = C / (1 + (a/5)^2), C = 1.03 canonical, 1.15 alt (units a0). MUTATE: beta = 0 (QUMOND)."""
from nwt6_lib import *
import json, time
from scipy.interpolate import CubicSpline
FT = sys.argv[1]; MUT = "MUTATE" in sys.argv; TAG = f"{FT}{'_MUTATE' if MUT else ''}"; T0 = time.time(); OUT, FAILS, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"  [{'PASS' if ok else 'FAIL'}] {n}: {m}")
    if not ok: FAILS.append(n)
B1 = Beta({"canonical": 1.03, "alt": 1.15}[FT], 5.0, 1.0, 2.0, 1); BE = None if MUT else B1
g = Grid(nr=1000, nth=96, lmax=40); g2 = Grid(nr=2000, nth=192, lmax=80); fe = lambda x: x * 1e-10 / A0[FT]
P(f"NWT6 [{TAG}] member: {BE if BE else 'beta = 0'}; information only; changes no gate word; footings never pooled")

P("\n== Member conditions and controls")
aa = np.geomspace(1e-8, 1e10, 3000)[:, None]; ss = np.linspace(0, 1, 201)[None, :]; tm = {l.name: float(np.min(Tresp(l, BE, aa, ss) / l.nu(aa))) for l in (FORMB, ROUTEA)}
check("attractive", min(tm.values()) > 0, f"min T(s)/nu over fields and angles: form B {tm['formB']:.3f}, Route A {tm['routeA']:.3f} (beta = 0 gives 0.5)")
y0 = FORMB.ye(fe(1.778)); si = solve(g, FORMB, 0.0, BE); iso = float(np.max(np.abs(si["Br"] / FORMB.nu(1 / g.r ** 2) - 1))); check("step1_law", iso <= 1e-6, f"isolated point body, field solve against g^2/(a0+g) = g_N: largest residual {iso:.1e}")
# K6 off-centre round body (Plummer, core 1, centre at z = 0.5): no polar force error, u must vanish; 0.3 around the body's centre is left out (zero field, nu a has a cusp)
def offcentre(gr):
    r = gr.r[None, :]; u, sn = gr.u[:, None], gr.sin[:, None]; z0 = 0.5; d2 = r * r - 2 * r * z0 * u + z0 * z0 + 1; gr_, gt_ = (r - z0 * u) / d2 ** 1.5, z0 * sn / d2 ** 1.5
    A = np.hypot(gr_, gt_); be = B1; b = be.f(A); Gr, Gt = gr.gradproj((b * gr_).T, (b * gt_).T)[:2]; n = FORMB.nu1(A); Hr, Ht = gr.gradproj((n * gr_).T, (n * gt_).T)[:2]
    k = (gr.r[None, :] > 0.02) & (gr.r[None, :] < 100) & (np.sqrt(d2 - 1) > 0.3); m = lambda X, Y: float(np.max(np.hypot(X, Y)[k])); return m(Gr - b * gr_, Gt - b * gt_) / m(b * gr_, b * gt_), m(Hr - n * gr_, Ht - n * gt_) / m(n * gr_, n * gt_)
e1, e2 = offcentre(g), offcentre(g2); check("K6_offcentre", max(e2) < 2e-3, f"off-centre round body: spurious curl part {e1[0]:.1e} -> {e2[0]:.1e} and force error {e1[1]:.1e} -> {e2[1]:.1e} on doubling the grid")
# K1
yq = ROUTEA.ye(fe(1.778)); qq = abs(q2_si(g, solve(g, ROUTEA, yq), FT)[0]); aq = aqual(g, ROUTEA, yq); qa = abs(q2_si(g, aq, FT)[0]); rq, ra = {"canonical": (3.189e-26 / 1.294, 3.189e-26), "alt": (None, 3.58e-26)}[FT]
check("K1", (rq is None or abs(qq / rq - 1) < 0.03) and abs(qa / ra - 1) < 0.03, f"Route A at 1.778: QUMOND |Q2| {qq:.4e} (record {rq if rq is None else format(rq, '.4e')}), AQUAL {qa:.4e} (record {ra:.3e})")
# K5 far boost from T(s)
if BE:
    i = int(np.argmin(np.abs(g.r - 200))); s1 = solve(g, FORMB, y0, BE); k = (float(BE.f(y0)) * float(BE.n(y0))) ** 2; nu0, lm0 = float(FORMB.nu(y0)), float(FORMB.lam(y0)); t0, t2, t4 = nu0 + lm0 / 3 + k * (1 / 3 - 1 / 5), 2 / 3 * lm0 + k * (2 / 3 - 4 / 7), -k * 8 / 35
    pr = t0 - 0.5 * t2 * g.P[2] + 0.375 * t4 * g.P[4]; er = float(np.max(np.abs(s1["Br"][:, i] / pr - 1))); check("K5", er < 0.01, f"far boost against the linear response T(s): largest difference {er:.1e}; along the field {s1['Br'][-1, i]:.4f}, across {np.interp(0, g.u, s1['Br'][:, i]):.4f}, sphere mean {t0:.4f}")
# second route for Q2: sources by differentiation (cubic spline) instead of moments of the flux
def q2_route2(gr, law, ye, be):
    s0 = solve(gr, law, ye, be); x = np.log(gr.r); r = gr.r; ar, at, A = nl_fields(gr, ye); u, sn = gr.u[:, None], gr.sin[:, None]
    def pot(Wr, Wt):
        W, w = gr.moments(Wr.T, Wt.T); F, Ft = np.zeros_like(Wr), np.zeros_like(Wr); P2 = None
        for l in range(gr.lmax + 1):
            S = CubicSpline(x, r * r * W[l])(x, 1) / r ** 3 - w[l] / r                       # l-part of div W
            a_ = CubicSpline(x, S * r ** (l + 3)).antiderivative()(x); b_ = CubicSpline(x, S * r ** (2 - l)).antiderivative()(x); b_ = b_[-1] - b_
            a_ = a_ + (W[l][0] * r[0] ** (l + 2) if l == 0 else 0)
            Fl = -(a_ * r ** (-l - 1.0) + b_ * r ** (1.0 * l)) / (2 * l + 1); dF = (( l + 1) * a_ * r ** (-l - 2.0) - l * b_ * r ** (l - 1.0)) / (2 * l + 1)
            if l == 2: P2 = -b_[0] / 5 - 0.0
            F += np.outer(gr.P[l], dF); Ft += np.outer(gr.D[l], Fl / r)
        return F, Ft, P2
    n1, ne = law.nu1(A), float(law.nu1(ye)); Wr, Wt = n1 * ar + ne * ye * u, n1 * at - ne * ye * sn
    if be:
        b, n, b0 = be.f(A), be.n(A), float(be.f(ye)); Sr, St = b * ar + b0 * ye * u, b * at - b0 * ye * sn; Gr, Gt, _ = pot(Sr, St); ur, ut = Gr - Sr, Gt - St; dot = (ar * ur + at * ut) / A ** 2
        Wr = Wr - be.sigma * b * (ur + n * dot * ar); Wt = Wt - be.sigma * b * (ut + n * dot * at)
    return 3 * pot(Wr, Wt)[2] * A0[FT] / math.sqrt(GM / A0[FT])
g3 = Grid(nr=1000, nth=96, lmax=24, rmin=3e-3, rmax=1e3); qr2 = q2_route2(g3, FORMB, y0, BE); qr1 = q2_si(g3, solve(g3, FORMB, y0, BE), FT)[0]; qu = abs(q2_si(g, solve(g, FORMB, y0), FT)[0])
check("second_route", abs(qr2 - qr1) < 0.05 * PARK, f"Q2 by flux moments {qr1:+.3e}, by differentiated sources {qr2:+.3e} (difference {abs(qr2-qr1)/PARK:.4f} of the line; QUMOND {qu:.3e})")

ftm = np.maximum(f_tm(ROUTEA), 1.0); check("f_tm", np.max(np.abs(ftm - [1.60, 1.68, 1.74, 1.69, 1.41])) < 0.01, f"two-body factor of the record, Route A law: {np.round(ftm, 2)}; used for the corrected composition, printed beside only (the copied quadrature does not resolve form B's cusp at the stars)")
P(f"\n== Step 2, law form B, one field for Sun and binaries, line |Q2| <= {PARK:.1e}"); STEP2 = {}
SIX = {"canonical": (1.1610, 1.1477, 1.1072), "alt": (1.2030, 1.1821, 1.1363)}[FT]      # six-seed centres of the band floor, HSX5
for x in FIELDS:
    lo, hi = BANDS[(FT, x)]; est = Estimator(FT, x); ye = FORMB.ye(fe(x)); s = solve(g, FORMB, ye, BE); sf = solve(g2, FORMB, ye, BE); q, qs = q2_si(g, s, FT); qf = q2_si(g2, sf, FT)[0]
    v = est.grade(g, s["Br"]); vf = est.grade(g2, sf["Br"]); vc = est.grade(g, s["Br"], ftm); s0 = solve(g, FORMB, ye); v0 = est.grade(g, s0["Br"]); q0 = q2_si(g, s0, FT)[0]
    Bq = float(max(abs(q), abs(qs))); okq = Bq <= PARK; okb = lo <= v[0] <= hi and lo <= v[1:].mean() <= hi; STEP2[x] = okq and okb
    P(f"  field {x}: y_e {ye:.4f} | Q2 {q:+.3e} = {q/PARK:+.2f} of line, Saturn {qs/PARK:+.2f}, double grid {qf/PARK:+.2f} {'meets' if okq else 'ABOVE'} | gamma_v base {v[0]:.4f}, 6 seeds {v[1:].mean():.4f} +- {v[1:].std(ddof=1):.4f}, double grid {vf[0]:.4f} / {vf[1:].mean():.4f}; band {lo}-{hi} {'IN' if okb else 'OUT'}"
      f" | corrected composition {vc[0]:.4f} / {vc[1:].mean():.4f} | QUMOND beside: {q0/PARK:+.2f}, {v0[0]:.4f} / {v0[1:].mean():.4f} | min boost {s['Br'].min():.3f}   ({time.time()-T0:.0f} s)")
    check(f"grid_{x}", abs(qf - q) < 0.05 * PARK and abs(vf[1:].mean() - v[1:].mean()) < 0.005, "doubled grid moves Q2 by under 5 per cent of the line and gamma_v by under 0.005")
    RES[x] = dict(ye=ye, Q2=q, Q2_saturn=qs, Q2_fine=qf, gamma=v.tolist(), gamma_fine=vf.tolist(), gamma_corrected=vc.tolist(), qumond=dict(Q2=q0, gamma=v0.tolist()), band=(lo, hi), step2=bool(STEP2[x]))
    # K3 and K2: the estimator copy on known tables; and the same member with the Route A law (information)
    yr = ROUTEA.ye(fe(x)); aqx = aqual(g, ROUTEA, yr); va = est.grade(g, aqx["Br"]); check(f"K3_{x}", abs(va[0] - lo) < 0.005 and abs(va[1:].mean() - SIX[FIELDS.index(x)]) < 0.003, f"AQUAL Route A base run {va[0]:.4f} against the band floor {lo}; 6 seeds {va[1:].mean():.4f} against {SIX[FIELDS.index(x)]}")
    if x == 1.778:
        yy = 1 / g.r[None, :] ** 2 * np.ones((g.u.size, 1)); vi = est.grade(g, ROUTEA.nu(np.hypot(yy, yr))); t = {"canonical": 1.2576, "alt": 1.3025}[FT]; check("K2", abs(vi[1:].mean() - t) < 0.006, f"isotropic response (not a member of the class): 6 seeds {vi[1:].mean():.4f}, record {t}; Q2 = 0 by symmetry")
    sr = solve(g, ROUTEA, yr, BE); vr = est.grade(g, sr["Br"]); qr = q2_si(g, sr, FT); pr = planets(g, sr, FT)
    P(f"    information, Route A law: Q2 {qr[0]/PARK:+.2f} of line, gamma_v {vr[0]:.4f} / {vr[1:].mean():.4f} ({'IN' if lo <= vr[0] <= hi and lo <= vr[1:].mean() <= hi else 'OUT'}); Saturn monopole {pr['Saturn']['l0']:.1e}, dipole {pr['Saturn']['l1']:.1e}, Mars {pr['Mars']['l0']:.1e}, {pr['Mars']['l1']:.1e} of their lines")
    RES[x]["routeA"] = dict(Q2=qr[0], gamma=vr.tolist(), planets=pr); pb = planets(g, s, FT); RES[x]["planets"] = pb
    P(f"    G3, law form B: Saturn monopole {pb['Saturn']['l0']:.4g}, dipole {pb['Saturn']['l1']:.1e}, quadrupole {pb['Saturn']['l2']:.2g} of 6.9e-15 m/s^2; Mars {pb['Mars']['l0']:.4g}, {pb['Mars']['l1']:.1e}, {pb['Mars']['l2']:.2g} of 1.40e-15")
    del est
passed = [x for x in FIELDS if STEP2[x]]; g3ok = [x for x in passed if all(abs(v) <= 1 for p in RES[x]["planets"].values() for v in (p["l0"], p["l1"]))]
WORD = "STEP 2 NOT PASSED BY THIS MEMBER" if not passed else ("G3 PASSED, step 3 open" if g3ok else "PASSES STEP 2 ONLY (G3 fails)")
P(f"\nWORD [{FT}]: {WORD}; step 2 met at fields {passed}; same member at all fields")
RES["word"] = WORD; json.dump({str(k): v for k, v in RES.items()}, open(os.path.join(HERE, f"nwt6_{TAG}.json"), "w"), indent=1, default=float)
if MUT:
    b = json.load(open(os.path.join(HERE, f"nwt6_{FT}.json")))["word"]; P(f"  MUTATE: '{b}' -> '{WORD}'"); check("mutate_word_unchanged", b == WORD, "without beta the word must change, so this line must FAIL")
import resource; P(f"{len(FAILS)} FAIL {FAILS}; peak {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**3:.2f} GB; {time.time()-T0:.0f} s")
open(os.path.join(HERE, f"nwt6_{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if FAILS else 0)
