"""CLF4: known answers (a) to (d) of FROZEN_CRITERIA.md section 4, before any fit. python3 -B clf4_check.py. No disc data; MBF11's stored runs are read."""
import sys, os, json, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from clf4_move import *; from scipy.integrate import solve_ivp
MUT = "mutate" in sys.argv; O = open(HERE + ("/clf4_check_MUTATE.out" if MUT else "/clf4_check.out"), "w"); BAD = 0; t0 = time.time()
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m): global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
# (a) static answer against the galaxy law's own linear equation, integrated outward (SYN15's round-body check)
rs = np.array([0.3, 1, 3, 6, 10.0])
for q in (0.3, 3.0, 30.0):
    a = q ** -0.5; g = Galaxy(Disc(a), 1500.0, 0.0, h=0.01); p, _ = g.pinned(); u = lambda r: float(law(Disc(a).m(np.array(r)) / r ** 2)); r0 = 1e-3 * a; Lr = lambda x: x * (2 + x) / (1 + x) ** 2
    o = solve_ivp(lambda s, Y: (lambda r: [Y[1] / (r * Lr(u(r))), r * 2 * u(r) / (1 + u(r)) * Y[0]])(np.exp(s)), (np.log(r0), np.log(1500.0)), [r0, r0 * r0 * Lr(u(r0))], t_eval=np.log(rs * a), rtol=1e-9, atol=1e-18).y[0] / (rs * a); m = p(rs * a); ck(np.abs(m / m[1] / (o / o[1]) - 1).max() < 0.02, f"(a) static, q {q:g}: ring push at 0.3, 1, 3, 6, 10 R_d over that at 1: {(m/m[1]).round(4)}; law's own equation {(o/o[1]).round(4)}; push at 1 R_d over the outside pull {m[1]:.3f}")
# (b) MBF11: static start, stars released at t = 0, everything standing outside
D = os.path.join(HERE, "..", "..", "closure_2026_12_21", "MBF_moving_body_form_b", "MBF11_isolated_hosts", "runs"); worst = 0
for nm in ("MW_canonical_ii_MS_efe_sp1_xe0.01273_W0_lo_rout2000_selfb_lo", "MW_alt_ii_MS_efe_sp1_xe0.01053_W0_xlo_rout2000_selfb_main"):
    d = json.load(open(f"{D}/{nm}.json")); x = d["args"]["xe"]; st = d["static"]; rr = list(st["g_static_efe"])[:3]; b = Plummer(d["args"]["plummer_a"]); g = Galaxy(b, 1500.0, 0.0, h=0.03); A, xp, w, V = g.modes(); _, z0 = g.pinned(); n = g.ni; xp = -xp if MUT else xp; zi = np.linalg.solve(A, xp); c = np.linalg.solve(V, z0 - zi); P(f"(b) {nm[:14]}: Plummer {b.a:.3f} r_M, frequencies squared from {w.real.min():.2e} to {w.real.max():.2e}, largest imaginary part {np.abs(w.imag).max():.1e}")
    for s in d["series"]:
        t = s["t"]
        if min(abs(t - k) for k in (0, 2, 4, 6, 10, 16, 24, 36, 54)) > 1e-6: continue
        z = (zi + V @ (np.cos(np.sqrt(w + 0j) * t) * c)).real; f = g.f @ z; al = g.al @ z; fp = np.gradient(f, g.r); mine = [-(np.interp(float(r), g.r, fp) + al) for r in rr]; th = [1 - s["a_body"] / x - (lambda q: (q["up"] - q["down"]) / 2 / x)({k: st["gN"][r] + s["f_efe"][r][k] * (st["g_static_efe"][r][k] - st["gN"][r]) for k in ("up", "down")}) for r in rr]; e = max(abs(i - j) for i, j in zip(mine, th)); worst = max(worst, e if t <= 24 else 0); P(f"   t {t:5.1f}: along the axis at {[round(float(r),1) for r in rr]} r_M, this program {np.round(mine,3)}, MBF11 {np.round(th,3)}; stars' fall over the push {1+al:.3f}, MBF11 {s['a_body']/x:.3f}")
ck(worst < 0.1, f"(b) switched-on push, up to 24 t_M: largest difference {worst:.3f} of the push")
# (c) limits
for M, foot in ((1e10, "canonical"), (1e9, "alt"), (1e11, "canonical")):
    L, tu = units(M, foot)
    for mk in (0.0, 3.5):
        g = Galaxy(Disc(0.9), R3(M) / L, mk * L / 1e3); R = np.array([0.2, 1, 3, 6]); ps, al, _ = g.grow(T=1e4); pf, al2, _ = g.grow(T=1e-4); mt = g.mt; ck(np.abs(ps(R)).max() < 2e-3 and np.abs(pf(R)).max() < 2e-3, f"(c) M {M:.0e} {foot} mu_K {mk:g}: largest ring push, very slow {np.abs(ps(R)).max():.1e}, very fast {np.abs(pf(R)).max():.1e}"); w = mt / (1 + mt)
        if mk == 0: ck(abs(-al / w - 1) < 0.02, f"    fall of the settled whole, 1 - a/g over the push {-al:.4f}, momentum law m/(1+m) = {w:.4f} (m = {mt:.2f})")
        else: P(f"     stiffness {mk:g}: 1 - a/g over the push {-al:.4f} (m/(1+m) = {w:.4f}, m = {mt:.2f})")
# (d) half the step
for T in (0.5, 2.0):
    L, tu = units(1e10, "canonical"); R = np.array([0.2, 1, 2, 4, 8]) * 0.9; a, b = (Galaxy(Disc(0.9), R3(1e10) / L, 3.5 * L / 1e3, h=h).grow(T=T / tu)[0](R) for h in (0.01, 0.005)); ck(np.abs(a - b).max() < 0.01 * np.abs(b).max(), f"(d) half the step, T {T:g} Gyr: ring push {a.round(4)} against {b.round(4)}")
P(f"[{time.time()-t0:.0f} s] " + ("ALL PASS" if not BAD else f"{BAD} FAIL")); sys.exit(BAD > 0)
