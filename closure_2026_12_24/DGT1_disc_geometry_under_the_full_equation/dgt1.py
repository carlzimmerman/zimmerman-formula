#!/usr/bin/env python3
"""DGT1: the theory's full equation div[ mu(g/a0) g ] = -4 pi G rho_ordinary, mu(x) = x/(1+x) - eps, solved round star and hydrogen discs, beside the law's simple form used ring by ring.
python3 -B dgt1.py test            known answers: a round body, a Kuzmin disc (exact), a planted and an absent slope. No galaxy model is run
python3 -B dgt1.py run canonical|alt      needs FROZEN_CRITERIA.md committed
Grid idea copied from closure_2026_12_22/GSH1_gas_share_of_equal_discs/gsh1_edge_after.py (class Field), rewritten: AQUAL is solved directly with its own matrix.
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math, subprocess, time; sys.dont_write_bytecode = True
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as la
HERE = os.path.dirname(os.path.abspath(__file__)); G = 4.30091e-6; A0 = dict(canonical=2888.3, alt=3490.5); EPS = 0.003; L10 = np.log10; pi = math.pi
MID = np.poly1d([-0.15402049609730972, 2.630216849699691, -10.999933387684958])   # GSH1: usual log(1.33 HI / stars) at an ordinary mass
def grow(d, n, q, top):
    e = list(np.arange(n + 1) * d)
    while e[-1] < top: d *= q; e.append(e[-1] + d)
    return np.array(e)
def nu(y, eps):
    """total pull over Newtonian for a round body: mu(x) x = y"""
    y = np.maximum(y, 1e-30); return ((eps + y) + np.sqrt((eps + y) ** 2 + 4 * (1 - eps) * y)) / (2 * (1 - eps)) / y
class Field:
    """axial symmetry, upper half; lengths in units of L (the last ring). Pulls in units a0"""
    def __init__(s, out=50.0, dr=0.02, dz=0.003, qr=1.07, qz=1.08, nr=80, nz=6):
        s.re, s.ze = grow(dr, nr, qr, out), grow(dz, nz, qz, out); s.r, s.z = 0.5 * (s.re[1:] + s.re[:-1]), 0.5 * (s.ze[1:] + s.ze[:-1]); s.nr, s.nz = len(s.r), len(s.z); s.dr, s.dz = np.diff(s.re), np.diff(s.ze)
        s.lr, s.lz = np.r_[np.diff(s.r), s.re[-1] - s.r[-1]], np.r_[np.diff(s.z), s.ze[-1] - s.z[-1]]; s.ar = s.re[1:, None] * s.dz; s.az = (s.r * s.dr)[:, None] * np.ones(s.nz); s.vol = (s.r * s.dr)[:, None] * s.dz; s.bR = np.hypot(s.re[-1], s.z), np.hypot(s.r, s.ze[-1]); s.k = np.arange(s.nr * s.nz).reshape(s.nr, s.nz)
    def ell(s, cr, cz, src, pot):
        """solve div(c grad f) = src; c on outer r faces and upper z faces; f given on the outer edge"""
        wr, wz = s.ar * cr / s.lr[:, None], s.az * cz / s.lz; d = np.zeros((s.nr, s.nz)); d -= wr; d[1:] -= wr[:-1]; d -= wz; d[:, 1:] -= wz[:, :-1]; k = s.k; a, b, c, e = k[:-1].ravel(), k[1:].ravel(), k[:, :-1].ravel(), k[:, 1:].ravel(); u, v = wr[:-1].ravel(), wz[:, :-1].ravel()
        M = sp.csc_matrix((np.r_[u, u, v, v, d.ravel()], (np.r_[a, b, c, e, k.ravel()], np.r_[b, a, e, c, k.ravel()]))); q = src.copy(); s.b = pot(s.bR[0]), pot(s.bR[1]); q[-1] -= wr[-1] * s.b[0]; q[:, -1] -= wz[:, -1] * s.b[1]; return la.spsolve(M, q.ravel(), permc_spec="MMD_AT_PLUS_A").reshape(s.nr, s.nz)
    def grad(s, f):
        gr = np.vstack([np.diff(f, axis=0), (s.b[0] - f[-1])[None]]) / s.lr[:, None]; gz = np.hstack([np.diff(f, axis=1), (s.b[1] - f[:, -1])[:, None]]) / s.lz
        cr = 0.5 * (gr + np.vstack([np.zeros((1, s.nz)), gr[:-1]])); cz = 0.5 * (gz + np.hstack([np.zeros((s.nr, 1)), gz[:, :-1]])); up = lambda a, ax: 0.5 * (a + np.concatenate([np.take(a, range(1, a.shape[ax]), ax), np.take(a, [-1], ax)], ax)); return gr, gz, np.hypot(gr, up(cz, 0)), np.hypot(gz, up(cr, 1)), cr
    def mass(s, rho): return 4 * pi * float((rho * s.vol).sum())
    def boundary(s, M, eps, newton=False):
        """potential of a round body of mass M (units G = a0 = L = 1) outside"""
        t = np.geomspace(0.3 * s.re[-1], 1.0e4 * s.re[-1], 6000); g = M / t ** 2; g = g if newton else g * nu(g, eps); c = np.r_[0, np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(t))]; return lambda R: np.interp(R, t, c - c[-1])
    def newton(s, rho): M = s.mass(rho); one = np.ones((s.nr, s.nz)); return s.grad(s.ell(one, one, 4 * pi * rho * s.vol, s.boundary(M, 0, True)))
    def qumond(s, rho, eps=EPS, N=None):
        N = N or s.newton(rho); a, b = s.ar * nu(N[2], eps) * N[0], s.az * nu(N[3], eps) * N[1]; src = a - np.vstack([np.zeros((1, s.nz)), a[:-1]]) + b - np.hstack([np.zeros((s.nr, 1)), b[:, :-1]]); one = np.ones((s.nr, s.nz)); return s.grad(s.ell(one, one, src, s.boundary(s.mass(rho), eps)))
    def aqual(s, rho, eps=EPS, N=None, tol=2e-5, top=40):
        """the theory's own equation; start from the quasi-linear answer, then its own matrix, half steps in log mu"""
        N = N or s.newton(rho); F = s.qumond(rho, eps, N); mu = lambda g: g / (1 + g) - eps * g / (g + 1e-4) * 1.0; pot = s.boundary(s.mass(rho), eps); src = 4 * pi * rho * s.vol; j = (s.r > 0.05) & (s.r < 2); mr, mz = np.maximum(mu(F[2]), 1e-6), np.maximum(mu(F[3]), 1e-6); old = F[4][:, 0]
        for i in range(top):
            F = s.grad(s.ell(mr, mz, src, pot)); d = np.max(abs(F[4][j, 0] / old[j] - 1)); old = F[4][:, 0]; mr, mz = np.sqrt(mr * np.maximum(mu(F[2]), 1e-6)), np.sqrt(mz * np.maximum(mu(F[3]), 1e-6))
            if d < tol: break
        s.it, s.err = i + 1, d; return F
def layer(F, sig, h):
    """density from a surface density sig(r) and gaussian half thickness h (number or function of r), exact in surface density"""
    from scipy.special import erf
    hh = (h(F.r) if callable(h) else np.full(F.nr, h))[:, None]; e = erf(F.ze[None] / hh / math.sqrt(2)); w = np.diff(e, axis=1); return sig[:, None] * 0.5 * w / F.dz
# ---------- discs
def cell_mean(F, f, n=9):
    """mean of f over each ring, by area"""
    t = (np.arange(n) + 0.5) / n; r = F.re[:-1, None] + F.dr[:, None] * t; return (f(r) * r).sum(1) / r.sum(1)
def rhi(MHI): return 10 ** (0.506 * L10(MHI) - 3.293) / 2
def hydrogen(MHI, fall=0.2, hole=0.0):
    """surface density (hydrogen, solar masses per pc^2 = 1e6 per kpc^2) with a central plateau, then an exponential fall of `fall` R_HI, one solar mass per pc^2 at R_HI, and the right total mass; hole = share by which the very centre is lowered"""
    R = rhi(MHI); g = lambda x, p: np.exp(np.minimum((1 - p) / fall, (1 - x) / fall)) * (1 - hole * np.exp(-(x / 0.25) ** 2)); x = (np.arange(8000) + 0.5) / 8000 * 8; m = lambda p: 2 * pi * (g(x, p) * x).sum() * 1e-3 * R * R * 1e6; lo, hi = 0.01, 1.5
    for _ in range(50): p = 0.5 * (lo + hi); lo, hi = (p, hi) if m(p) > MHI else (lo, p)
    f = MHI / m(p); return R, p, (lambda r: f * 1e6 * g(r / R, p))
def disc(mb, x, o):
    """one made-up galaxy: masses, sizes, ring positions"""
    q = 10 ** (MID(mb) + x); M = 10 ** mb; Ms, Mg = M / (1 + q), M * q / (1 + q); R, p, sg = hydrogen(Mg / 1.33, o.get("fall", 0.2), o.get("hole", 0.0)); Rd = 10 ** (0.424 + 0.310 * (mb - 10.3) + o.get("lean", 0.135) * x + o.get("dsize", 0.0)); return dict(M=M, Ms=Ms, Mg=Mg, R=R, p=p, Rd=Rd, L=o.get("ring", 1.10) * R, sg=lambda r: 1.33 * sg(r), ss=lambda r: Ms / (2 * pi * Rd ** 2) * np.exp(-r / Rd))
def model(F, g, a0, o):
    """returns radii in kpc and speeds: law's simple form on a thin disc (as the lanes used it), full equation, quasi-linear"""
    L = g["L"]; u = G / (L * L * a0) * L * L   # G Sigma / a0 with Sigma per kpc^2: density per L^3 times G/(L^2 a0) times L^3/L = Sigma G / a0
    ss, sg = (cell_mean(F, lambda t, f=f: f(t * L)) * u for f in (g["ss"], g["sg"])); thin = 0.05 / L; hs, hg = o.get("hs", 1 / 8.0) * g["Rd"] / L, 0.2 / L
    if o.get("thin"): hs = hg = thin
    if o.get("thick"): hs, hg = 2 * hs, 2 * hg
    if o.get("flare"): hg = lambda t: 0.15 / L * np.exp(np.minimum(t * L / (0.6 * g["R"]), 4.0))
    if o.get("round_stars"): pass
    NT = F.newton(layer(F, ss + sg, thin)); rho = layer(F, ss, hs) + layer(F, sg, hg); N = NT if o.get("thin") else F.newton(rho); A = F.aqual(rho, EPS, N); Q = F.qumond(rho, EPS, N); r = F.r * L; v = lambda gg: np.sqrt(np.maximum(gg, 1e-12) * a0 * r); y = np.maximum(NT[4][:, 0], 1e-12); yk = np.maximum(N[4][:, 0], 1e-12); return dict(r=r, simple=v(y * nu(y, 0.0)), same=v(yk * nu(yk, 0.0)), full=v(A[4][:, 0]), quasi=v(Q[4][:, 0]), it=F.it, err=F.err)
def width(r, v, sg, inc=60.0, disp=8.0):
    """W50 of the hydrogen line of a disc with these speeds"""
    t = np.linspace(0.02, 1.45, 144) * r["R"]; ph = (np.arange(180) + 0.5) / 180 * pi; vv = np.interp(t, r["r"], v)[:, None] * math.sin(math.radians(inc)) * np.cos(ph); w = (sg(t) * t)[:, None] * np.ones(180); e = np.linspace(-500, 500, 2001); h = np.histogram(vv, e, weights=w)[0]; c = 0.5 * (e[1:] + e[:-1]); k = np.exp(-0.5 * (np.arange(-80, 81) * 0.5 / disp) ** 2); h = np.convolve(h, k / k.sum(), "same"); h = 0.5 * (h + h[::-1]); i = np.where(h >= 0.5 * h.max())[0]; j = i[-1]; return 2 * (c[j] + 0.5 * (h[j] - 0.5 * h.max()) / max(h[j] - h[j + 1], 1e-30))
XS, MB = (-0.4, 0.0, 0.4), (9.7, 10.3, 10.9)
def slope(T): return float(np.mean([np.polyfit(XS, T[i], 1)[0] for i in range(len(MB))])), [float(np.polyfit(XS, T[i], 1)[0]) for i in range(len(MB))]
def read(F, a0, o):
    K = {}
    for mb in MB:
        for x in XS:
            g = disc(mb, x, o); m = model(F, g, a0, o); r = m["r"]; at = lambda v, R: np.interp(R, r, v); d = {q: L10(m[q] / m["simple"]) for q in ("full", "quasi")}; ins = (r >= g["Rd"]) & (r <= 0.5 * g["L"]) if g["Rd"] < 0.5 * g["L"] else np.argmin(abs(r - g["Rd"])) == np.arange(len(r)); y0 = G * (1.12 * g["Ms"] + 1.28 * g["Mg"]) / g["L"] ** 2 / a0; vfix = math.sqrt(y0 * nu(y0, 0.0) * a0 * g["L"]); W = [width(dict(r=r, R=g["R"]), m[q], g["sg"]) for q in ("simple", "full")]
            z = dict(Rd=g["Rd"], R=g["R"], L=g["L"], p=g["p"], ygn=float(y0), it=m["it"], err=float(m["err"]), Vs=float(at(m["simple"], g["L"])), Vf=float(at(m["full"], g["L"])), edge=float(at(d["full"], g["L"])), edgeq=float(at(d["quasi"], g["L"])), inside=float(np.mean(d["full"][ins])), insideq=float(np.mean(d["quasi"][ins])), r22=float(at(d["full"], 2.2 * g["Rd"])), wid=float(L10(W[1] / W[0])), fixed=float(L10(at(m["full"], g["L"]) / vfix)), lay=float(L10(at(m["simple"], g["L"]) / vfix)), same=float(at(L10(m["full"] / m["same"]), g["L"])), obs=float(L10(at(m["full"], g["L"]))))
            for R in (30, 60, 100, 300): z[f"far{R}"] = float(at(d["full"], R)) if R < 0.9 * r[-1] else float("nan")
            for R in (30, 100, 300): z[f"tot{R}"] = float(L10(at(m["full"], R)))
            K[(mb, x)] = z
    s = {k: slope([[K[(mb, x)][k] for x in XS] for mb in MB]) for k in K[(MB[0], XS[0])]}; s["diff"] = slope([[K[(mb, x)]["edge"] - K[(mb, x)]["inside"] for x in XS] for mb in MB]); s["diffq"] = slope([[K[(mb, x)]["edgeq"] - K[(mb, x)]["insideq"] for x in XS] for mb in MB]); return K, s
def word(e, d): return "GEOMETRY CARRIES THE DISCS' TREND" if e <= -0.024 and d <= -0.030 else "CARRIES A PART" if (e <= -0.0155 and d <= 0.005) or (d <= -0.018 and e <= 0.005) else "TOO SMALL OR THE WRONG SIGN"
class Out:
    def __init__(s): s.L = []
    def __call__(s, t): print(t, flush=True); s.L.append(t)
def test():
    S = Out(); t0 = time.time(); F = Field(); S(f"grid {F.nr} x {F.nz}, edge at {F.re[-1]:.0f} last rings"); j = (F.r > 0.25) & (F.r < 3); RR = np.hypot(F.r[:, None], F.z); ok = []
    for M in (0.03, 0.3, 3.0):   # a round body (Plummer, core 0.3): the simple form is exact
        rho = 3 * M / (4 * pi * 0.3 ** 3) * (1 + (RR / 0.3) ** 2) ** -2.5; N = F.newton(rho); g = M * F.r / (F.r ** 2 + 0.09) ** 1.5; ex = g * nu(g, EPS); A = F.aqual(rho, EPS, N)[4][:, 0]; Q = F.qumond(rho, EPS, N)[4][:, 0]; e = [0.5 * np.max(abs(L10(a[j] / ex[j]))) for a in (A, Q)]; ok.append(max(e) < 0.002); S(f"round body, mass {M}: largest error in log speed, full {e[0]:.4f}, quasi-linear {e[1]:.4f} ({F.it} steps)")
    def kuz(M, a):   # Kuzmin disc: above it the Newtonian field is that of a point a below, so the full equation has an exact answer for any mu
        sig = cell_mean(F, lambda r: a * M / (2 * pi * (r * r + a * a) ** 1.5)); rho = layer(F, sig, 0.0025); D = F.r ** 2 + a * a; gN = M * F.r / D ** 1.5; tot = M / D; return rho, gN, gN * nu(tot, EPS), gN * nu(gN, 0.0)
    P = {}
    for M in (0.03, 0.3):
        for a in (0.15, 0.3, 0.6): rho, gN, ex, si = kuz(M, a); N = F.newton(rho); A = F.aqual(rho, EPS, N)[4][:, 0]; Q = F.qumond(rho, EPS, N)[4][:, 0]; e = [0.5 * np.max(abs(L10(b[j] / ex[j]))) for b in (A, Q)]; en = 0.5 * np.max(abs(L10(N[4][j, 0] / gN[j]))); q = lambda b: 0.5 * float(np.interp(1.0, F.r, L10(b / si))); P[(M, a)] = (q(A), q(ex), q(Q)); ok.append(max(e) < 0.004); S(f"Kuzmin disc, mass {M}, length {a}: error in log speed, Newton {en:.4f}, full {e[0]:.4f}, quasi-linear {e[1]:.4f}; full minus simple at the last ring {q(A):+.4f}, exact {q(ex):+.4f}")
    for M in (0.03, 0.3): a, b = (np.polyfit(L10([0.15, 0.3, 0.6]) / 0.75, [P[(M, k)][i] for k in (0.15, 0.3, 0.6)], 1)[0] for i in (0, 1)); ok.append(abs(a - b) < 0.002); S(f"planted slope, disc length growing by 0.75 dex per unit of x, mass {M}: comes back {a:+.4f}, true {b:+.4f}")
    n = [0.5 * float(np.interp(1.0, F.r, L10(F.aqual(3 * 0.1 / (4 * pi * c ** 3) * (1 + (RR / c) ** 2) ** -2.5)[4][:, 0] / (lambda g: g * nu(g, 0.0))(0.1 * F.r / (F.r ** 2 + c * c) ** 1.5)))) for c in (0.15, 0.3, 0.6)]; a = np.polyfit(L10([0.15, 0.3, 0.6]) / 0.75, n, 1)[0]; ok.append(abs(a) < 0.002); S(f"absent slope, round bodies: comes back {a:+.4f}, true 0"); S(f"{'ALL TESTS PASS' if all(ok) else 'A TEST FAILS'}; {time.time() - t0:.0f} s"); return S
if __name__ == "__main__" and sys.argv[1:] == ["test"]: open(os.path.join(HERE, "dgt1_test.out"), "w").write("\n".join(test().L) + "\nInformation only; adopts nothing; kappa = 1/2 FITTED.\n")
ROWS = dict(main={}, r1_thin=dict(thin=1), r2_thick=dict(thick=1), r3_flare=dict(flare=1), r4_wide_gas=dict(fall=0.3), r5_steep_gas=dict(fall=0.15), r6_hole=dict(hole=0.8), r7_no_size_lean=dict(lean=0.0), r8_big_stars=dict(dsize=0.1), r9_small_stars=dict(dsize=-0.1), r10_ring_0p7=dict(ring=0.77), r11_ring_1p4=dict(ring=1.54))
if __name__ == "__main__" and sys.argv[1:2] == ["run"]:
    q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); assert q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md") and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md"), "the rules are not committed: nothing is run"
    ft = sys.argv[2]; rows = sys.argv[3].split(",") if len(sys.argv) > 3 else list(ROWS); S = Out(); F = Field(); t0 = time.time(); R = {}; fj, fo = (os.path.join(HERE, f"dgt1_{ft}.{e}") for e in ("json", "out"))
    if len(sys.argv) > 3 and os.path.exists(fj): R = json.load(open(fj)); S.L = [l for l in open(fo).read().split("\n") if l and not l.startswith("Information only") and l.split()[1] not in rows]   # a run in parts goes on where the last one stopped
    for k in rows:
        K, s = read(F, A0[ft], ROWS[k]); w = word(s["edge"][0], s["diff"][0]); R[k] = dict(word=w, slopes=s, cells={f"{a}|{b}": v for (a, b), v in K.items()}); f = lambda n: f"{s[n][0]:+.4f}"
        S(f"[{ft}] {k:16s} {w}: slope on x of log(V full / V simple): last ring {f('edge')} (by mass {', '.join(f'{v:+.4f}' for v in s['edge'][1])}), inside {f('inside')}, EDGE MINUS INSIDE {f('diff')}, at 2.2 lengths {f('r22')}, line width {f('wid')} | quasi-linear: edge {f('edgeq')}, edge minus inside {f('diffq')} | against GSH1's fixed layout {f('fixed')} (layout alone {f('lay')}) | far, 30 60 100 300 kpc: {f('far30')} {f('far60')} {f('far100')} {f('far300')} | {time.time() - t0:.0f} s")
        if k == "main":
            for (a, b), v in K.items(): S(f"    10^{a}, x {b:+.1f}: star length {v['Rd']:.1f}, hydrogen radius {v['R']:.1f}, last ring {v['L']:.1f} kpc, pull there {v['ygn']:.3f} a0, V simple {v['Vs']:.1f}, full {v['Vf']:.1f}; full over simple in dex: last ring {v['edge']:+.4f}, inside {v['inside']:+.4f}, 2.2 lengths {v['r22']:+.4f}, width {v['wid']:+.4f}, 100 kpc {v['far100']:+.4f}, 300 kpc {v['far300']:+.4f} ({v['it']} steps, {v['err']:.0e})")
        json.dump(R, open(os.path.join(HERE, f"dgt1_{ft}.json"), "w"), indent=1); open(os.path.join(HERE, f"dgt1_{ft}.out"), "w").write("\n".join(S.L) + "\nInformation only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
