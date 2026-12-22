"""PKW3 parts 1, 2, 4, 5: neighbours, discs, the Sun, wide binaries. python3 -B pkw3_near.py -> pkw3_near.out"""
from pkw3_lib import *
O = open(HERE + f"/pkw3_near{'_MUTATE' if MUT else ''}.out", "w"); MM = (0, 3, 4); LL = [Law(m) for m in MM]
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
rad = lambda out, dirs, w: -(out * dirs * w[:, None]).sum((-1, -2))          # mean inward pull [law, cut]
pc3 = MS / PC ** 3
P("m = 0 is BLW3's member S (known answer). m = 3 decides, m = 4 beside it.")
for f, a0 in FOOT.items():
    P(f"\n==== {f} ====\n1. NEIGHBOUR: change of the system's own mean pull, over that pull (own 1e9 Msun; neighbour 200 kpc away)")
    y1 = G * 1e9 * MS / (200 * KPC) ** 2 / a0; A = comps()
    def loose(dn, mu): B = comps(mu, (0, 0, 1.)); return rad(cross(LL, dn * DIR, (A + B, 0, 0), [(A, 0, 0), (B, 0, 0)], y1, 1 / 12, 60.), DIR, DW)[:, 0] / law(y1 / dn ** 2)
    xs = (.0125, .025, .05, .1, .2); v = np.array([loose(x, 100.) for x in xs]); v2 = np.array([loose(.05, m) for m in (.1, 1, 10, 1e3, 1e4)])
    for i, m in enumerate(MM): P(f"   m {m}: 100 times the mass, d/D 0.0125 0.025 0.05 0.1 0.2: " + " ".join(f"{q:+.5f}" for q in v[:, i]) + f"; slope 0.0125 to 0.1 {math.log(abs(v[3,i]/v[0,i]))/math.log(8):.2f}; at d/D 0.05 for 0.1 1 10 1e3 1e4 times: " + " ".join(f"{q:+.5f}" for q in v2[:, i]))
    rng = np.random.default_rng(3); g_ = rng.normal(size=(4, 3)); g_ /= np.linalg.norm(g_, axis=1)[:, None]; g_ *= np.array([150, 200, 250, 300])[:, None]; y5 = G * 5e10 * MS / KPC ** 2 / a0; E = sum((comps(M, X) for M, X in zip((2, 1, .6, .6), g_)), []); each = [(comps(M, X), 0, 0) for M, X in zip((2, 1, .6, .6), g_)]; w12 = np.full(12, 1 / 12)
    for d in (15., 40.): a = rad(cross(LL, d * ICO, (A + E, 0, 0), [(A, 0, 0), (E, 0, 0)], y5, 12., 1.2e4), ICO, w12)[:, 0] / law(y5 / d ** 2); P(f"   group of five (5e10 with 1e11, 5e10, 3e10, 3e10 at 150 to 300 kpc) at {d:.0f} kpc: " + ", ".join(f"m {m} {q:+.4f}" for m, q in zip(MM, a)) + f"; sharp balls {'-0.034' if d < 20 else '-0.108'}; outside field in the law {'-0.003' if d < 20 else '-0.027'}")
    # dwarf in a host with thin gas (r^-1.5, n_e = 0.0135 r^-1.5), 80 kpc
    vv = np.exp(np.arange(math.log(4.), math.log(600.), .35)) ** 2; amp = vv ** -.75; amp *= .0135 * 1e6 * 1.17 * 1.67262e-27 / pc3 * 1e9 * 80 ** -1.5 / (amp * np.exp(-80 ** 2 / 2 / vv)).sum()
    for M, a_, ds in ((1e6, .3, (.4, 1.)), (1e8, 1., (4 / 3, 4., 8.))):
        Hg = [(float(A_ * (2 * math.pi * V) ** 1.5 / M), (0, 0, 80.), float(V)) for A_, V in zip(amp, vv)]; Ho = comps(6e10 / M, (0, 0, 80.)); Dw = plum(1., (0, 0, 0.), a_); y = G * M * MS / KPC ** 2 / a0
        for d in ds:
            g0 = float(law(y * d / (d * d + a_ * a_) ** 1.5)); o = [rad(cross(LL, d * DIR, (Dw + e_, 0, 0), [(Dw, 0, 0), (e_, 0, 0)], y, .4 * a_, 80 * a_ + 20 * d), DIR, DW)[:, 0] / g0 for e_ in (Ho, Ho + Hg)]; P(f"   dwarf {M:.0e} Msun, scale {a_} kpc, 80 kpc from 6e10, at {d:.2f} kpc: host alone " + " ".join(f"{q:+.4f}" for q in o[0]) + " | host and gas " + " ".join(f"{q:+.4f}" for q in o[1]) + " (m 0, 3, 4)")
    P("   two bodies, force and counterforce: pkw3_control.out")
    P("2. DISC: push of a neighbour at 4 disc lengths over the centre, neighbour on the axis at 20, 60, 300 disc lengths, central pull of the disc 1 a0 at one length (Newton's own part included)")
    for q_ in (1., 100.):
        o = []
        for D in (20., 60., 300.): B = comps(q_, (0, 0, D)); a = cross(LL, [[4, 0, 0.], [0, 0, 0.], [-4, 0, 0.]], (A + B, 0, 0), [(A, 0, 0)], 1., D / 12, 100 * D)[:, 0, :, 2]; N = [q_ * D / (D * D + 16) ** 1.5, q_ / D ** 2]; o.append([(.5 * (b[0] + b[2]) + N[0]) / (b[1] + N[1]) for b in a])
        P(f"   neighbour {q_:.0f} times the disc: " + "; ".join(f"m {m} " + " ".join(f"{x[i]:.4f}" for x in o) for i, m in enumerate(MM)))
    P("4. THE SUN (Mars, limit 3.72e-14 m/s^2; Cassini 5.2e-27 s^-2)")
    L = 24 * PC; yL = G * MS / L ** 2 / a0; Mars = 1.523679 * AU; Sat = 9.58 * AU; hL = 300 / 24; sg = 2 * .10 * 300 * 24 ** 2      # Msun per L^2, sech^2(z/300), layer surface density 2 rho0 h
    zz = np.linspace(-14, 14, 241); hh = 1 / np.cosh(zz) ** 2 / 2 * (zz[1] - zz[0])
    # sech^2 as a sum of Gaussians in z (least squares), smoothing in closed form
    var = np.geomspace(.25, 6, 7); from_ = np.linspace(0, 6, 200); am = np.linalg.lstsq(np.exp(-from_[:, None] ** 2 / 2 / var), 1 / np.cosh(from_) ** 2, rcond=None)[0]; mis = np.abs(np.exp(-from_[:, None] ** 2 / 2 / var) @ am * np.cosh(from_) ** 2 - 1)[:120].max()
    def layer(z, ss):
        r = 0; q = 0
        for A_, v in zip(am, var): V = v * hL ** 2 + ss; k = .10 * 24 ** 3 * A_ * math.sqrt(v) * hL / math.sqrt(V) * np.exp(-(z + 20 / 24) ** 2 / 2 / V); r = r + k; q = q + k * ((z + 20 / 24) ** 2 / V - 1) / V
        return r, q
    al = Sph([.02], lo=1., hi=1e3, nR=160, prof="point"); e_ = .05
    a = cross(LL, e_ * DIR, (A, 0, 1), [([], 0, 1)], yL, 1., 100., layer=layer); lay = cross(LL, [[0, 0, .5], [0, 0, 0.], [0, 0, -.5]], ([], 0, 1), [], yL, 1., 500., layer=layer)[:, 0, :, 2]
    for i, (m, L_) in enumerate(zip(MM, LL)):
        s = al.pull(L_, yL)[0, 0] / .02 * Mars / L * a0; r_ = -(a[i, 0] * DIR).sum(1); s2 = (r_ * DW).sum() / e_ * Mars / L * a0; un = (r_.max() - r_.min()) / e_ / L * a0; gr = abs(lay[i, 0] - lay[i, 2]) * a0 / L; P(f"   m {m}: no cut: extra pull {float(law(G*MS/Mars**2/a0)-G*MS/Mars**2/a0)*a0*(2/3 if MUT else 1):.1e} m/s^2, {a0/3.72e-14*(2/3 if MUT else 1):.0f} times over, alone or among stars (the small windows round the Sun hold it alone). Windows above 24 pc: alone {s:.1e}, in the layer {s2:.1e} (FAILS above 3.72e-14); uneven part {un:.1e} s^-2, tide of the layer's own extra pull {gr:.1e} s^-2; c of the layer at the Sun, windows 24 / 100 / 300 / 1000 pc: " + " ".join(f"{-(R*R*(lambda x: x[1]/x[0]/3)(layer(np.array([0.]), R*R)))[0]:.3f}" for R in (1, 100 / 24, 12.5, 1000 / 24)))
    P(f"   (sech^2 as seven Gaussians: worst miss {mis:.1e})")
    P("5. WIDE BINARIES, 2 x 0.75 Msun, 20,000 AU apart: speed over Newton's (measured 1.14 +- 0.06 canonical, 1.16 +- 0.06 alt)")
    s = 2e4 * AU; m_ = .75 * MS; y = G * m_ / s ** 2 / a0; B = comps(1., (0, 0, 1.)); lone = float(law(y) - y) * (2 / 3 if MUT else 1); Lc = 24 * PC / s; mu = .1 * pc3 * s ** 3 / m_
    for nm, bg in (("alone", 0.), ("0.1 Msun/pc^3 even round it", mu)):
        x = cross(LL, [[0, 0, 0.], [0, 0, 1.]], (A + B, bg, 0), [(A, 0, 0), (B, 0, 0)], y, 1 / 9, 60 + 40 * (bg > 0) * 10, dl=.1)[:, 0]; c = cross(LL, [[0, 0, 0.], [0, 0, 1.]], (A + B, bg, 0), [(comps(0.), bg, 0)] if bg else [], y, Lc, 100 * Lc)[:, 0]
        P(f"   {nm}: " + "; ".join(f"m {m} no cut {math.sqrt(1 + (lone + .5*(x[i,0,2]-x[i,1,2]))/y):.3f}, cut at 24 pc {math.sqrt(1 + max(.5*(c[i,0,2]-c[i,1,2]), -y)/y):.7f}" for i, m in enumerate(MM)))
