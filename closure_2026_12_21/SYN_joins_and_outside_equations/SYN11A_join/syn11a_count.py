#!/usr/bin/env python3
"""SYN11A part 1 (T1): count of modes of the joined action (CANDIDATES.md).  python3 -B syn11a_count.py -> syn11a_count.out ;  MUTATE: the slicing condition dropped, count rises, exit 1.
Information only; adopts nothing. kappa = 1/2, 5.41 and L* FITTED."""
from syn11a_model import *
MUT = "MUTATE" in sys.argv[1:]
P(f"SYN11A count{' MUTATE (slicing condition dropped)' if MUT else ''}. Units 16 pi G = c = a0 = 1, K0 = 1. Information only; kappa = 1/2 FITTED")
P("\n== 1. Off the constraint surface, exact second derivatives, n = 8, xi = 1")
ex = {}
for n in (3, 5, 7) if not MUT else (3, 5):
    for b, c in ((1, 1), (0, 0)) if n < 7 else ((1, 1),): m = Model(n, bar=bool(b), cold=bool(c)); z = m.start(); ex[(n, b, c)] = line(f"{n}x{n}, baryons {b}, cold {c}", m, z, drop=MUT)
for b, c in ((1, 0), (0, 1)): m = Model(5, bar=bool(b), cold=bool(c)); ex[(5, b, c)] = line(f"5x5, baryons {b}, cold {c}", m, m.start(), drop=MUT)
P("\n== 2. ON the constraint surface (all constraints solved, momentum constraints included)")
Z = {}
P("   Real wells sit well inside the horizon: potentials small, density contrasts of order one. Box smaller than the horizon by kap, xi = 2 kap^2. Rows marked BEYOND are past T9's positivity limit, for information.")
for tag, n, pw, kap, kw, st in (("3x3 n 8", 3, 8, 10., {}, {}), ("5x5 n 8", 5, 8, 10., {}, {}), ("3x3 n 6", 3, 6, 10., {}, {}), ("3x3 n 10", 3, 10, 10., {}, {}), ("5x5 n 10 cold dominated (7 to 1)", 5, 10, 10., {}, dict(cold=0.85, bar=0.12, con=0.25)), ("3x3 n 8, deeper inside the horizon", 3, 8, 40., {}, {}), ("5x5 n 8 with an outer field (no point of zero field)", 5, 8, 10., dict(outer=(0.03, 0.012, 0.0)), dict(con=0.3)), ("3x3 n 8 smoothed key F, length 0.05", 3, 8, 10., dict(smooth=0.05), {}), ("BEYOND 5x5 n 8 xi 1, box of horizon size", 5, 8, 1., {}, None)):
    m = Model(n, power=pw, xi=1.0 if st is None else 2 * kap ** 2, kap=kap, **kw); z, r, it = m.onshell(m.start() if st is None else m.start_deep(**st)); Z[tag] = (m, z); q = z.reshape(NF, -1); H, sq, tr, p, eta, K = m.ham(z); e2 = float((pw * (pw + 1) / 2 * m.xi * K ** (pw - 2) * eta ** 2).max()); rh = (q[16] + q[18]) / sq; gN, ge = m.g(torch.log(q[12])), m.g(q[13])
    cr = float(((gN[0] * ge[1] - gN[1] * ge[0]).abs() / (torch.sqrt(gN[0] ** 2 + gN[1] ** 2) * torch.sqrt(ge[0] ** 2 + ge[1] ** 2) + 1e-30)).max())
    P(f"   [{tag}] residual {r:.0e} ({it} steps); lapse {float(q[12].min()):.4f} to {float(q[12].max()):.4f}; density {float(rh.min()):.2f} to {float(rh.max()):.2f}; baryons at least {float((q[16]/sq).min()):.2f}; eta {float(q[13].min()):.1e} to {float(q[13].max()):.1e}; sine of angle between D ln N and D eta up to {cr:.2f}; n(n+1)/2 e eta^2 at most {e2:.2f} (limit 0.667)")
    ex[tag] = line(tag, m, z, drop=MUT)
    if r > 1e-8: BAD.append("onshell " + tag)
    if not tag.startswith("BEYOND") and (e2 > 2 / 3 or float(q[12].min()) <= 0): BAD.append("limit " + tag)
m, z = Z["5x5 n 8 with an outer field (no point of zero field)"]
P("\n== 3. Known answers")
g = Model(5, law=False, xi=0.0); gz = g.start(); gz.reshape(NF, -1)[13:15] = 0.01; ka = line("no law, no range term (general relativity with the condition)", g, gz); check("GR_two_tensors", ka[0] == 0, "2 tensors + matter")
dr = line("condition dropped, on shell", m, z, drop=True); check("drop_raises", dr[0] > 0, f"without the condition {dr[0]:g} extra mode(s)")
f2 = Model(5, form=2); d2 = line("second form, condition on the metric part K(p, eta)", f2, f2.start()); check("form2_worse", d2[0] > 0, f"there C does not commute with p_eta, the lapse is not fixed by it, and {d2[0]:g} extra mode appears. So the condition must act on the FULL momentum trace")
al = Model(5, scold=0.0); az = al.start(); line("cold put back on g (law reads all mass)", al, az)
P("\n== 4. Stability of the rank (5x5, n 8, on shell)")
_, J = m.jac(z); c0 = lambda q: m.cons(q.detach().clone().requires_grad_(True), graph=False).detach(); st = []
for d in (1e-3, 1e-4, 1e-5, 1e-6):
    Jd = torch.stack([(c0(z + d * e) - c0(z - d * e)) / (2 * d) for e in torch.eye(len(z), dtype=torch.float64)], 1); sv = m.brackets(z, Jd); ze = 2; st.append(sv[-3] / sv[0]); P(f"   finite difference step {d:g}: third smallest singular value {sv[-3]:.3e}, the two smallest {sv[-2]:.0e}, {sv[-1]:.0e}; error of the Jacobian over its largest entry {float((Jd - J).abs().max() / J.abs().max()):.0e}, median entry error {float((Jd - J).abs().median()):.0e}")
s_ = m.brackets(z); P(f"   exact, double: {s_[-3]:.3e}; two smallest {s_[-2]:.0e}, {s_[-1]:.0e}"); ms = Model(5, power=8, xi=m.xi, kap=m.kap, outer=(0.03, 0.012, 0.0), dt=torch.float32); _, Js = ms.jac(z.to(torch.float32)); s3 = ms.brackets(z, Js); P(f"   exact, single precision: {s3[-3]:.3e}; two smallest {s3[-2]:.0e}, {s3[-1]:.0e}")
check("rank_stable", max(st) / min(st) < 1.05 and abs(s3[-3] / s_[-3] - 1) < 0.05 and s_[-3] / s_[-2] > 1e3, "same rank and the same smallest value at every step and precision")
u, zz = m.brackets(z), None; ph = z.clone().reshape(NF, -1); ph[14] += 0.37; dv = float((c0(ph.reshape(-1)) - c0(z)).abs().max()); check("zero_pair_is_phi_shift", dv < 1e-8, f"phi -> phi + const changes no constraint ({dv:.0e}): the zero pair is that symmetry, one for the whole space, not one per point")
P("\n== 5. The lapse equation in one line (T2): chi - N H_N / 2 = +-[ 2 div(e^eta D n) - e^eta n Z ] - q' sqrt h,  n = N e^(-eta) (the cold part's own lapse),")
P("   Z = 2 pi^T.pi^T/h - T - 2 Lambda + (rho_b + S_b)/2 + e^(-eta)(rho_c + S_c)/2 + (2 W_Q - s W_Q'), S the trace of the pressure of the streaming dust. Compared point by point with the brackets:")
er = []
for n_ in (7, 11, 15):
    v = Model(n_); z_ = v.start(amp=0.4).detach().clone().requires_grad_(True); c_ = v.cons(z_, graph=False).detach(); V = v.V; HN, chi = c_[:V], c_[4 * V:5 * V]; z0 = z_.detach(); zz_, h_, pi_ = v.mats(z0); N_, eta_, phi_, sb_, pb_, sc_, pc_ = [zz_[F[k]] for k in ("N", "eta", "phi", "sb", "pb", "sc", "pc")]
    # the identity holds on the condition surface: set the trace part of pi so that pi = q sqrt h exactly
    hi_ = torch.linalg.inv(h_); sq_ = torch.sqrt(torch.linalg.det(h_)); tr_ = torch.einsum("aij,aij->a", h_, pi_); fix = (v.q0 * sq_ - tr_)[:, None, None] * hi_ / 3; z1 = zz_.clone()
    for q_, (i_, j_) in enumerate(IDX): z1[6 + q_] += fix[:, i_, j_] * (2 if i_ != j_ else 1)
    z_ = z1.reshape(-1).requires_grad_(True); c_ = v.cons(z_, graph=False).detach(); HN, chi = c_[:V], c_[4 * V:5 * V]; zz_, h_, pi_ = v.mats(z_.detach()); pl_ = torch.einsum("aij,ajk->aik", h_, pi_); tr_ = torch.einsum("aii->a", pl_); A2_ = (torch.einsum("aij,aji->a", pl_, pl_) - tr_ ** 2 / 3) / sq_ ** 2
    p_ = tr_ / sq_; K_ = v.Kof(p_, eta_); T_ = 2 / 3 * p_ * K_ + 2 / 3 * K_ ** 2 + v.xi * K_ ** v.pw * eta_ ** 2; gr_ = lambda f: torch.stack(v.g(f), -1); d_ = lambda a, b: torch.einsum("ai,aij,aj->a", a, hi_, b); div_ = lambda f, w: sum(v.g(sq_ * f * torch.einsum("aij,aj->ai", hi_, w)[:, i])[i] for i in range(3))
    s_y = torch.sqrt(d_(gr_(phi_), gr_(phi_))); r_ = torch.sqrt(s_y ** 2 + 4 * s_y); WQ_ = 0.5 * (s_y + 2) * r_ - 2 * torch.log((s_y + 2 + r_) / 2) - s_y ** 2 / 2; sWp = s_y * (r_ - s_y)
    vb, vc = d_(gr_(sb_), gr_(sb_)), d_(gr_(sc_), gr_(sc_)); eb_, ec_ = pb_ * torch.sqrt(1 + vb) / sq_, pc_ * torch.sqrt(1 + vc) / sq_; Sb, Sc = pb_ * vb / torch.sqrt(1 + vb) / sq_, pc_ * vc / torch.sqrt(1 + vc) / sq_
    Z_ = 2 * A2_ - T_ + 0.5 * (eb_ + Sb) + 0.5 * torch.exp(-eta_) * (ec_ + Sc) + 2 * WQ_ - sWp; nn = N_ * torch.exp(-eta_); rhs_ = 2 * div_(torch.exp(eta_), gr_(nn)) - sq_ * N_ * Z_; lhs_ = chi + v.qd * sq_
    e1 = min(float((lhs_ - 0.5 * a_ * N_ * HN - b_ * rhs_).abs().max()) for a_ in (1, -1) for b_ in (1, -1)); er.append(e1 / float(rhs_.abs().max())); P(f"   lattice {n_}x{n_}: largest difference over the largest term {er[-1]:.1e}; Z from {float(Z_.min()):.2f} to {float(Z_.max()):.2f}")
check("lapse_identity", er[-1] < 1e-3 and er[-1] < er[0], "the identity holds, the error is that of the lattice product rule and falls with resolution")
P("   Every term of Z is >= 0 (W falls with field, so 2 W_Q >= s W_Q'), as long as -T - 2 Lambda >= 0. Then the equation has one solution, n > 0 (maximum principle), whatever the cold density. The zeroth-order sign cannot be read off the lapse N itself: there div(D eta) enters with either sign; on n it is gone.")
P("\n== 6. The three momentum constraints stay first class: the other constraints move as densities under a spatial shift xi^i(x) (the change the momentum constraint generates)")
er, e5 = [], []
for n_, ou in ((7, None), (11, None), (15, None), (7, (1.5, 0.6, 0.0)), (11, (1.5, 0.6, 0.0)), (15, (1.5, 0.6, 0.0))):
    v = Model(n_, outer=ou); V = v.V; z0 = v.start(amp=0.4).reshape(NF, V); X_, Y_ = [torch.tensor(q) for q in (v.X, v.Y)]; xi_ = [0.3 * torch.sin(X_ + 0.2), 0.2 * torch.cos(X_ - Y_), 0.25 * torch.sin(Y_)]; dxi = torch.stack([torch.stack(v.g(q), -1) for q in xi_], 1)   # V, i, j: d_j xi^i
    adv = lambda q: xi_[0] * v.g(q)[0] + xi_[1] * v.g(q)[1]; den = lambda q: v.g(xi_[0] * q)[0] + v.g(xi_[1] * q)[1]; _, h_, pi_ = v.mats(z0.reshape(-1)); dz = torch.zeros_like(z0)
    Lh = torch.stack([torch.stack([adv(h_[:, i_, j_]) for j_ in range(3)], -1) for i_ in range(3)], 1) + torch.einsum("akj,aki->aij", h_, dxi) + torch.einsum("aik,akj->aij", h_, dxi); Lp = torch.stack([torch.stack([den(pi_[:, i_, j_]) for j_ in range(3)], -1) for i_ in range(3)], 1) - torch.einsum("akj,aik->aij", pi_, dxi) - torch.einsum("aik,ajk->aij", pi_, dxi)
    for q_, (i_, j_) in enumerate(IDX): dz[q_] = Lh[:, i_, j_]; dz[6 + q_] = Lp[:, i_, j_] * (2 if i_ != j_ else 1)
    for q_ in (12, 13, 14, 15, 17): dz[q_] = adv(z0[q_])
    dz[14] = dz[14] + xi_[0] * v.out[0] + xi_[1] * v.out[1]
    for q_ in (16, 18): dz[q_] = den(z0[q_])
    cf = lambda q: v.cons(q.reshape(-1).detach().clone().requires_grad_(True), graph=False).detach(); e_ = 1e-5; lhs = (cf(z0 + e_ * dz) - cf(z0 - e_ * dz)) / (2 * e_); c0_ = cf(z0).reshape(5, V); rhs = torch.cat([den(q) for q in c0_]); dd = (lhs - rhs).abs().reshape(5, V).amax(1) / rhs.abs().reshape(5, V).amax(1); er.append(float(dd.max())); e5.append(float(dd[[0, 1, 3, 4]].max())); P(f"   lattice {n_}x{n_}, {'no outer field' if ou is None else 'uniform outer field added to D phi'}: relative difference in H_N, E_eta, E_phi, C, chi: " + ", ".join(f"{float(q):.0e}" for q in dd))
P("   Without an outer field phi must have points where D phi = 0 on a closed space; there the law's flux ~ |D phi|^(1/2) has unbounded slope and the lattice does not converge. With an outer field that removes these points it does.")
check("momentum_first_class", er[5] < 2e-3 and er[5] < er[3] / 30, "the five constraints are spatial densities, so their brackets with the momentum constraints vanish on shell")
P("\n== 7. T2, coupled system with more and more cold matter, on shell, 3x3, n 10, box a tenth of the horizon: does the smallest singular value pass through zero?")
sm = []
for co, ba in ((0.05, 0.90), (0.35, 0.60), (0.65, 0.30), (0.85, 0.12)):
    for con in (0.2, 0.6):
        v = Model(3, power=10, xi=200.0, kap=10.0); z_, r, it = v.onshell(v.start_deep(cold=co, bar=ba, con=con)); d_ = count(v, z_); q = z_.reshape(NF, -1); sm.append(d_[3][d_[1] - 1] / d_[3][0]); P(f"   cold {co}, baryons {ba}, contrast {con}: residual {r:.0e}, least baryon density {float(q[16].min()):.2f}, lapse at least {float(q[12].min()):.4f}, zeros {d_[2]}, smallest kept {sm[-1]:.2e}")
        if r > 1e-8 or d_[2] != 2: BAD.append("cold scan")
check("cold_scan", min(sm) > 1e-5, f"no zero mode from cold 5 to 90 per cent; smallest {min(sm):.1e}, largest {max(sm):.1e}")
worst = max(v[0] for k, v in ex.items()); allk = min(v[1] for v in ex.values()); check("T1_count", worst == 0, f"extra modes at most {worst:g} in {len(ex)} backgrounds; smallest kept singular value {allk:.0e}")
P(f"\nT1 count word: {'2 tensors and the matter, nothing else' if worst == 0 else 'FAILS AT T1, extra mode'}\nchecks failed: {BAD}")
open(os.path.join(HERE, f"syn11a_count{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
