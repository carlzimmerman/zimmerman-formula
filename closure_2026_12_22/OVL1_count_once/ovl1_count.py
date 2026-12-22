#!/usr/bin/env python3
"""OVL1 part B, T1 and T2: modes of the count-once action on a periodic lattice, and its lapse equation.  python3 -B ovl1_count.py [threshold] [MUTATE] -> ovl1_count[_threshold].out
Lattice, constraints, brackets and on-shell solver are SYN11A's (syn11a_model.py, imported read-only; credit). New here: only the Hamiltonian. phi is not in this theory; it is kept as a trivial massive field so that the bookkeeping is unchanged.
threshold: s a0 |u| added to U, range term with n = 2. The corner at u = 0 (the lock) is rounded, |u| -> sqrt(u^2 + eps^2) - eps, at three sizes. MUTATE: the slicing condition dropped, the count must rise, exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); SY = os.path.join(HERE, "..", "..", "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN11A_join"); sys.path[:0] = [HERE, SY]; sys.dont_write_bytecode = True
from ovl1_s import S as THR, TAG
import syn11a_model as M0
from syn11a_model import Model, F, NF, IDX, count, np, torch
MUT = "MUTATE" in sys.argv[1:]; OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
FF = lambda q: q * q / 2 - q + torch.log1p(q); FC = lambda q: q - torch.log1p(q)
class OV(Model):
    """count-once action: N H = SYN11A's gravity, range term and matter, minus N sqrt h [2 |A|^2 - 4 U(|A - D eta|, |D eta|)]"""
    def __init__(s, n, eps=0.1, a0=1.0, **k): super().__init__(n, **k); s.eps, s.a0 = eps * a0, a0          # eps in units of a0
    def parts(s, z):
        """|y|, rounded |u|, and the vectors, for the zone count and the lapse identity"""
        zz, h, pi = s.mats(z); hi = torch.linalg.inv(h); gr = lambda f: torch.stack(s.g(f), -1); dot = lambda a, b: torch.einsum("ai,aij,aj->a", a, hi, b)
        A = gr(zz[F["N"]]) / zz[F["N"]][:, None]; u = gr(zz[F["eta"]]); y = A - u; Y = torch.sqrt(dot(y, y) + 1e-24); V = torch.sqrt(dot(u, u) + s.eps ** 2) - s.eps; return A, u, y, Y, V, dot, hi
    def ham(s, z):
        zz, h, pi = s.mats(z); N, eta, phi, sb, pb, sc, pc = [zz[F[k]] for k in ("N", "eta", "phi", "sb", "pb", "sc", "pc")]
        hi = torch.linalg.inv(h); sq = torch.sqrt(torch.linalg.det(h)); dh = torch.stack(s.g(h), 1)
        G = 0.5 * torch.einsum("akl,aijl->akij", hi, dh + dh.permute(0, 2, 1, 3) - dh.permute(0, 2, 3, 1)); dG = torch.stack(s.g(G), 1)
        Ric = torch.einsum("akkij->aij", dG) - torch.einsum("ajkik->aij", dG) + torch.einsum("akkl,alij->aij", G, G) - torch.einsum("akjl,alik->aij", G, G); R = torch.einsum("aij,aij->a", hi, Ric)
        pl = torch.einsum("aij,ajk->aik", h, pi); tr = torch.einsum("aii->a", pl); p = tr / sq; A2 = (torch.einsum("aij,aji->a", pl, pl) - tr ** 2 / 3) / sq ** 2
        K = s.Kof(p, eta); T = 2 / 3 * p * K + 2 / 3 * K ** 2 + s.xi * K ** s.pw * eta ** 2; gr = lambda f: torch.stack(s.g(f), -1)
        H = N * sq * (A2 + T - R + phi ** 2); A, u, y, Y, V, dot, _ = s.parts(z)
        if s.law: H = H - N * sq * (2 * dot(A, A) - 4 * s.a0 ** 2 * (FC(Y / s.a0) + FF((Y + V) / s.a0) + THR * V / s.a0))
        else: H = H + N * sq * eta ** 2
        if s.bar: d = gr(sb); H = H + N * torch.sqrt(pb ** 2 * (1 + dot(d, d)))
        if s.cold: d = gr(sc); H = H + N * torch.exp(-s.sc * eta) * torch.sqrt(pc ** 2 * (1 + dot(d, d)))
        return H, sq, tr, p, eta, K
ex = {}
def line(tag, m, z, **k):
    d, nz, lost, sv, per = count(m, z, **k); keep = sv[:nz]; mat = m.bar + m.cold; _, _, _, Y, V, _, _ = m.parts(z); lawz = float((V > m.eps).double().mean())
    P(f"   {tag}: rank {nz} of {len(sv)} ({per:g} per point), smallest kept {keep[-1]:.1e} of {sv[0]:.2f}, dropped {lost}: modes {d:g} = 2 tensors + {mat} matter + {d - 2 - mat:g}; points in the law zone (|u| above the rounding) {100 * lawz:.0f} per cent"); ex[tag] = d - 2 - mat; return d - 2 - mat
PW = lambda n: 2 if TAG else n; pn = lambda t: t.replace("n 8", "n 2").replace("n 10", "n 2") if TAG else t
P(f"OVL1 count{f', threshold s = {THR:.5f} a0, range term n = 2' if TAG else ''}{' MUTATE (slicing condition dropped)' if MUT else ''}. Units 16 pi G = c = a0 = 1, K0 = 1. Information only; kappa = 1/2 FITTED")
P("\n== 1. Off the constraint surface, exact second derivatives")
for n, e in ((3, 0.1), (5, 0.1), (5, 0.02), (5, 0.5)): m = OV(n, eps=e, power=PW(8)); line(f"{n}x{n}, rounding {e}, both kinds of matter", m, m.start(), drop=MUT)
for b, c in ((1, 0), (0, 1), (0, 0)): m = OV(5, bar=bool(b), cold=bool(c), power=PW(8)); line(f"5x5, baryons {b}, cold {c}", m, m.start(), drop=MUT)
P("\n== 2. ON the constraint surface, boxes 10 times smaller than the horizon (SYN11A's backgrounds). a0 is a free number of the lattice: 1 gives very weak fields (locked everywhere), smaller values bring the law zone in"); Z = {}
for tag, n, pw, e, a0, st in (("3x3 n 8, a0 1, rounding 0.1", 3, 8, 0.1, 1.0, {}), ("5x5 n 8, a0 1, rounding 0.1", 5, 8, 0.1, 1.0, {}), ("3x3 n 8, a0 0.003, rounding 0.1", 3, 8, 0.1, 3e-3, {}), ("3x3 n 10, a0 0.003, rounding 0.03", 3, 10, 0.03, 3e-3, {}), ("5x5 n 8, a0 0.003, rounding 0.1", 5, 8, 0.1, 3e-3, {}), ("5x5 n 8, a0 0.01, rounding 0.03", 5, 8, 0.03, 1e-2, {}),
        ("5x5 n 10 cold dominated, a0 0.003, rounding 0.1", 5, 10, 0.1, 3e-3, dict(cold=0.85, bar=0.12, con=0.25)), ("5x5 n 8 baryons dominate, a0 0.003, rounding 0.1", 5, 8, 0.1, 3e-3, dict(cold=0.15, bar=0.82, con=0.25)), ("5x5 n 8 baryons dominate, a0 0.001, rounding 0.03", 5, 8, 0.03, 1e-3, dict(cold=0.15, bar=0.82, con=0.25))):
    tag = pn(tag); m = OV(n, eps=e, a0=a0, power=PW(pw), xi=200.0, kap=10.0); z, r, it = m.onshell(m.start_deep(**st)); Z[tag] = (m, z); q = z.reshape(NF, -1); _, _, _, Y, V, _, _ = m.parts(z)
    P(f"   [{tag}] residual {r:.0e} ({it} steps); lapse {float(q[12].min()):.4f} to {float(q[12].max()):.4f}; |y| / a0 {float(Y.min()) / a0:.3f} to {float(Y.max()) / a0:.3f}; |u| / a0 {float(V.min()) / a0:.3f} to {float(V.max()) / a0:.3f}"); line(tag, m, z, drop=MUT)
    if r > 1e-8 or float(q[12].min()) <= 0: BAD.append("on shell " + tag)
P("\n== 3. Known answers"); m, z = Z[pn("5x5 n 8, a0 0.003, rounding 0.1")]
g = OV(5, law=False, xi=0.0); gz = g.start(); gz.reshape(NF, -1)[13:15] = 0.01; check("GR_two_tensors", line("no law, no range term (general relativity with the condition)", g, gz) == 0, "2 tensors + matter"); d = line("condition dropped, on shell", m, z, drop=True); check("drop_raises", d > 0, f"without the condition {d:g} extra mode(s)")
o = Model(5); d0 = count(o, o.start())[0] - 4; check("SYN11A_returned", d0 == 0, f"SYN11A's own Hamiltonian in the same run: {d0:g} extra")
P(pn("\n== 4. Smallest singular value as cold goes from 5 to 90 per cent (on shell, 3x3, n 10): no zero on the way")); sm = []
for co, ba in ((0.05, 0.90), (0.35, 0.60), (0.65, 0.30), (0.85, 0.12)):
    v = OV(3, eps=0.1, a0=3e-3, power=PW(10), xi=200.0, kap=10.0); z_, r, it = v.onshell(v.start_deep(cold=co, bar=ba, con=0.4)); d_ = count(v, z_); lz = float((v.parts(z_)[4] > v.eps).double().mean()); sm.append(d_[3][d_[1] - 1] / d_[3][0]); P(f"   cold {co}, baryons {ba}: residual {r:.0e}, rank {d_[1]} of {len(d_[3])}, smallest over largest {sm[-1]:.1e}, law zone {100 * lz:.0f} per cent"); BAD += [] if r < 1e-8 and d_[2] == 0 else ["cold scan"]
P("\n== 5. The lapse equation: chi - N H_N / 2 = +-[ 2 div(N U_y y/|y|) - N Z ] - q' sqrt h, Z = 2 pi^T.pi^T/h - T + (rho_b + S_b)/2 + e^-eta (rho_c + S_c)/2 + 4 [ (|y| U_y + |u| U_u)/2 - U ]"); er = []
for n_ in (7, 11, 15):
    v = OV(n_, eps=0.3, power=PW(8)); z0 = v.start(amp=0.4).detach(); V_ = v.V; zz, h, pi = v.mats(z0); hi = torch.linalg.inv(h); sq = torch.sqrt(torch.linalg.det(h)); tr = torch.einsum("aij,aij->a", h, pi); fix = (v.q0 * sq - tr)[:, None, None] * hi / 3; z1 = zz.clone(); z1[14] = 0
    for q_, (i, j) in enumerate(IDX): z1[6 + q_] += fix[:, i, j] * (2 if i != j else 1)
    z_ = z1.reshape(-1).requires_grad_(True); c_ = v.cons(z_, graph=False).detach(); HN, chi = c_[:V_], c_[4 * V_:5 * V_]; z_ = z_.detach(); zz, h, pi = v.mats(z_); A, u, y, Y, Vr, dot, hi = v.parts(z_); N, eta, sb, pb, sc, pc = [zz[F[k]] for k in ("N", "eta", "sb", "pb", "sc", "pc")]; sq = torch.sqrt(torch.linalg.det(h))
    pl = torch.einsum("aij,ajk->aik", h, pi); tr = torch.einsum("aii->a", pl); A2 = (torch.einsum("aij,aji->a", pl, pl) - tr ** 2 / 3) / sq ** 2; K = v.Kof(tr / sq, eta); T = 2 / 3 * tr / sq * K + 2 / 3 * K ** 2 + v.xi * K ** v.pw * eta ** 2; gr = lambda f: torch.stack(v.g(f), -1); vb, vc = dot(gr(sb), gr(sb)), dot(gr(sc), gr(sc))
    eb, ec, Sb, Sc = pb * torch.sqrt(1 + vb) / sq, pc * torch.sqrt(1 + vc) / sq, pb * vb / torch.sqrt(1 + vb) / sq, pc * vc / torch.sqrt(1 + vc) / sq; X = Y + Vr; Uy, Uu = Y / (1 + Y) + X * X / (1 + X), X * X / (1 + X) + THR; uu = torch.sqrt(dot(u, u)); new = 4 * (0.5 * (Y * Uy + uu * Uu * uu / torch.sqrt(uu ** 2 + v.eps ** 2)) - FC(Y) - FF(X) - THR * Vr)
    Z_ = 2 * A2 - T + 0.5 * (eb + Sb) + 0.5 * torch.exp(-eta) * (ec + Sc) + new; fl = torch.einsum("aij,aj->ai", hi, y) * (sq * N * Uy / Y)[:, None]; dv = v.g(fl[:, 0])[0] + v.g(fl[:, 1])[1]; rhs = 2 * dv - sq * N * Z_; lhs = chi + v.qd * sq
    e1 = min(float((lhs - 0.5 * a * N * HN - b * rhs).abs().max()) for a in (1, -1) for b in (1, -1)); er.append(e1 / float(rhs.abs().max())); hx = lambda q: 0.5 * (q - 2 * torch.log1p(q) + q / (1 + q)); P(f"   lattice {n_}x{n_}: largest difference over the largest term {er[-1]:.1e}; new part of Z from {float(new.min()):+.2e} (exact corner: 4 [h(|y|+|u|) - h(|y|)] - 2 s |u|, smallest {float((4 * (hx(Y + uu) - hx(Y)) - 2 * THR * uu).min()):+.2e}; least value anywhere {(lambda q: 4 * float(hx(torch.tensor(q, dtype=torch.float64))) - 2 * THR * q)(math.sqrt(THR) / (1 - math.sqrt(THR))):+.2e}, at y = 0 and |u| = r/(1 - r), r = sqrt(s)); Z from {float(Z_.min()):.2f}")
check("lapse_identity", er[-1] < 1e-2 and er[-1] < er[0] / 3, "the identity holds; what is left is the lattice's product rule and falls with resolution")
P("\n== 6. Tensor waves"); P("   U holds no curvature and no rate of change of the metric, and its first and second derivatives with respect to a transverse wave vanish on an even background: c_T = c, as computed for SYN11A (carried).")
w = max(v for k, v in ex.items() if "dropped" not in k); check("T1_count", w == 0, f"extra modes at most {w:g} in {len(ex) - 1} backgrounds"); P(f"\nT1 count word: {'2 tensors and the matter, nothing else' if w == 0 else 'FAILS AT T1, extra mode'}\nchecks failed: {BAD}")
open(os.path.join(HERE, f"ovl1_count{TAG}{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
