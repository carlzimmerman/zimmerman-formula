"""BLW3 part (b), step 1: an exponential disc in the window law: its own ring stiffness and the uneven push of a neighbour's mass in the balls. python3 -B blw3_disc.py -> table.npz (scratch folder BLW3_SCRATCH), blw3_disc.out. Reads no measured warp.
Units R_d, disc mass, a0; q = G M_b/(a0 R_d^2). Newton's stiffness with thickness from SYN15's ring solver; the law's extra part (C - 1) from a thin disc.
Lifted rings: dM(ball) = R n_z Int dphi' Sigma (zeta(p) - zeta(x)) round the circle where the ball cuts the plane; the push is d/dM of W. Neighbour: [(mu + p) H - p H] with p the share of the disc in the ball, mu the outside mass in it over the disc's."""
from blw3_lib import *
import time
HERE = os.path.dirname(os.path.abspath(__file__)); S15 = os.path.abspath(HERE + "/../../../closure_2026_12_21/SYN_joins_and_outside_equations/SYN15_law_alone_bends"); sys.path.insert(0, S15); import syn15_ring as s15
from scipy.interpolate import RegularGridInterpolator as RGI
SC = os.environ["BLW3_SCRATCH"]; tag = "_MUTATE" if MUT else ""; O = open(HERE + f"/blw3_disc{tag}.out", "w"); BAD = 0; t0 = time.time()
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
NB, WV = s15.NB, s15.WV
# mass of the flat disc inside a circle (centre rc, radius a)
lg = np.linspace(math.log(1e-3), math.log(2e3), 330); xg = np.exp(lg); ed = np.exp(np.linspace(math.log(1e-3), math.log(40), 900)); rm = np.sqrt(ed[1:] * ed[:-1]); dm = -np.diff((1 + ed) * np.exp(-ed)); TT = np.empty((len(xg), len(xg)))
for i, x in enumerate(xg):
    a = xg[:, None]; TT[i] = (np.arccos(np.clip((rm ** 2 + x * x - a * a) / (2 * rm * x), -1, 1)) / np.pi * dm).sum(1)
TT = np.maximum(TT, 1e-300); aa = xg[None] ** 2 / 2; TT = np.where(xg[None] < .05, aa * np.exp(-xg[:, None]), TT); ML = RGI((lg, lg), np.log(np.maximum(TT, 1e-40)), bounds_error=False, fill_value=None)
from scipy.special import k1, kve
_t = np.linspace(0, 40, 40001); _c = np.concatenate([[1.], _t[1:] * k1(_t[1:])]) / np.pi; _h = np.concatenate([[0], np.cumsum(.5 * (_c[1:] + _c[:-1]) * .001)]); _h *= .5 / _h[-1]           # share beyond a straight line
def mdisc(rc, a):
    rc, a = np.broadcast_arrays(rc, a); t = np.exp(np.minimum(ML(np.stack([np.log(np.clip(rc, 1.01e-3, 1.9e3)), np.log(np.clip(a, 1.01e-3, 1.9e3))], -1)), 0)); d = a - rc; x_ = np.maximum(np.abs(d), 1e-3); e = d - x_ * kve(2, x_) / kve(1, x_) / 2 / np.maximum(a, 1)
    return np.where(a > 12, np.maximum(.5 + np.sign(e) * np.interp(np.abs(e), _t, _h), 1e-12), t)            # large circles: a straight edge, moved by half the mean y^2 on that line over a
fr = np.linspace(0, 30, 6001); fb = s15.basis(fr); fS = np.exp(-fr) / (2 * np.pi)
g1, w1_ = np.polynomial.legendre.leggauss(36); rho = 6 * (g1 + 1); wr = 6 * w1_ * 2 * np.pi * rho * np.exp(-rho) / (2 * np.pi); B0 = s15.basis(rho); mr = B0 @ wr
gc, wc = np.polynomial.legendre.leggauss(10); nz = (gc + 1) / 2; wz = wc / 2; phn = (np.arange(14) + .5) / 14 * np.pi; Rg = np.exp(np.linspace(math.log(.02), math.log(400), 90)); dl = math.log(Rg[1] / Rg[0]); tau = (np.arange(56) + .5) / 56 * 2 - 1
QG = np.geomspace(.04, 60, 25); MU = np.geomspace(1e-3, 1e5, 33); RN = np.exp(np.linspace(math.log(2.), math.log(5e3), 46)); NZ = np.array([.05, .2, .4, .6, .8, .95])
Sx = {h: np.zeros((len(QG), NB, NB)) for h in (0., .1, .2)}; SNt = np.zeros((NB, NB))            # keys: smallest ball kept
for k, r0 in enumerate(rho):
    R = Rg[:, None, None]; st = np.sqrt(1 - nz ** 2)[None, :, None]; a = R * st; cx = r0 + a * np.cos(phn); cy = a * np.sin(phn); rc = np.hypot(cx, cy); M = mdisc(rc, a * np.ones_like(rc))
    s_ = np.minimum(1., 1.5 / a); T_ = np.arcsinh(np.pi / s_); f1 = s_[..., None] * np.sinh(T_[..., None] * tau); jac = s_[..., None] * T_[..., None] * np.cosh(T_[..., None] * tau) * 2 / 56            # angle on the circle from x itself
    ang = np.pi + phn[None, None, :, None] + f1; px = cx[..., None] + a[..., None] * np.cos(ang); py = cy[..., None] + a[..., None] * np.sin(ang); pr = np.hypot(px, py); Sg = np.interp(pr, fr, fS, right=0) * jac; Q0 = Sg.sum(-1); geo = Rg[:, None, None] ** -1 * dl / np.pi * (4 * wz * nz ** 2)[None, :, None] * np.pi / 14
    J = np.stack([(Sg * np.interp(pr, fr, fb[j])).sum(-1) - np.interp(r0, fr, fb[j]) * Q0 for j in range(NB)], 0) * geo                                    # [j, R, nz, phi]; factor 4 = both signs of n_z and of phi
    col = J.sum((1, 2, 3)); SNt -= np.outer(B0[:, k] * wr[k], col)
    for iq, q in enumerate(QG):
        ex = C(q * M / Rg[:, None, None] ** 2) - 1
        for h in Sx: Sx[h][iq] -= q * np.outer(B0[:, k] * wr[k], (J * ex * (Rg[:, None, None] >= h)).sum((1, 2, 3)))
u = np.array([(x / 3) ** 2 for x in s15.NOD]); mesh = s15.Mesh(200, 120); SN = {h: s15.rings(mesh, 1.0, h, law=False)["S"] for h in (.02, .1, .2)}
P("Newton stiffness of a bowl: thin windows over SYN15's solver with thickness 0.02, 0.1, 0.2: " + " ".join(f"{(u@SNt@u)/(u@SN[h]@u):.3f}" for h in SN)); ck(abs((u @ SNt @ u) / (u @ SN[.02] @ u) - 1) < .05, "the windows return Newton's ring stiffness (thinnest disc, 5 per cent)")
S_ = lambda A: (lambda B: B - np.diag(B.sum(1)))(.5 * (A + A.T))
e_ = [abs(float(mdisc(np.array([12.001 + d]), np.array([12.001]))[0]) - (np.arccos(np.clip((rm ** 2 + (12 + d) ** 2 - 144) / (2 * rm * (12 + d)), -1, 1)) / np.pi * dm).sum()) for d in (-3, -1, 0, 1, 3)]; ck(max(e_) < .01, f"straight-edge form joins the exact circle at 12 disc lengths: worst {max(e_):.4f}")
asy = max(np.abs(A - A.T).max() / np.abs(A).max() for A in Sx[0.]); ck(asy < .05, f"extra stiffness symmetric: {asy:.3f} (momentum conserved ring by ring)")
# uneven push
phu = (np.arange(24) + .5) / 24 * np.pi; pA = np.empty((len(RN), len(NZ), len(rho), 24))
for i, R in enumerate(RN):
    for j, c in enumerate(NZ): a = R * math.sqrt(1 - c * c); pA[i, j] = mdisc(np.hypot(rho[:, None] + a * np.cos(phu), a * np.sin(phu)), np.full((len(rho), 24), a))
big = np.abs(pA[-1, 0].mean(1) - .5).max(); ck(big < .02, f"largest balls hold half of the disc on the mean: worst {big:.3f}")
PHI = np.zeros((len(QG), len(NZ), len(RN), len(MU), NB)); PR = {}
for iq, q in enumerate(QG):
    for i, R in enumerate(RN):
        p = pA[i][..., None]; hh = lambda m: m * H(m * q / R ** 2); F = (hh(p + MU) - hh(p)).mean(2)         # [nz, rho, mu]
        PHI[iq, :, i] = np.einsum("nrm,jr,r->nmj", F, B0, wr)
P(f"[{time.time()-t0:.0f} s]"); BETA = {}
for h in (.1, .2):
    for cut in (0., h):
        op = np.stack([WV @ np.linalg.pinv(S_(q * SN[h] + Sx[cut][iq]), rcond=1e-9) for iq, q in enumerate(QG)]); tot = PHI.sum(-1); BETA[h, cut] = np.einsum("qj,qnrmj->qnrm", op, PHI - tot[..., None] * mr / mr.sum())
P("bend per a0 of the neighbour's pull, one neighbour of mass mu x the disc's on the axis at D = 60 disc lengths; SYN15's AQUAL bend beside it; push at the rim (4 R_d) over the centre")
from scipy.interpolate import CubicSpline
T15 = np.load(S15 + "/ring.npz"); R0 = np.linspace(-1, 1, 1)
def one(iq, mu, D, key):
    c = (np.arange(400) + .5) / 400; q = QG[iq]; R = np.exp(np.linspace(math.log(D / 2), math.log(RN[-1]), 300)); d = math.log(R[1] / R[0]); on = c > D / 2 / R[:, None]; b = RGI((NZ, np.log(RN), np.log(MU)), BETA[key][iq], bounds_error=False, fill_value=None); A, Cg = np.meshgrid(R, c, indexing="ij"); v = b(np.stack([np.clip(Cg, .05, .95), np.log(A), np.full_like(A, math.log(mu))], -1)); w = (q / np.pi * R[:, None] ** -2 * 2 * np.pi / 400 * d * c * v * on).sum(); pull = law(q * mu / D ** 2); return w, w / pull
for q in (.3, 1, 3, 10):
    iq = int(np.argmin(np.abs(np.log(QG / q)))); b15 = -np.exp(CubicSpline(np.log(T15["QG"]), np.log(-T15["0.2"][:, 0]))(math.log(QG[iq])))
    P(f"   q {QG[iq]:.2f}: AQUAL {b15:+.4f}; window law, mu 0.1, 1, 10, 100: " + " ".join(f"{one(iq, m, 60., (.2, 0.))[1]:+.4f}" for m in (.1, 1, 10, 100)) + "; smallest balls cut at the thickness " + " ".join(f"{one(iq, m, 60., (.2, .2))[1]:+.4f}" for m in (.1, 1, 10, 100)) + "; thickness 0.1 " + f"{one(iq, 1, 60., (.1, 0.))[1]:+.4f}")
iq = int(np.argmin(np.abs(np.log(QG)))); P("   distance (q 1, mu 10), D 15, 30, 60, 120, 240, 960: bend itself " + " ".join(f"{one(iq, 10, D, (.2, 0.))[0]:+.2e}" for D in (15., 30., 60., 120., 240., 960.)))
i = int(np.argmin(np.abs(np.log(RN / 100)))); r1 = lambda x: (lambda p: ((p + 10) * H((p + 10) / RN[i] ** 2) - p * H(p / RN[i] ** 2)).mean())(pA[i, 3][int(np.argmin(np.abs(rho - x)))]); P(f"   push on the rim (4) over the centre, q 1, mu 10, balls of 100: {r1(4)/r1(0):.3f}")
def push(x, q, mu, D):
    k = int(np.argmin(np.abs(rho - x))); R = np.exp(np.linspace(math.log(D / 2), math.log(3e5), 700)); d = math.log(R[1] / R[0]); c = (np.arange(200) + .5) / 200; pp = np.array([[pA[i, j, k] for j in range(len(NZ))] for i in range(len(RN))]); f = RGI((np.log(RN), NZ), pp, bounds_error=False, fill_value=None); A, Cg = np.meshgrid(R, c, indexing="ij"); p = f(np.stack([np.log(np.minimum(A, 5e3)), np.clip(Cg, .05, .95)], -1)); u_ = q / A[..., None] ** 2; F = ((p + mu) * H((p + mu) * u_) - p * H(p * u_)).mean(-1); return rho[k], (q / np.pi * R[:, None] ** -2 * 2 * np.pi / 200 * d * c * F * (c > D / 2 / R[:, None])).sum()
# neighbours that are not far: the bend with the geometry in full (the ball must swallow the neighbour as seen from each point of the disc) over the table's
ca = (np.arange(48) + .5) / 24 - 1; fa = (np.arange(48) + .5) / 24 * np.pi; CA, FA = [v.ravel() for v in np.meshgrid(ca, fa, indexing="ij")]; NV = np.stack([np.sqrt(1 - CA ** 2) * np.cos(FA), np.sqrt(1 - CA ** 2) * np.sin(FA), CA], -1); DN = np.array([8., 12., 20., 35., 60., 120., 300.]); QN = [int(np.argmin(np.abs(np.log(QG / q)))) for q in (.3, 1., 5.)]; MN = (1., 30.); PSI = (0., math.pi / 3); FN = np.zeros((len(DN), 3, 2, 2)); tq = (np.arange(40) + .5) / 40; prof_ = {}
for iD, D in enumerate(DN):
    for ip, psi in enumerate(PSI):
        E_ = np.zeros((3, 2, NB)); Xn = D * np.array([math.sin(psi), 0, math.cos(psi)])
        for k in range(0, 36, 1):
            if wr[k] < 1e-5: continue
            nf = 6; v = np.zeros((3, 2))
            for ph in (np.arange(nf) + .5) / nf * np.pi:                            # the mirror half is the same
                x = np.array([rho[k] * math.cos(ph), rho[k] * math.sin(ph), 0]); dv = Xn - x; pr_ = NV @ dv; on = pr_ > 1e-3 * D; n_ = NV[on]; Rk = (dv @ dv) / 2 / pr_[on]; R = Rk[:, None] / tq[None]                                   # R from Rk outward, even in 1/R: dR R^-3 = Rk^-2 t dt
                p = mdisc(np.hypot(x[0] + R * n_[:, :1], x[1] + R * n_[:, 1:2]), R * np.sqrt(1 - n_[:, 2:] ** 2)); base = n_[:, 2:] * tq[None] / 40 / Rk[:, None] ** 2 * 4 * np.pi / len(NV) / np.pi
                for a_, iq in enumerate(QN):
                    u_ = QG[iq] / R ** 2
                    for b_, m_ in enumerate(MN): v[a_, b_] += QG[iq] * (base * ((p + m_) * H((p + m_) * u_) - p * H(p * u_))).sum() / nf
            E_ += v[..., None] * (B0[:, k] * wr[k])
            if psi == 0: prof_[D, k] = v
        for a_, iq in enumerate(QN):
            op_ = WV @ np.linalg.pinv(S_(QG[iq] * SN[.2] + Sx[0.][iq]), rcond=1e-9)
            for b_, m_ in enumerate(MN): FN[iD, a_, b_, ip] = op_ @ (E_[a_, b_] - E_[a_, b_].sum() * mr / mr.sum()) / (one(iq, m_, D, (.2, 0.))[0] * math.cos(psi))
    P(f"   neighbour at {D:5.0f} R_d: bend with full geometry over the table's, q 0.3, 1, 5: mu 1 on the axis " + " ".join(f"{v:.2f}" for v in FN[iD, :, 0, 0]) + ", mu 30 " + " ".join(f"{v:.2f}" for v in FN[iD, :, 1, 0]) + "; 60 degrees off it mu 1 " + " ".join(f"{v:.2f}" for v in FN[iD, :, 0, 1]) + ", mu 30 " + " ".join(f"{v:.2f}" for v in FN[iD, :, 1, 1]) + f" [{time.time()-t0:.0f} s]")
ck(abs(np.median(FN[-1]) - 1) < .12, f"for a far neighbour (300) both agree: median {np.median(FN[-1]):.3f}")
rg = np.random.default_rng(8); NP = 2000; rd = np.interp((np.arange(NP) + .5) / NP, 1 - (1 + fr) * np.exp(-fr), fr); fd = rg.permutation(NP) * 2 * np.pi * .61803398875; X = np.stack([rd * np.cos(fd), rd * np.sin(fd), 0 * rd], -1) * KPC; nn_, dw_ = sphere(80, 48); a0 = FOOT["canonical"]; qq = QG[QN[1]]; m_ = qq * a0 * KPC ** 2 / G; mc = []; tb = []
for x in (.3, 4.):
    k = int(np.argmin(np.abs(rho - x))); x = rho[k]; v = [field(xp, np.vstack([X, [0, 0, 20 * KPC]]), np.append(np.full(NP, m_ / NP), m_), a0, nn_, dw_)[2] - field(xp, X, np.full(NP, m_ / NP), a0, nn_, dw_)[2] for xp in [np.array([x * math.cos(f_), x * math.sin(f_), 0]) * KPC for f_ in (np.arange(6) + .5) * np.pi / 6]]; mc.append(np.mean(v) / a0); tb.append(prof_[20., k][1, 0])
ck(max(abs(mc[i] / tb[i] - 1) for i in (0, 1)) < .03 and abs(mc[1] / mc[0] - tb[1] / tb[0]) < .02, f"push of a neighbour (mu 1, D 20, q 1) at 0.3 and 4 R_d: exact points ({NP} for the disc) {mc[0]:.5f} {mc[1]:.5f} a0; full geometry {tb[0]:.5f} {tb[1]:.5f}; rim over centre {mc[1]/mc[0]:.3f} against {tb[1]/tb[0]:.3f}")
np.savez(SC + f"/table{tag}.npz", QG=QG, MU=MU, RN=RN, NZ=NZ, DN=DN, FN=FN, **{f"b{h}_{c}": BETA[h, c] for h, c in BETA}); P(f"[{time.time()-t0:.0f} s]"); P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
