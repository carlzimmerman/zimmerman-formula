#!/usr/bin/env python3
"""BLW4 step 1: what is inside the balls round mock lenses. Positions and star masses of UniverseMachine galaxies (NWT31R's reduced file, read only); isolation rules through NWT31R's own lines.
For each group of lenses (KRR bins 1-4, Li, crowding quarters 1-4), each ball centre at distance c in random directions: galaxy baryons M_o(R) without the lens, for all R; and the mean number of galaxies per mass bin.
Then, for every member, footing and arm, the mean of joint - sum. nice -n 10 python3 -B blw4_mock.py AXIS -> cache/mock_AXIS.npz, blw4_mock_AXIS.out.  BLWD="1.1,1.3" runs P and those D instead -> *_X"""
from blw4_lib import *
import ctypes, time
ax = int(sys.argv[1]); t0 = time.time(); TG = XT; S = Say(f"blw4_mock_{ax}{TG}.out")
SRC = os.path.join(NW, "NWT31R_blind_review", "mock_env.py"); src = open(SRC).read(); argv = sys.argv; sys.argv = ["x", str(ax)]; n = {"__file__": SRC, "__name__": "m"}
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()) as log: exec(compile(src[:src.index("SEL = {")], SRC, "exec"), n)
sys.argv = argv; S(log.getvalue().strip().splitlines()[-1])
g, gx, gp, lm, cen, cand, kli, kki, veto, BOX, h, a, z0, EZ = (n[k] for k in ("g", "gx", "gp", "lm", "cen", "cand", "kli", "kki", "veto", "BOX", "h", "a", "z", "EZ")); from scipy.spatial import cKDTree
lgb = np.log10(10 ** lm * (1 + 10 ** (-.69 * lm + 6.63))); pos = np.ascontiguousarray(n["w"](g[:, :3])).astype(float); rng = np.random.default_rng(400 + ax)
S(f"galaxies {len(lm)}; baryons in galaxies / cosmic baryons (scale 1): {(10 ** lgb).sum() / (BOX / h) ** 3 / rb(0):.4f}")
def draw(pool, target, k):
    """k lenses from pool (indices), star masses following the target list (0.05 dex)"""
    e = np.arange(8.5, 12.31, .05); T = np.histogram(target, e)[0].astype(float); i = np.clip(np.digitize(lm[pool], e) - 1, 0, len(T) - 1); H = np.bincount(i, minlength=len(T)).astype(float); p = np.where(H[i] > 0, T[i] / np.maximum(H[i], 1), 0.); lost = T[H == 0].sum() / T.sum(); return rng.choice(pool, k, p=p / p.sum()), lost
KL = np.load(os.path.join(REPO, "real_research", "data", "lensing_rar", "lr_lenses.npz"))["logM"]; POP = np.load(os.path.join(NW, "NWT12R_blind_review", "blind_pop.npz"))["lm"]; GR = {}
for b, (x, y) in enumerate(zip((8.5, 10.3, 10.6, 10.8), (10.3, 10.6, 10.8, 11.))): GR[f"K{b + 1}"], l = draw(cand[kki], KL[(KL >= x) & (KL < y)], 1200); S(f"KRR bin {b + 1}: share of the real lenses below the mock's lightest lens {l:.3f}")
GR["L"], l = draw(cand[kli], POP, 2500); S(f"Li et al.: share without a mock lens {l:.3f}")
# crowding: largest within 1 Mpc across and 0.04 (1+z), log M* 10.9-11.3
phys = lambda R: R * h * (1 + z0); DZ = .04 * (1 + z0) * 2997.9 / EZ; c_ = np.where((lm >= 10.9) & (lm < 11.3))[0]; kp = veto(c_, gp, phys(1.), DZ, 0., 10.9); c_ = c_[kp]
f_ = lm > 9.7; q = np.where(f_)[0]; tr = cKDTree(gx[q], boxsize=BOX); lam = np.zeros(len(c_)); stars = np.zeros(len(c_))
for i, l in enumerate(tr.query_ball_point(gx[c_], phys(.5))): j = q[np.asarray(l, int)]; d = gp[j] - gp[c_[i]]; d -= BOX * np.round(d / BOX); j = j[(abs(d) < DZ) & (j != c_[i])]; lam[i] = len(j)
lam -= f_.sum() / BOX ** 3 * math.pi * phys(.5) ** 2 * 2 * min(DZ, BOX / 2); rk = np.argsort(np.argsort(lam + 1e-3 * rng.random(len(lam)))) / len(lam)
for k in range(4): p = c_[(rk >= k / 4) & (rk < (k + 1) / 4)]; GR[f"C{k + 1}"], l = draw(p, lm[c_], 1200); S(f"crowding quarter {k + 1}: {len(p)} lenses, excess neighbours {lam[(rk >= k / 4) & (rk < (k + 1) / 4)].mean():+.2f}, log M* {lm[p].mean():.3f} (drawn to the common mix: {lm[GR[f'C{k + 1}']].mean():.3f}), centrals {cen[p].mean():.2f}")
SCL = {"K": (.17, .30), "L": (.065, .19), "C": (0., .30)}                               # dex on all baryons, redshift of the ruler
B = ctypes.CDLL(os.path.join(CA, "balls.so")); NM = 80; MB = 9.0 + .05 * (np.arange(NM) + .5); mb = np.clip(((lgb - 9.) / .05).astype(np.int32), 0, NM - 1); mg = 10 ** lgb; pt = lambda x, t: x.ctypes.data_as(ctypes.POINTER(t)); D8, I8, I4, F4 = ctypes.c_double, ctypes.c_long, ctypes.c_int, ctypes.c_float
def sample(P, own, ci, nc, z):
    s = (1 + z) * h; M = np.zeros((len(P), len(RB)), np.float32); C = np.zeros((nc, len(RB), NM)); P = np.ascontiguousarray(np.mod(P, BOX)); own = own.astype(np.int64); ci = ci.astype(np.int32)
    e = B.balls(I8(len(lm)), pt(pos, D8), pt(mg, D8), pt(mb, I4), D8(BOX), I8(len(P)), pt(P, D8), pt(own, I8), pt(ci, I4), I4(nc), I4(len(RB)), D8(LRB[0] + math.log(s)), D8(LRB[1] - LRB[0]), I4(NM), pt(M, F4), pt(C, D8)); assert e == 0; return M, np.cumsum(C, 1)
R4 = RB ** 4; OUT = dict(MB=MB); fine = {}
RND = {z: sample(rng.uniform(0, BOX, (60000, 3)), np.full(60000, -1), np.zeros(60000), 1, z) for z in (.19, .30)}; S(f"random points done [{time.time() - t0:.0f} s]")
def means(M, C, npt, f, D, sc, z, arm, ml=None):
    """(first bracket, second bracket) x R^4, averaged; M (points, R), C counts per point"""
    sea = (1 - FG[sc]) * rb(z) * 4 * math.pi / 3 * RB ** 3 if arm == "U" else 0. * RB; d = dval(D, z); Mo = M * 10 ** sc + sea; eo = E(Mo, RB, f, d, z); lonesum = E(10 ** (MB + sc)[:, None], RB[None], f, d, z); s = (C / npt * lonesum.T).sum(1)
    b1 = (E(Mo + ml[:, None], RB, f, d, z) - eo - E(ml[:, None] * np.ones_like(RB), RB, f, d, z)).mean(0) if ml is not None else 0. * RB
    return b1 * R4, (eo.mean(0) - s) * R4, s * R4
FG = {sc: 10 ** sc * mg.sum() / (BOX / h) ** 3 / rb(0) for sc in (.17, .065, 0.)}; S("share of cosmic baryons in galaxies at the three scales: " + ", ".join(f"{k}: {v:.3f}" for k, v in FG.items()))
RD = {(k, f, D, arm): means(RND[SCL[k][1]][0], RND[SCL[k][1]][1][0], 60000, f, D, *SCL[k], arm)[1:] for k in SCL for f in FEET for D in MEM for arm in "GU"}
ND = 2; NCG = len(CG); u3 = lambda k: (lambda v: v / np.linalg.norm(v, axis=1)[:, None])(rng.normal(size=(k, 3)))
for nm, L in GR.items():
    sc, z = SCL[nm[0]]; s = (1 + z) * h; k = len(L); Cn = []; W1 = {}; ML = 10 ** (lgb[L] + sc); acc = {}
    for ic, c in enumerate(CG):
        nd = 1 if ic == 0 else ND; own = np.repeat(L, nd); P = pos[own] + c * s * u3(len(own)); M, C = sample(P, own, np.zeros(len(own)), 1, z); C = C[0]; Cn.append(C / len(own)); ml = np.repeat(ML, nd)
        for f in FEET:
            for D in MEM:
                for arm in "GU":
                    b1, b2, su = means(M, C, len(own), f, D, sc, z, arm, ml); r2, rs = RD[nm[0], f, D, arm]; acc.setdefault((f, D, arm, "b1"), []).append(b1); acc.setdefault((f, D, arm, "b2"), []).append(b2 - r2); acc.setdefault((f, D, arm, "su"), []).append(su - rs)
                    if nm[0] == "K" and arm == "U" and D in ("P", 5.55, "Dc", 200.): acc.setdefault((f, D, "U-", "b1"), []).append(means(M, C, len(own), f, D, sc, z, arm, ml * 10 ** -.09)[0])
    for (f, D, arm, w), v in acc.items(): OUT[f"{nm}|{f}|{name(D)}|{arm}|{w}"] = np.array(v)
    C0 = Cn[0]; Mm = 10 ** (MB + sc); OUT[f"{nm}|newt"] = C0 @ Mm - (RND[z][1][0] / 60000) @ Mm; OUT[f"{nm}|C0"] = C0; OUT[f"{nm}|ml"] = ML; OUT[f"{nm}|lm"] = lm[L]
    S(f"{nm}: {k} lenses, mean log M_b {np.log10(ML.mean()):.3f}; neighbours' baryons / lens baryons above the mean inside 0.1, 0.3, 1, 3 Mpc: " + ", ".join(f"{np.interp(math.log(r), LRB, OUT[f'{nm}|newt']) / ML.mean():+.3f}" for r in (.1, .3, 1., 3.)) + f" [{time.time() - t0:.0f} s]")
np.savez(os.path.join(CA, f"mock_{ax}{TG}.npz"), **OUT); S.save()
