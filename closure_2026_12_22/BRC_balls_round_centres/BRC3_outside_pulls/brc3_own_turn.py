"""BRC3 question 4, check of the missed line: the same discs at 10 R_e with the 12 directions turned at random (4 turns, averaged) and Newton's part from the mass inside the sphere (exact). All discs that missed and 90 that held. nice -n 10 python3 -W ignore -B brc3_own_turn.py -> brc3_own_turn.out. Information only; footings never pooled."""
import sys; sys.argv = ["x", "lib"]
import brc3_own as Q
from brc3_own import *
from scipy.stats import special_ortho_group
from scipy.special import erf
Z = np.load(os.path.join(B.SC, "own_0.npz")); pk, o = Z["pick"], Z["o"]; c0 = np.array([np.abs(o[:, 0, 1, f].sum(1) / o[:, 0, 0, f].sum(1) - 1) for f in (0, 1)]); bad = (c0 >= .05).any(0); rng = np.random.default_rng(8); ho = rng.choice(np.where(~bad)[0], 90, replace=False); use = np.concatenate([np.where(bad)[0], ho]); ICO0 = Q.ICO.copy(); ROT = special_ortho_group.rvs(3, size=4, random_state=5)
def inside(d, v, r):
    """share of a Gaussian of variance v, centre at distance d, inside a sphere of radius r"""
    s = np.sqrt(v); d = np.maximum(d, 1e-6 * s); a, b = (r + d) / s / 2 ** .5, (r - d) / s / 2 ** .5; return .5 * (erf(a) + erf(b)) - s / (2 * np.pi) ** .5 / d * (np.exp(-b ** 2) - np.exp(-a ** 2))
new, nw, ex = [], [], []; t0 = time.time()
for i in pk[use]:
    X, J = neighbours(i); w = np.linalg.norm(X[:, 0], axis=1) < RMAX if len(J) else np.zeros(0, bool); x, mu, va, ty, mo, xb = bodies(i, X[w, 0] * 1e3 if len(J) else X[:, 0], J[w] if len(J) else J); me = (x[:8], mu[:8], va[:8], ty[:8], xb[0]); mn_ = lmean(dD[i]); r = 10 * 1.678 * RD[i]; al, wi = np.zeros((2, 3)), np.zeros((2, 3))
    for R_ in ROT: Q.ICO = ICO0 @ R_.T; al += own([me], r, means=mn_) / 4; wi += own([(x, mu, va, ty, xb[0])] + [(np.zeros((0, 3)), np.zeros(0), np.zeros(0), np.zeros(0, int), y) for y in xb[1:]], r, c=xb[0], means=mn_) / 4 if len(xb) > 1 else al / 4
    f = inside(np.linalg.norm(x, axis=1), va, r); ng = B.GK * np.array([(mu * f)[:8].sum(), (mu * f).sum()]) / r ** 2 - 4 * math.pi / 3 * B.GK * sum(mn_) * r; ex.append(ng[1] / ng[0] - 1); nw.append(wi[0, 0] / al[0, 0] - 1); wi[:, 0] = ng[1]; al[:, 0] = ng[0]; new.append(np.abs(wi.sum(1) / al.sum(1) - 1))
new = np.array(new).T; ex, nw = np.array(ex), np.array(nw); nb = bad.sum(); P("BRC3 own pull at 10 R_e, directions turned and Newton exact. Information only; footings never pooled")
P(f"   Newton's change, 48 directions against the mass inside: median difference {np.median(np.abs(ex-nw)):.1e}, 95 per cent {np.percentile(np.abs(ex-nw),95):.1e}")
for f, ft in enumerate(B.FEET): b0 = c0[f, use] >= .05; b1 = new[f] >= .05; k = np.arange(len(use)) < nb; miss = (b1 & k).sum() + (b1 & ~k).mean() * (~k).mean() ** -1 * (len(pk) - nb) ; P(f"   [{ft}] of {b0.sum()} that missed {int((b0 & b1).sum())} miss again; of {int((~b0).sum())} that held {int((~b0 & b1).sum())} now miss; line holds for {100*(1-miss/len(pk)):.1f} per cent (first run {100*(c0[f]<.05).mean():.1f})")
save("brc3_own_turn.out")
