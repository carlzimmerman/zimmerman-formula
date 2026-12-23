"""ALS1: the reading by the frozen rules. python3 -B -W ignore als1_read.py canonical|alt -> als1_read_<footing>.out, .json"""
from als1_lib import *; from scipy.stats import chi2; ft = sys.argv[1]; O = {}; SYS = .012; LN = np.log(10); Q = sets(ft); u3 = lambda q: list(q.u.T)
def read(Q, regs, use=None, nb=400, k=1):
    """regs: wanted columns first (k of them). Full covariance from each way; the word uses the largest error of each number."""
    E, R, X = table_(Q, regs, use=use); b = solve(E, R); p = R.shape[1]; rng = np.random.default_rng(8); un = X / np.linalg.norm(X, axis=1)[:, None]; cov = []
    for way in ("40", "80", "sky"):
        B_ = []
        for _ in range(5):
            c = patches(un, rng) if way == "sky" else cubes_(X, float(way), rng); m = c.max() + 1; A = np.stack([np.bincount(c, R[:, i] * R[:, j], m) for i in range(p) for j in range(p)], 1).reshape(m, p, p); r = np.stack([np.bincount(c, R[:, i] * E, m) for i in range(p)], 1); w = rng.multinomial(m, np.full(m, 1 / m), nb // 5).astype(float); B_.append(np.linalg.solve(np.einsum("ij,jkl->ikl", w, A), (w @ r)[:, :, None])[:, :, 0])
        cov.append(np.cov(np.concatenate(B_)[:, :k].T).reshape(k, k))
    SH = np.array([solve(*table_(Q, regs, [q.e[L.perm(q.g, rng)] for q in Q] if use is None else [shuffled(q, use(q), rng) for q in Q], use)[:2])[:k] for _ in range(120)]); cov.append(np.cov(SH.T).reshape(k, k)); return dict(b=b[:k], cov=cov, n=len(E), s=np.max([np.sqrt(np.diag(c)) for c in cov], 0))
def claims(lab, Q, more=lambda q: [q.y], use=None):
    o = []
    for k, (p, D0) in CLAIM.items(): r = read(Q, lambda q: [q.u @ p] + more(q), use); D, s = LN * r["b"][0], LN * r["s"][0]; e = np.hypot(s, .028); t = np.hypot(e, .04); w = "RULED OUT" if D0 - D >= 3 * t and D < D0 / 2 else "CONFIRMED" if abs(D - D0) <= 2 * t and D >= 3 * e else "CANNOT TELL"; o.append(f"{k[:5]} D {D:+.3f} +- {s:.3f} (total {e:.3f}), {(D0 - D) / t:.1f} errors below {D0}: {w}"); O[lab + "|" + k[:5]] = [float(D), float(s), w]
    return "; ".join(o)
def free(lab, Q, more=lambda q: [q.y], use=None):
    r = read(Q, lambda q: u3(q) + more(q), use, k=3); d = r["b"]; P = patches.__globals__["np"].random.default_rng(1).normal(size=(4000, 3)); P /= np.linalg.norm(P, axis=1)[:, None]; C = [c + SYS ** 2 * np.eye(3) for c in r["cov"]]; ch = min(d @ np.linalg.solve(c, d) for c in C); ep = np.sqrt(np.max([np.einsum("ij,jk,ik->i", P, c, P) for c in C], 0)); up = LN * (np.abs(P @ d) + 2 * ep).max(); pr = chi2.sf(ch, 3); l, b = togal(d); w = "SAME, BELOW 10 PER CENT" if pr > .0455 and up < .10 else "NOT THE SAME if halves agree" if pr < .0027 else "CANNOT TELL"; O[lab + "|free"] = [list(map(float, d)), float(pr), float(up), w]; return f"free: d {np.round(d, 4)} +- {np.round(r['s'], 4)}, size {LN * np.linalg.norm(d):.3f} towards l {l:.0f} b {b:.0f}, chi-square {ch:.1f} for 3, chance {pr:.3f}, largest allowed {up:.3f}: {w}  n {r['n']}", d
def row(lab, Q, **k): f, d = free(lab, Q, **k); say(f"{lab}\n    {claims(lab, Q, **k)}\n    {f}"); return d
say(ft); row("MAIN", Q); F_, OLD = ("one", "edge", "cf4"), ("oldF", "oldA")
a = row("* old sets only", [q for q in Q if q.tag in OLD]); b = row("* fresh sets only", [q for q in Q if q.tag in F_]); say(f"    old and fresh point {np.degrees(np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b))):.0f} degrees apart")
row("nearer than 60 Mpc", Q, use=lambda q: q.D < 60); row("* beyond 60 Mpc", Q, use=lambda q: q.D >= 60); row("* unknown outside flow left free (3 terms, 1 / cz)", Q, more=lambda q: [q.y] + list((q.u * (60 / q.D)[:, None]).T)); row("* crowding not held", Q, more=lambda q: []); row("* more than 40 degrees off the plane", Q, use=lambda q: np.abs(q.u @ GX[2]) > np.sin(np.radians(40))); row("* speed through the cosmos held", Q, more=lambda q: [q.y, q.x])
for t in F_ + OLD: row(f"without {t}", [q for q in Q if q.tag != t])
for lab, kw in (("* line shape and size out", dict(extra=("shape", "size"))), ("plain cz / 70", dict(mode="cz")), ("width W50", dict(how="W50"))): row(lab, sets(ft, **kw))
save(f"als1_read_{ft}.out"); json.dump(O, open(HERE + f"/als1_read_{ft}.json", "w"), indent=1)
