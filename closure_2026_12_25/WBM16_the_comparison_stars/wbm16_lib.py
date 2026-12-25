"""WBM16: shared tools. The finder is WBM15's (`wbm15_find.py`), here for many stars at once; `python3 -B wbm16_lib.py` checks that both give the same numbers on WBM15's stars.
A set of stars S is a dict of tables (star, visit): t years, s c sine and cosine of the scan angle, f parallax factor, e stated error, ok visit is there, blk block of visits less than 4 days apart; w positions (mas)."""
import os, sys
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
sys.dont_write_bytecode = True
import numpy as np
np.seterr(all="ignore")                                        # the Mac matrix library raises false alarms
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); EXT = os.path.join(ROOT, "_external_data"); DRY = os.environ.get("WBM16_DRY"); O = DRY or os.path.join(EXT, "wbm16"); O15 = os.path.join(EXT, "wbm15"); O2 = os.path.join(EXT, "wbm15_second"); W15 = os.path.join(ROOT, "closure_2026_12_24/WBM15_hidden_stars_visit_by_visit"); DATA = os.path.join(ROOT, "real_research/data/widebinaries/dr4ea1")
LINE, FIRM, MED, GAP = 13.8, 9.2, 2 * np.log(2), 4 / 365.25; ED = np.array([13.8, 20, 30, 50, 100, 200, 1e12]); HALF = np.array([13.8, 20, 30, 1e12])
load = lambda f: dict(np.load(f))


def open_ok():
    """the lock: no position of a field star, control or late pair before the fetch says DONE and its record holds every star asked for"""
    if open(os.path.join(DATA, "FETCH_STATE")).read().strip() != "DONE": return False
    import json
    have = set()
    for l in open(os.path.join(DATA, "manifest.jsonl")):
        if l.strip(): have.update(int(i) for i in json.loads(l)["ids"])
    W = np.load(os.path.join(O, "who.npz")); cat = np.load(os.path.join(DATA, "samples_base.npz"))["cat"]; miss = [int(i) for a in (W["field"], W["ctrl"], cat) for i in a if int(i) not in have]
    if miss: print("the fetch says DONE but its record lacks %d stars: nothing is opened" % len(miss))
    return not miss


def need_open():
    if DRY:                                                    # a dry run: a folder of made-up lists that may name stars of WBM15 only
        w, r = load(os.path.join(DRY, "who.npz")), load(os.path.join(EXT, "wbm16/who.npz")); mine = np.r_[w["field"], w["ctrl"]]; F = load(os.path.join(O15, "found.npz")); assert np.isin(mine, F["sid"][F["used"]]).all() and not np.isin(mine, np.r_[r["field"], r["ctrl"]]).any(), "a dry run may not touch new stars"; return
    if not open_ok(): raise SystemExit("LOCKED: the fetch is not DONE; nothing was opened")


def pad(G, w=None, sel=None, drop=None):
    """from one long list of visits (offsets G['off']) to tables; drop: visits to leave out"""
    off = G["off"]; idx = np.arange(len(off) - 1) if sel is None else np.asarray(sel); n = np.diff(off)[idx]; m = n.max(); S = {}; col = np.arange(m)[None] < n[:, None]; at = np.concatenate([np.arange(off[i], off[i + 1]) for i in idx]); put = lambda v, fill=0.: (lambda T: (T.__setitem__(col, v[at]), T)[1])(np.full(col.shape, fill, float))
    S["ok"] = col.copy()
    if drop is not None: S["ok"][col] &= ~drop[at]
    S["t"] = put(G["t"]); th = put(G["th"]); S["s"], S["c"] = np.sin(th) * col, np.cos(th) * col; S["f"] = put(G["fw"]); S["e"] = put(G["s"], 1.); S["nccd"] = put(G["nccd"].astype(float)); S["blk"] = blocks(S["t"], S["ok"])
    if w is not None: S["w"] = np.where(S["ok"], put(w), 0.)
    return S


def blocks(t, ok, gap=GAP):
    """number of the block of each visit, counted along the visits that are there"""
    last = np.maximum.accumulate(np.where(ok, t, -99.), 1); prev = np.c_[np.full(len(t), -99.), last[:, :-1]]; new = ok & (t - prev > gap); b = np.cumsum(new, 1) - 1; return np.where(ok, np.maximum(b, 0), 0)


def cut(S, q, w=None):
    """stars q only, tables cut to their longest row"""
    m = int(np.flatnonzero(S["ok"][q].any(0)).max()) + 1; R = {k: v[q][:, :m] for k, v in S.items() if v.ndim == 2}
    if w is not None: R["w"] = w[q][:, :m]
    return R


def design(S): t, s, c = S["t"], S["s"], S["c"]; return np.stack([s, c, t * s, t * c, S["f"], t * t / 2 * s, t * t / 2 * c, t ** 3 / 6 * s, t ** 3 / 6 * c], -1) * S["ok"][..., None]


def chain(X, w, iv, k=9):
    """one factor gives chi square of the paths with 5, 7 (and 9) numbers"""
    Y = X[..., :k] * iv[..., None]; M = np.matmul(np.swapaxes(Y, 1, 2), X[..., :k]); d = np.sqrt(np.maximum(np.einsum("nii->ni", M), 1e-300)); M = M / d[:, :, None] / d[:, None] + 1e-12 * np.eye(k); L = np.linalg.cholesky(M); z = np.linalg.solve(L, (np.einsum("nvi,nv->ni", Y, w) / d)[..., None])[..., 0]; y = (iv * w * w).sum(1); q = np.cumsum(z * z, 1); return L, z, d, y - q[:, 4], y - q[:, 6], y - q[:, k - 1]


back = lambda L, z, d, k: np.linalg.solve(np.swapaxes(L[:, :k, :k], 1, 2), z[:, :k, None])[..., 0] / d[:, :k]
turn = lambda D, nu: nu * np.log1p(np.maximum(D, 0) / nu)       # as a chi square of 2 freedoms with the same chance


def bendcov(L, d): Li = np.linalg.inv(L[:, :7, :7])[:, :, 5:7]; return np.einsum("nki,nkj->nij", Li, Li) / d[:, 5:7, None] / d[:, None, 5:7]


def extra(X, w, S, steps=22):
    """x per star so that chi square of the 9-number path is visits - 9; 0 if it is below that. steps = 0: the quick way (visits / chi square is nearly straight in x^2, so a few secant steps do it)"""
    ok, e2 = S["ok"], S["e"] ** 2; nu = ok.sum(1) - 9.; f = lambda v: chain(X, w, ok / (e2 + v[:, None]))[5]; c0 = f(np.zeros(len(w)))
    if steps == 0:
        mean = ok.sum(1) / (ok / e2).sum(1); a, ha = np.zeros(len(w)), nu / c0 - 1; v = np.where(c0 > nu, mean * (c0 / nu - 1), 0.); up = c0 > nu
        for _ in range(7): h = nu / f(v) - 1; d = h - ha; new = np.where(up & (np.abs(d) > 1e-13) & (np.abs(h) > 1e-9), v - h * (v - a) / np.where(d == 0, 1, d), v); a, ha, v = v, h, np.clip(new, v / 5, v * 5)
        return np.sqrt(v), nu
    lo = np.zeros(len(w)); hi = np.where(c0 > nu, np.sqrt(np.maximum(c0 / nu, 1)) * np.where(ok, S["e"], 0).max(1) * 1.5, 0.)
    for _ in range(steps): m = (lo + hi) / 2; big = chain(X, w, ok / (e2 + m[:, None] ** 2))[5] > nu; lo, hi = np.where(big, m, lo), np.where(big, hi, m)
    return (lo + hi) / 2, nu


def whole(S, w=None, full=False, steps=22):
    """D (bend), D2 (change of bend), bend, x; with full also left-overs of the 9-number path for the sign turns, and the straight path"""
    X = design(S); w = S["w"] if w is None else w; x, nu = extra(X, w, S, steps); iv = S["ok"] / (S["e"] ** 2 + x[:, None] ** 2); L, z, d, c5, c7, c9 = chain(X, w, iv); o = dict(x=x, nu=nu, D=turn(c5 - c7, nu), D2=turn(c7 - c9, nu), g=back(L, z, d, 7)[:, 5:7], C=bendcov(L, d))
    if full: p9, p5 = back(L, z, d, 9), back(L, z, d, 5); T = np.einsum("nij,nvj->nvi", np.linalg.inv(L), X / d[:, None]); h = np.clip((T ** 2).sum(-1) * iv, 0, .95); r9 = w - np.einsum("nvi,ni->nv", X, p9); o.update(p5=p5, left=np.where(S["ok"], r9 / np.sqrt(1 - h), 0.), r9=np.where(S["ok"], r9, 0.), r5=np.where(S["ok"], w - np.einsum("nvi,ni->nv", X[..., :5], p5), 0.))
    return o


def smallest(S, w, x, nu, D, only=9.):
    """D with any one block of visits left out, the smallest (WBM15's `low`), for stars with D above `only`; the others keep D"""
    X = design(S); low = D.copy()
    for a in np.flatnonzero(D > only):
        B = np.unique(S["blk"][a][S["ok"][a]]); ok = np.stack([S["ok"][a] & (S["blk"][a] != b) for b in B]); ok = ok[ok.sum(1) >= 20]
        if len(ok): _, _, _, c5, c7, _ = chain(np.broadcast_to(X[a], (len(ok),) + X[a].shape), np.broadcast_to(w[a], ok.shape), ok / (S["e"][a] ** 2 + x[a] ** 2), 7); low[a] = min(low[a], turn(c5 - c7, nu[a]).min())
    return low


def halves(S, w, x, nu, gap=GAP, least=15):
    """blocks go in turn to halves A and B; each its own 7-number path with the whole star's errors. -> D (star, half), bend (star, half, 2); a star with a half of fewer than 15 visits does not count"""
    X = design(S); b = S["blk"] if gap == GAP else blocks(S["t"], S["ok"], gap); D, g = [], []
    for h in (0, 1):
        ok = S["ok"] & (b % 2 == h); L, z, d, c5, c7, _ = chain(X, w, ok / (S["e"] ** 2 + x[:, None] ** 2), 7); few = ok.sum(1) < least; D.append(np.where(few, np.nan, turn(c5 - c7, nu))); g.append(np.where(few[:, None], np.nan, back(L, z, d, 7)[:, 5:7]))
    D, g = np.stack(D, 1), np.stack(g, 1); bad = np.isnan(D).any(1); D[bad] = np.nan; g[bad] = np.nan; return D, g      # one half too short: the star drops out, as in WBM15


def pieces(S, f, n=1500):
    """f(cut set, star numbers) piece by piece, stars with alike numbers of visits together, answers in the old order"""
    o = np.argsort(S["ok"].sum(1), kind="stable"); R = []
    for i in range(0, len(o), n): q = o[i:i + n]; R.append(f(cut(S, q), q))
    inv = np.argsort(o); m = S["ok"].shape[1]; return {k: np.concatenate([np.pad(r[k], ((0, 0), (0, m - r[k].shape[1]))) if k in ("left", "r9", "r5") else r[k] for r in R])[inv] for k in R[0]}


def catalogue(ids, names=("phot_g_mean_mag", "parallax", "ruwe")):
    """Gaia's own numbers for these stars"""
    S = np.load(os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract/stage_A.npz")); s = S["source_id"]; o = np.argsort(s); at = o[np.minimum(np.searchsorted(s, ids, sorter=o), len(s) - 1)]; assert (s[at] == ids).all(); return {n: S[n][at].astype(float) for n in names}


edges = lambda G: np.quantile(G, np.arange(.1, .95, .1))
middle = lambda D, b: np.array([np.nanmedian(D[b == i]) / MED for i in range(10)])


if __name__ == "__main__":
    G, P, F = load(os.path.join(O15, "geometry.npz")), load(os.path.join(O15, "positions.npz")), load(os.path.join(O15, "found.npz")); q = np.flatnonzero(F["used"]); q = q[np.random.default_rng(1).permutation(len(q))[:3000]]; q = np.unique(np.r_[q, np.flatnonzero(F["used"] & (F["D1"] > 25))]); S = pad(G, P["w"], q); r = pieces(S, lambda s, i: (lambda o: dict(o, low=smallest(s, s["w"], o["x"], o["nu"], o["D"])))(whole(s)))
    for n, a, b in (("D of the bend", r["D"], F["D1"][q]), ("D of its change", r["D2"], F["D2"][q]), ("D less a block", r["low"], F["low"][q])): print("%-18s largest difference %.1e of (D + 1), %d stars" % (n, np.max(np.abs(a - b) / (b + 1)), len(q)))
    print("bend               largest difference %.1e of its error;  extra error: %.1e mas" % (np.max(np.abs(r["g"][:, 0] - F["ga"][q]) / np.sqrt(F["Caa"][q])), np.max(np.abs(r["x"] - F["x"][q]))))
    import time
    a = np.flatnonzero(F["used"]); T = pad(G, P["w"], a); t0 = time.time(); r = pieces(T, lambda s, i: whole(s, steps=0)); t1 = time.time(); print("the quick way: largest difference of D %.1e of (D + 1), %d stars in %.1f s" % (np.nanmax(np.abs(r["D"] - F["D1"][a]) / (F["D1"][a] + 1)), len(a), t1 - t0))
    print("the lock now: %s" % ("open" if open_ok() else "shut"))
