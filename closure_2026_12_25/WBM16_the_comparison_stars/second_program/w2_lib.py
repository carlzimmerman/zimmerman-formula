"""WBM16, second program (blind): lock, stars, own finder, halves. Rules: ../FROZEN_CRITERIA.md
Places: mode "dry" = WBM15's stars stand in for the field (tests); mode "real" = the one reading, only after DONE."""
import os, sys, json
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
sys.dont_write_bytecode = True
import numpy as np
np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "../../.."))
EXT = os.path.join(ROOT, "_external_data"); BIG = os.path.join(EXT, "wbm16_second"); WB = os.path.join(ROOT, "real_research/data/widebinaries")
EA = os.path.join(WB, "dr4ea1"); MODE = os.environ.get("W2_MODE", "dry"); OUT = os.path.join(BIG, MODE); DRY = os.path.join(BIG, "dry"); OWN = MODE == "own" or MODE.startswith("fake"); REAL = MODE in ("real", "rehearse")          # rehearse: the real lists, made-up positions
VARS = ("base",) if OWN else ("base", "nom", "b10")           # all visits; two-peaked and blended visits out; blocks of 10 days
LINE, FIRM = 13.8, 9.2; STEPS = np.array([13.8, 20, 30, 50, 100, 200, np.inf]); MED = 2 * np.log(2); GCUT = 15.1; GONEW = 7105 / 7416; NEWTON = 30.1 / 7105
KINDS = ("acceleration", "orbit in positions", "speeds or eclipses")          # list kinds 1, 2+3, 4 of who.npz
load = lambda f: dict(np.load(f))
say = lambda *a: print(*a, flush=True)


# ---------------------------------------------------------------- lock
def records():
    return [json.loads(x) for x in open(os.path.join(EA, "manifest.jsonl")) if x.strip()]


def who(): return load(os.path.join(EXT, "wbm16/who.npz"))


def lock():
    """FETCH_STATE is exactly DONE and the manifest covers every star wanted. Else: a message, exit, nothing opened. Returns star -> file."""
    if MODE != "real": sys.exit("LOCK: a program for the real stars was called in mode " + MODE)
    st = open(os.path.join(EA, "FETCH_STATE")).read().strip()
    if st != "DONE": sys.exit("LOCK: the download says %r, not DONE. Nothing opened." % st)
    W = who(); want = np.unique(np.r_[W["field"], W["ctrl"], load(os.path.join(EA, "samples_base.npz"))["cat"]]); where = {}
    for r in records():
        for i in r.get("ids") or []: where[int(i)] = r["file"]
    miss = [int(i) for i in want if int(i) not in where]
    if miss: sys.exit("LOCK: DONE, but the manifest lacks %d of %d stars. Nothing opened." % (len(miss), len(want)))
    return {int(i): where[int(i)] for i in want}


# ---------------------------------------------------------------- stars with their visits (flat arrays, padded piece by piece)
class Stars:
    """visits of many stars. ids sorted; row i holds visits st[i] ... st[i]+cnt[i]-1 in order of time"""
    def __init__(self, V, ids=None):
        if ids is not None: q = np.isin(V["sid"], ids); V = {k: v[q] for k, v in V.items()}
        o = np.lexsort((V["t"], V["sid"])); V = {k: v[o] for k, v in V.items()}
        self.V = V; self.ids, self.st, self.cnt = np.unique(V["sid"], return_index=True, return_counts=True); self.row = np.repeat(np.arange(len(self.ids)), self.cnt)
        self.first = np.r_[True, np.diff(self.row) > 0]; self.gap = np.where(self.first, np.inf, np.diff(V["t"], prepend=0) * 365.25)
        self.set_blocks(4.)

    def set_blocks(self, days):
        c = np.cumsum(self.gap > days); self.blk = c - c[self.st][self.row]          # number of the block, from 0

    def find(self, ids):
        q = np.minimum(np.searchsorted(self.ids, ids), len(self.ids) - 1); return np.where(self.ids[q] == ids, q, -1)

    def pieces(self, rows, size=700):
        rows = rows[np.argsort(self.cnt[rows], kind="stable")]
        for a in range(0, len(rows), size): yield rows[a:a + size]

    def pad(self, rows, *arr):
        """flat arrays as (star, visit); first the mask"""
        m = self.cnt[rows].max(); j = np.arange(m)[None]; ok = j < self.cnt[rows][:, None]; k = np.where(ok, j + self.st[rows][:, None], 0); return [ok] + [np.where(ok, a[k], 0) for a in arr]

    def flat(self, rows, P, out):
        """write a padded array back"""
        j = np.arange(P.shape[1])[None]; ok = j < self.cnt[rows][:, None]; out[(j + self.st[rows][:, None])[ok]] = P[ok]

    def design(self, rows):
        """last four columns: steady bend, change of bend"""
        ok, t, s, c, f = self.pad(rows, *(self.V[k] for k in "tscf")); return ok, np.stack([s, c, f, t * s, t * c, t * t / 2 * s, t * t / 2 * c, t ** 3 / 6 * s, t ** 3 / 6 * c], -1)


# ---------------------------------------------------------------- the finder: orthogonal triangles (QR), extra error by Newton steps
def triangle(X, w, iv):
    """R of the QR of the weighted [path | positions], columns scaled. The last column holds the fitted parts"""
    r = np.sqrt(iv); k = X.shape[-1]; Y = np.empty(X.shape[:2] + (k + 1,)); Y[..., :k] = X * r[..., None]; Y[..., k] = w * r; d = np.sqrt((Y ** 2).sum(1)) + 1e-300; d[:, k] = 1
    return np.linalg.qr(Y / d[:, None], mode="r"), d


def bend_of(R, d, j=5):
    """steady bend (east, north) of the 7-number path and its covariance (ee, en, nn)"""
    a, b, e = R[:, j, j] * d[:, j], R[:, j, j + 1] * d[:, j + 1], R[:, j + 1, j + 1] * d[:, j + 1]; q2 = R[:, j + 1, -1] / e; q1 = (R[:, j, -1] - b * q2) / a; i11, i12, i22 = 1 / a, -b / (a * e), 1 / e
    return np.stack([q1, q2], 1), np.stack([i11 ** 2 + i12 ** 2, i12 * i22, i22 ** 2], 1)


def params(R, d, k): return np.linalg.solve(R[:, :k, :k], R[:, :k, -1:])[..., 0] / d[:, :k]


def extra(X, w, e2, use, n=8):
    """extra variance per visit: chi square of the 9-number path = its freedoms (zero if already below). Newton on freedoms / chi square, nearly straight in the variance."""
    nu = use.sum(1) - 9.; s2 = np.zeros(len(w))
    for _ in range(n):
        iv = use / (e2 + s2[:, None]); R, d = triangle(X, w, iv); c9 = R[:, 9, 9] ** 2; r = w - np.einsum("nvi,ni->nv", X, params(R, d, 9)); g = (r * r * iv * iv).sum(1)
        new = np.maximum(s2 + (1 - nu / c9) * c9 * c9 / np.maximum(nu * g, 1e-300), 0); far = np.abs(new - s2) > 1e-4 * (new + 1e-6); s2 = new
        if not far.any(): break
    return s2, nu, r


def as_chi2(fall, c9, nu): return nu * np.log1p(np.maximum(fall, 0) / np.maximum(c9, 1e-12))     # same chance as an F ratio with 2 and nu freedoms


def whole(X, w, e, ok, use=None):
    """one star, all visits. use = None: visits more than 5 widths off the 9-number path are left out (at most a tenth); else the given ones."""
    e2 = np.where(ok, e * e, 1.)
    if use is None:
        use = ok.copy(); cap = ok.sum(1) // 10
        for _ in range(3):
            r = extra(X, w, e2, use, n=5)[2]; wd = 1.4826 * np.nanmedian(np.where(use, np.abs(r), np.nan), 1); q = np.where(ok, np.abs(r) / np.sqrt(np.maximum(e2, wd[:, None] ** 2)), 0); lim = np.sort(q, 1)[:, ::-1][np.arange(len(q)), cap]; use = ok & (q <= np.maximum(5, lim)[:, None])
    s2, nu, r9 = extra(X, w, e2, use); iv = use / (e2 + s2[:, None]); R, d = triangle(X, w, iv); c9 = R[:, 9, 9] ** 2; acc, cov = bend_of(R, d); fall = R[:, 5, 9] ** 2 + R[:, 6, 9] ** 2
    return dict(use=use, s2=s2, nu=nu, c9=c9, D=as_chi2(fall, c9, nu), acc=acc, cov=cov, r9=np.where(ok, r9, 0), iv=iv, R=R, d=d)


def leverage(X, o):
    Q = np.linalg.solve(np.swapaxes(o["R"][:, :9, :9], 1, 2), np.swapaxes(X / o["d"][:, None, :9], 1, 2)); return (Q ** 2).sum(1) * o["iv"]


def half(X, w, iv, sel, c9, nu):
    """own 7-number path of a part of the visits, errors and freedoms of the whole star. A part with under 10 visits gives nothing."""
    v = iv * sel; R, d = triangle(X[..., :7], w, v); acc, cov = bend_of(R, d); D = as_chi2(R[:, 5, 7] ** 2 + R[:, 6, 7] ** 2, c9, nu); bad = ((v > 0).sum(1) < 10) | ~np.isfinite(acc).all(1) | ~np.isfinite(D)
    return np.where(bad, 0, D), np.where(bad[:, None], 0, acc), ~bad


def firmness(X, w, o, blk, i):
    """smallest D of star i when any one block of visits is left out (extra error kept)"""
    b = np.unique(blk[i][o["use"][i]]); IV = np.where(blk[i][None] == b[:, None], 0, o["iv"][i][None]); R, d = triangle(np.broadcast_to(X[i], (len(b),) + X[i].shape), np.broadcast_to(w[i], IV.shape), IV); return as_chi2(R[:, 5, 9] ** 2 + R[:, 6, 9] ** 2, R[:, 9, 9] ** 2, (IV > 0).sum(1) - 9.).min()


# ---------------------------------------------------------------- ten bins of brightness, catalogue, signs
def edges(G): return np.quantile(G, np.arange(.1, .95, .1))
def tenth(G, ed): return np.searchsorted(ed, G)
def middles(D, b): return np.array([np.median(D[b == i]) / MED if (b == i).any() else 1. for i in range(10)])


def catalogue(ids):
    """what the main table says of these stars"""
    f = os.path.join(BIG, "catalogue.npz")
    if not os.path.exists(f):
        Z = np.load(os.path.join(WB, "dr4_extract/stage_A.npz")); s = Z["source_id"]; W = who(); P = load(os.path.join(EXT, "wbm_shared/pairs.npz")); q = np.isin(s, np.r_[W["field"], W["ctrl"], W["gid"].ravel(), load(os.path.join(EA, "samples_base.npz"))["cat"], P["U_main|source_id1"], P["U_main|source_id2"]]); o = np.argsort(s[q]); np.savez(f, **{k: Z[k][q][o] for k in Z.files})
    Z = load(f); k = np.minimum(np.searchsorted(Z["source_id"], ids), len(Z["source_id"]) - 1); hit = Z["source_id"][k] == ids
    if not hit.all(): say("  not in the main table:", int((~hit).sum()))
    return {a: np.where(hit, v[k].astype(float), np.nan) for a, v in Z.items() if a != "source_id"}


def signs(g, S, rows, n):
    """n sets of random signs, one per block: (n, star, visit)"""
    b = S.pad(rows, S.blk)[1]; sg = g.integers(0, 2, (n, len(rows), b.max() + 1)) * 2. - 1; return np.take_along_axis(sg, np.broadcast_to(b[None], (n,) + b.shape), 2)


def run(jobs, n=3):
    """a list of command lines, at most n at a time; stops the chain if one fails"""
    import subprocess, time
    live = []; jobs = list(jobs)
    while jobs or live:
        while jobs and len(live) < n: live.append(subprocess.Popen([sys.executable, "-B"] + jobs.pop(0), cwd=HERE))
        for p in list(live):
            if p.poll() is not None:
                live.remove(p)
                if p.returncode: [q.terminate() for q in live]; sys.exit("a part failed: " + " ".join(p.args))
        time.sleep(.3)


if __name__ == "__main__":            # w2_lib.py run N "a.py 0 3" "a.py 1 3" ... : parts in parallel; w2_lib.py lock: only the lock
    if sys.argv[1] == "lock": say("lock open:", len(lock()), "stars")
    else: run([x.split() for x in sys.argv[3:]], int(sys.argv[2]))
