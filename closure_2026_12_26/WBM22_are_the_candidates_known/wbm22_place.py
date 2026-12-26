"""WBM22 step 4: match by place with tables that carry no Gaia numbers, all on this computer. argv: count | save
For the 338, for the same places moved by 1 to 5 arcmin (20 times: false matches), and for WBM20's clean stars of the same distance and brightness (5 for each).
A listed companion counts as the wide partner when its separation is within 20 per cent or 1 arcsec of the pair's own."""
from wbm22_lib import *
from astropy.coordinates import SkyCoord
import astropy.units as u
sys.path.insert(0, str(REPO / "closure_2026_12_24" / "WBM8_blind_rebuild")); import wbm8_data as D
A = np.load(D.SIDE / "stage_A.npz"); SID = A["source_id"]; O = np.argsort(SID)
z = np.load(REPO / "_external_data/wbm20/graded_stars.npz"); G = {k: z[k] for k in z.files}; c = np.load(REPO / "_external_data/wbm20/census.npz"); pr = np.load(REPO / "_external_data/wbm20/pairs_read.npz")
deg = lambda i, k: A[k][i]


def index(ids): i = O[np.searchsorted(SID[O], ids).clip(0, len(SID) - 1)]; assert (SID[i] == ids).all(); return i


def partner():
    """the wide separation (arcsec) of every star, the widest it is in"""
    a, b = np.r_[c["id1"], SID[pr["i"]]], np.r_[c["id2"], SID[pr["j"]]]; i, j = index(a), index(b); s = SkyCoord(deg(i, "ra"), deg(i, "dec"), unit="deg").separation(SkyCoord(deg(j, "ra"), deg(j, "dec"), unit="deg")).arcsec; W = {}
    for x, y, t in zip(a.tolist(), b.tolist(), s.tolist()): W.setdefault(x, []).append(t); W.setdefault(y, []).append(t)
    return W


def at2000(i):
    f = lambda k: np.nan_to_num(deg(i, k)); return deg(i, "ra") - 17.5 * f("pmra") / 3.6e6 / np.cos(np.radians(deg(i, "dec"))), deg(i, "dec") - 17.5 * f("pmdec") / 3.6e6


num = lambda s: float(s) if re.match(r"^-?\d*\.?\d+$", s or "") else np.nan


def table(n):
    """place, separation (arcsec, nan if none given) and a label of every row"""
    R = json.load(open(OUT / ("table_%s.json" % n))); hms = lambda r: ":" in r["RAJ2000"] or " " in r["RAJ2000"].strip(); R = [r for r in R if r.get("RAJ2000") and r.get("DEJ2000")]
    p = SkyCoord([r["RAJ2000"] for r in R], [r["DEJ2000"] for r in R], unit=("hourangle", "deg") if hms(R[0]) else "deg")
    sep = [num(r.get("sep2") or r.get("sep1")) if n == "wds" else num(r.get("Sep")) for r in R]; return R, p, np.array(sep)


def match(ra, dec, wide, T, r=3.0):
    """for each place: 2 a companion inside that is not the wide partner, 1 only the wide partner, 0 nothing"""
    i, j, _, _ = T[1].search_around_sky(SkyCoord(ra, dec, unit="deg"), r * u.arcsec); g = np.zeros(len(ra), int); hit = {}
    for a, b in zip(i, j):
        s = T[2][b]; w = any(abs(s - t) < max(1, .2 * t) for t in wide[a]); k = 0 if not np.isfinite(s) or s == 0 else 1 if w else 2; g[a] = max(g[a], k); hit.setdefault(int(a), []).append(int(b))
    return g, hit


if __name__ == "__main__":
    C = stars(); W = partner(); i = index(C["id"]); ra, dec = at2000(i); wide = [W.get(int(s), []) for s in C["id"]]; rng = np.random.default_rng(22)
    clean = np.flatnonzero(G["grade"] == 0); clean = clean[[int(s) in W for s in G["id"][clean]]]; pick = []
    for d, m in zip(C["d"], C["G"]):
        q = clean[(abs(np.log(G["d"][clean] / d)) < .1) & (abs(G["G"][clean] - m) < .3)]; pick += rng.choice(q, min(5, len(q)), replace=False).tolist()
    pick = np.array(pick); ic = index(G["id"][pick]); rc, dc = at2000(ic); wc = [W[int(s)] for s in G["id"][pick]]; print("stars %d | clean stars beside them %d" % (len(ra), len(pick))); S = {}
    for n in ("wds", "msc", "sb9", "soar"):
        if not (OUT / ("table_%s.json" % n)).exists(): print(n, "not there yet"); continue
        T = table(n); g, hit = match(ra, dec, wide, T); gc, _ = match(rc, dc, wc, T); f = []
        for _ in range(20): a, q = rng.uniform(1, 5, len(ra)) / 60, rng.uniform(0, 2 * np.pi, len(ra)); f.append((match(ra + a * np.cos(q) / np.cos(np.radians(dec)), np.clip(dec + a * np.sin(q), -89.9, 89.9), wide, T)[0] > 0).sum())
        listed = len(hit); print("%-5s rows %6d | of the 338: listed %d, inner companion %d, only the wide partner %d | clean stars: inner %d (%.1f %%), wide only %d | false by chance %.2f" % (n, len(T[0]), listed, (g == 2).sum(), (g == 1).sum(), (gc == 2).sum(), 100 * (gc == 2).mean(), (gc == 1).sum(), np.mean(f)))
        S[n] = [dict(id=str(C["id"][k]), code=int(g[k]), rows=[T[0][b] for b in v]) for k, v in hit.items()]
    if sys.argv[1] == "save": json.dump(S, open(OUT / "place.json", "w"), indent=1)
