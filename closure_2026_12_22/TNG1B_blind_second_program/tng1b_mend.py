"""TNG1B, second part: TNG300 read with the centre's own motion, after amendments A1 and A2 of TNG1.
The centre's velocity is the way its core goes between two neighbouring outputs; each satellite is read at both outputs, half weight each.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from tng1b_core import *
import tng1b_core as T0
from scipy.spatial import cKDTree
Hh, OM, BOX = .6774, .3089, 205000.; AS = {84: 1 / 1.1973, 85: 1 / 1.1804, 78: 1 / 1.2977, 79: 1 / 1.2733, 99: 1.}; U1 = 1e10 / Hh; WT = .5


def load(n):
    z = np.load(f"{EXT}/tng1/TNG300-1_{n}.npy", allow_pickle=False); z = z[z["Subhalo_Flag"]]; c3 = lambda k: np.stack([z[f"Subhalo_{k}_" + x] for x in "xyz"], 1).astype(float)
    return dict(id=z["Subhalo_id"].astype("i8"), first=z["Group_FirstSub"].astype("i8"), ms=z["Subhalo_MassInRadType_stars"].astype(float) * U1, mt=z["Subhalo_MassType_stars"].astype(float) * U1, md=z["Subhalo_MassType_dm"].astype(float) * U1, pos=c3("Pos") % BOX, vel=c3("Vel"),
                M2=z["Group_M_Crit200"].astype(float) * U1, M5=z["Group_M_Crit500"].astype(float) * U1, R2=z["Group_R_Crit200"].astype(float) / Hh * AS[n], R5=z["Group_R_Crit500"].astype(float) / Hh * AS[n])


def way_time(a1, a2):
    """integral of dt/a from a1 to a2, in kpc per km/s: a galaxy with peculiar speed v goes v times this in comoving kpc"""
    a = np.linspace(a1, a2, 2001); f = 1 / (a * a * np.array([hub(Hh, OM, x) for x in a])); return float(((f[1:] + f[:-1]) / 2).sum() * (a[1] - a[0]))


def wrap(D): return D - BOX * np.round(D / BOX)


def again(A, B, T):
    """row in B of each galaxy of A (-1: not found)"""
    want = (A["pos"] + A["vel"] * T * Hh) % BOX; d, j = cKDTree(B["pos"], boxsize=BOX).query(want, k=8, distance_upper_bound=150 * Hh); ok = np.isfinite(d); jj = np.where(ok, j, 0); ok &= np.abs(np.log10(B["ms"][jj]) - np.log10(A["ms"])[:, None]) <= .3
    k = ok.argmax(1); return np.where(ok.any(1), jj[np.arange(len(k)), k], -1)


def pair(n1, n2, centre="way", sat="listed", total=False, one=False, nojump=False):
    """the table of satellites as tng1b_core wants it, two rows per satellite (WT each). centre: way | listed; sat: listed | way; one: first output only, both rows"""
    A, B = load(n1), load(n2); a1, a2 = AS[n1], AS[n2]; T = way_time(a1, a2); U = um(); al = U["ranked"]; vol = (BOX / 1e3 / Hh) ** 3; n = len(A["ms"]); star = A["mt"] if total else A["ms"]
    o = np.argsort(-star, kind="stable"); lm = np.empty(n); lm[o] = np.interp(np.arange(1, n + 1) * UVOL / vol, np.arange(1, len(al) + 1), al, right=0.)
    o = np.argsort(A["id"]); k = np.minimum(np.searchsorted(A["id"][o], A["first"]), n - 1); cenof = np.where(A["id"][o][k] == A["first"], o[k], -1); cen = cenof == np.arange(n); j = again(A, B, T)
    way = np.where(j[:, None] >= 0, wrap(B["pos"][j] - A["pos"]) / Hh / T, 0.)
    big = np.flatnonzero(cen & (lm >= 10.6)); lost_c = float(np.mean(j[big] < 0)); v200 = np.sqrt(G * A["M2"] / A["R2"]); slosh = (way - .5 * (A["vel"] + B["vel"][j])) / v200[:, None]
    s = np.flatnonzero((cenof >= 0) & ~cen & (lm >= 9.95)); s = s[(lm[cenof[s]] >= 10.6) & (A["M2"][cenof[s]] > 0)]; s = s[j[cenof[s]] >= 0]; h_ = cenof[s]
    if nojump: g = (slosh[h_] ** 2).sum(1) < 1; s, h_ = s[g], h_[g]
    m2, r2, ma, ra = A["M2"][h_], A["R2"][h_], A["M5"][h_], A["R5"][h_]; e, sh = inner_share(); st = np.minimum(star[h_], .5 * m2 * np.interp(np.log10(m2), e, sh)); c = bisect(lambda x: mu(x * ra / r2) / mu(x), np.clip((ma - st) / (m2 - st), 1e-3, .9999), .3, 80.)
    cc = np.flatnonzero(cen & (lm >= 9.95)); lmd = np.log10(np.maximum(A["md"], 1e6)); mid, med = [], []
    for x in np.arange(9.95, 11.76, .1):
        q = (lm[cc] >= x) & (lm[cc] < x + .1)
        if q.sum() > 4: mid.append(x + .05); med.append(np.median(lmd[cc][q]))
    found = j[s] >= 0; R = []
    def read(X, i, ic, a, jj):
        D = wrap(X["pos"][i] - X["pos"][ic]) / Hh * a; vc = way[h_] if centre == "way" else X["vel"][ic]; vs = np.where(found[:, None], way[s], X["vel"][i]) if sat == "way" else X["vel"][i]; v = vs - vc + hub(Hh, OM, a) * D; return D, v, X["pos"][i] / BOX
    r1 = read(A, s, h_, a1, None); r2_ = r1 if one else tuple(np.where(found[:, None], x, y) for x, y in zip(read(B, j[s], j[h_], a2, None), r1)); out = {}
    for D, v, P in (r1, r2_):
        r = np.sqrt((D * D).sum(1)); v2 = (v * v).sum(1) / 3; Vc2 = G * (st + (m2 - st) * mu(c * r / r2) / mu(c)) / r
        for key, x in dict(P=P % 1., d=r, x=r / r2, u2=v2 / Vc2, vv=v2 / (G * m2 / r2), ls=lm[s], lh=lm[h_], lM=np.log10(m2), host=h_, dark=lmd[s] - np.interp(lm[s], mid, med), w=v / np.sqrt(G * m2 / r2)[:, None]).items(): out.setdefault(key, []).append(x)
    S = {key: np.concatenate(x) for key, x in out.items()}; S.update(ncen=int((j[big] >= 0).sum()), vol=vol, lost_c=lost_c, lost_s=float(np.mean(~found)), slosh=slosh[big][j[big] >= 0], lMc=np.log10(np.maximum(A["M2"][big][j[big] >= 0], 1.)), T=T)
    q = np.flatnonzero(found & (r1[0] ** 2).sum(1).__gt__((.35 * r2) ** 2) & ((r1[0] ** 2).sum(1) < r2 ** 2)); S["g"] = np.sqrt((way[s[q]] ** 2).sum(1)) / np.sqrt(((.5 * (A["vel"][s[q]] + B["vel"][j[s[q]]])) ** 2).sum(1)); return S


# two half readings count as one satellite: the count error of a bin and the numbers per centre use half of the rows
def gas_side2(T, c, key="u2", add=None):
    k = cls(T, c); b, rm = bins(T, k), rooms(T["P"][k]); n, u = cube(b, rm, np.full(k.sum(), WT)), cube(b, rm, WT * T[key][k]); N, S, Nj, Sj = n.sum(1), u.sum(1), lno(n), lno(u); N0 = N
    if add is not None:
        m, q = add; N, S = N + m, S + m * q; Nj, Sj = Nj + (m * 26 / 27)[:, None], Sj + (m * q * 26 / 27)[:, None]
    y, J = .5 * np.log(S / N), .5 * np.log(Sj / Nj); return y, J, np.maximum(jk(J), 1 / np.sqrt(6 * N0)), N0


def missing2(S, U, c, q="main"):
    k = cls(U, c); w = np.where(U["lost"][k], qnum(q, U["d"][k]), 1.); want = np.bincount(bins(U, k), w, NB) / float(U["ncen"]) * S["ncen"]; n = WT * np.bincount(bins(S, cls(S, c)), minlength=NB); return n / want, np.maximum(want - n, 0.)


T0.gas_side = gas_side2                                # solve() of tng1b_core reads the mended tables with this
