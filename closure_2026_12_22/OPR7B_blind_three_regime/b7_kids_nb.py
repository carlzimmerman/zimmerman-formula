"""OPR7B gate G6 with the neighbours' halos. python3 -B b7_kids_nb.py <known|0.8:2|0.8:6.3|theta:mu ...>
Every catalogued galaxy within 230 Mpc in depth and near enough on the sky carries this action's own largest halo (mass factor k as the lens). The mean over a cell of the tangential shear of a point mass at distance d is exact: 4 G M/(pi (r2^2 - r1^2)) [2 ln(r2/max(r1, d)) - (1 if d lies in the cell)]. A halo is spread by moving its point: NDR random places drawn from its own mass profile (linear in mass, so the mean is right). The same sum with the lenses' positions exchanged among themselves (NSH shuffles) is taken off."""
from b7_kids import *
NDR, NSH = 3, 4; KN = np.array([0.25, 0.7, 1.5, 2.5, 4.0, 7.0, 15.0, 60.0]); rng = np.random.default_rng(7012)
ra, de, zz, mm = catalogue(); cN = chi_of(zz); xN = uv(ra, de); Mn = 10 ** mm * (1 + 10 ** (-0.69 * mm + 6.63)); lMn = np.log10(Mn)
li0 = idx; xL = uv(l["ra"], l["dec"])[li0]; selfr, selfd = l["ra"][li0], l["dec"][li0]; key = {(a, b): i for i, (a, b) in enumerate(zip(ra, de))}; me = np.array([key[(a, b)] for a, b in zip(selfr, selfd)]); cL = l["chi"][li0]; DA = cL / (1 + l["z"][li0]) * 1e3; mL = ML[li0]
rMk = lambda M, a0: np.sqrt(Go * M * Mo / a0) / Mp * 1e3
r1 = np.sqrt(Go * mL[:, None] * Mo / E[[b + 1 for b in BINS]][None]) / Mp * 1e3; r2 = np.sqrt(np.minimum(Go * mL[:, None] * Mo / E[BINS][None], R2)) / Mp * 1e3; okc = r2 > r1; r2 = np.where(okc, r2, r1 * 1.0001); RH = np.minimum(3, np.sqrt(Go * mL * Mo / 1e-15) / Mp) * 1e3
def term(perm, a0, Xf, bands=((7, 9.5), (9.5, 10.3), (10.3, 10.8), (10.8, 11.2), (11.2, 14))):
    """per lens and cell, for each k of KN: 4 G <shear mass> in m/s^2"""
    out = np.zeros((len(KN), len(perm), 10)); xs, mes = xL[perm], me[perm]; np_ = 0
    for b0, b1 in bands:
        ii = np.where((mm >= b0) & (mm < b1))[0]; T = cKDTree(xN[ii]); lt = lMn[ii].max(); ext = max(float(np.sqrt(Xf(lt + np.log10(k)) * (Xf(lt + np.log10(k)) + 1)) * rMk(k * 10 ** lt, a0)) for k in KN[KN <= 15])
        for a in range(0, len(perm), 500):
            s = slice(a, min(a + 500, len(perm))); th = (RH[s] + ext) / DA[s]; Ls = T.query_ball_point(xs[s], 2 * np.sin(th / 2)); c = np.array([len(q) for q in Ls]); 
            if c.sum() == 0: continue
            i = a + np.repeat(np.arange(len(c)), c); j = ii[np.concatenate([np.array(q, int) for q in Ls if q])]; g = (j != mes[i]) & (np.abs(cN[j] - cL[i]) < 230); i, j = i[g], j[g]; d = 2 * np.arcsin(np.minimum(np.linalg.norm(xN[j] - xs[i], axis=1) / 2, 1)) * DA[i]; np_ += len(j)
            for ik, k in enumerate(KN):
                X = Xf(lMn[j] + np.log10(k)); xt = np.sqrt(X * (X + 1)); rM = rMk(k * Mn[j], a0)
                near = d < RH[i] + xt * rM; ia, ja, da, Xa, rt, xa = i[near], j[near], d[near], X[near], rM[near], xt[near]
                for _ in range(NDR):
                    # mass inside x (in r_M): 1/2 + sqrt(1/4 + x^2), from 1 to 1 + X; the baryons sit at the middle
                    m = rng.random(len(ja)) * (1 + Xa); x = np.where(m > 1, np.sqrt(np.maximum((m - 0.5) ** 2 - 0.25, 0)), 0); ct = 2 * rng.random(len(ja)) - 1; Rp = x * np.sqrt(1 - ct * ct) * rt; ph = 2 * np.pi * rng.random(len(ja)); dd_ = np.sqrt((da + Rp * np.cos(ph)) ** 2 + (Rp * np.sin(ph)) ** 2)[:, None]
                    A_, B_ = r1[ia], r2[ia]; Kc = np.where(dd_ < A_, 2 * np.log(B_ / A_), np.where(dd_ < B_, 2 * np.log(B_ / np.maximum(dd_, 1e-9)) - 1, 0)); v = np.where(okc[ia], 4 * Go * (1 + Xa)[:, None] * (k * Mn[ja] * Mo)[:, None] / np.pi * Kc / ((B_ ** 2 - A_ ** 2) * (Mp / 1e3) ** 2), 0) / NDR
                    for c_ in range(10): out[ik, :, c_] += np.bincount(ia, v[:, c_], len(perm))
    return out, np_
def net(a0, Xf):
    n = np.arange(len(li0)); re, npair = term(n, a0, Xf); sh = 0
    for _ in range(NSH): sh = sh + term(rng.permutation(len(n)), a0, Xf)[0] / NSH
    return re - sh, npair
def extra_of(t):
    """patch sums at every k of the fit's grid, linear in ln k of the term per unit k"""
    pa = patch[li0]; W = p["WW"][li0][:, BINS]; ex = {}
    for nm, sel in (("all", np.ones(len(li0), bool)), ("late", typ == 0), ("early", typ == 1)):
        s = np.array([[np.bincount(pa[sel], (W * t[ik])[sel, c], NP_) / KN[ik] for c in range(10)] for ik in range(len(KN))]).transpose(0, 2, 1); q = np.empty((len(KK),) + s.shape[1:])
        for i, k in enumerate(KK): f = np.interp(np.log(k), np.log(KN), np.arange(len(KN))); a = min(int(f), len(KN) - 2); q[i] = k * ((1 - f + a) * s[a] + (f - a) * s[a + 1])
        ex[nm] = q
    return ex
if __name__ == "__main__":
    O = []; P_ = lambda s: (O.append(s), print(s, flush=True)); md = sys.argv[1]; RES = {}; bad = False
    if md == "known":
        for f, X, ref in (("canonical", 59.4861, (-1.141, -1.459, -0.651)), ("alt", 59.5029, (-0.232, -1.231, 0.214))):
            Xf = lambda q: np.full(np.shape(q), X); t, n = net(A0[f], Xf); r = grade(A0[f], Xf, extra_of(t)); v = (r["all"]["z"], r["late"]["z"], r["early"]["z"]); w = max(abs(a - b) for a, b in zip(v, ref)); bad |= w > 0.3; P_(f"{f} share {X} with neighbours ({n:,} pairs): {line(r)}; MK1's {ref}; largest difference {w:.3f} errors (line 0.3)")
        P_("KNOWN ANSWER " + ("FAIL" if bad else "PASS"))
    else:
        for tm in sys.argv[1:]:
            th, mu = (float(v) for v in tm.split(":"))
            for f in A0: Xf, lm, X, mk = Xof(A0[f], mu, th); t, n = net(A0[f], Xf); r = grade(A0[f], Xf, extra_of(t)); RES[f"{f}|{th:g}|{mu:g}"] = r; P_(f"theta {th:g} {f} mu_L {mu:g} with neighbours ({n:,} pairs): {line(r)}")
        fn = HERE + "/b7_kids_nb.json"; OLD = json.load(open(fn)) if os.path.exists(fn) else {}; OLD.update(RES); json.dump(OLD, open(fn, "w"), indent=0)
    open(HERE + f"/b7_kids_nb_{'known' if md == 'known' else '_'.join(sys.argv[1:]).replace(':', '-')}.out", "w").write("\n".join(O) + "\n")
