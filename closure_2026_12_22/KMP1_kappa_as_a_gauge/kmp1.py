#!/usr/bin/env python3
"""KMP1: kappa read as a gauge, place by place. Rules: FROZEN_CRITERIA.md; open choices: DEPARTURES.md
  python3 -B kmp1.py check       controls of section 7, shuffled and made-up misses only
  python3 -B kmp1.py run         the real count (refuses unless the rules are committed)
  python3 -B kmp1.py variants    v1 to v6
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; not theory closed. Footings never pooled."""
import sys, os, json, math, subprocess, warnings
sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "GSH1_gas_share_of_equal_discs"))
import gsh1 as A, numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
warnings.filterwarnings("ignore", message=".*encountered in matmul")   # Accelerate's false alarms; results are checked finite
P, B2, X, J, L10 = A.P, A.B2, A.X, A.J, np.log10
A0 = P.A0
EDGE = [(0.5, 2), (2, 5), (5, 10), (10, 20), (20, 40)]
NSH = 1000
M2 = os.path.join(A.B.REPO, "real_research", "data", "2mrs_catalog.csv")
GAL = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]])


def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1)


def discs(src="fashi", snr=15, lo=45, dmin=15):
    """GSH1's discs with place, tilt and distance beside mass and speed"""
    if src == "fashi":
        T = dict(np.load(A.B.OUT))
        i = B2.tilt(T["sba"])
        k = (~T["seen"] & np.isfinite(T["msS"]) & ~np.isin(T["n"], J["used"]) & (T["D"] > dmin) & (T["mhi"] > 7) & (T["snr"] >= snr)
             & (T["eW"] < .1 * T["W"]) & (i >= lo) & (i <= 80) & (T["ebv"] < .15) & (T["comp"] == 0) & np.isfinite(T["mhi"]))
        mb = L10(10 ** T["msS"] + 10 ** (T["mhi"] + A.HE))
        k &= (mb >= 9) & (mb < 11.5)
        t = A.sample(snr=snr, lo=lo, dmin=dmin)
        assert len(t["ms"]) == k.sum() and np.allclose(t["ms"], T["msS"][k])
    else:
        T = X.T0
        i, i2 = B2.tilt(T["ba"]), B2.tilt(T["sba"])
        used = set(json.load(open(os.path.join(HERE, "..", "DSC2_line_width_ladder", "used_in_width.json"))))
        k = ((T["code"] == 1) & (T["snr"] * np.sqrt(T["W"] / 200) >= 12) & (T["D"] > 15) & (i >= 45) & (i <= 80) & (abs(i - i2) < 8)
             & (T["eW"] < .2 * T["W"]) & np.isfinite(T["msS"]) & (T["mhi"] > 7) & np.array([n not in used for n in T["n"]]))
        mb = L10(10 ** T["msS"] + 10 ** (T["mhi"] + math.log10(1.33)))
        k &= (mb >= 9) & (mb < 11.5)
        t = A.sample(alfalfa=True)
        assert len(t["ms"]) == k.sum() and np.allclose(t["ms"], T["msS"][k])
    t.update(inc=i[k], D=T["D"][k], ra=T["ra"][k], dec=T["dec"][k])
    t["n"] = unit(t["ra"], t["dec"])
    t["pos"] = t["n"] * t["D"][:, None]
    t["north"] = t["dec"] > 32.375
    return t


def base(t, camera=True, decl=False):
    """what is taken out first"""
    j = np.floor((t["mb"] - 9) / .25).astype(int)
    c = []
    for q in np.unique(j):
        s = (j == q).astype(float)
        c += [s] + ([s * (t["mb"] - 9.125 - .25 * q) * 8] if s.sum() > 60 else [])
    z = lambda a: (a - a.mean()) / a.std()
    x, i, d = z(t["x"]), z(t["inc"]), z(L10(t["D"]))
    c += [x, x * x, i, i * i, d, d ** 2, d ** 3]
    if camera and 0 < t["north"].mean() < 1:
        c.append(t["north"].astype(float))
    if decl:
        c += [z(t["dec"]), z(t["dec"]) ** 2]
    return np.stack(c, 1), j


class Map:
    """readings of one sample on one footing"""
    def __init__(s, t, ft, cut=3.0, camera=True, decl=False):
        s.t, a0 = t, A0[ft]
        f = A.fore(t, "law", a0)
        s.S = (A.fore(t, "law", a0 * 10 ** .1) - A.fore(t, "law", a0 * 10 ** -.1)) / .2
        s.SD = (A.fore(t, "law", a0, D_=.02) - A.fore(t, "law", a0, D_=-.02)) / .04
        y = t["v"] - f
        s.N, j = base(t, camera, decl)
        w = np.ones(len(y))
        for _ in range(30):
            p = np.linalg.lstsq(s.N * w[:, None] ** .5, y * w ** .5, rcond=None)[0]
            r = y - s.N @ p
            sc = 1.4826 * np.median(abs(r))
            w = np.minimum(1, 1.5 * sc / np.maximum(abs(r), 1e-9))
        sd = np.array([1.4826 * np.median(abs(r[j == q])) if (j == q).sum() > 60 else sc for q in range(j.max() + 1)])
        s.sd = sd[j]
        s.u = np.clip(r / s.sd, -cut, cut)
        assert np.isfinite(s.u).all()
        e = np.quantile(t["D"], np.linspace(0, 1, 11)[1:-1])
        s.cell = np.digitize(t["D"], e) * 2 + (t["north"] if camera else 0)
        for c in np.unique(s.cell):           # addendum A1: the misses are lopsided, their mean is taken out
            k = s.cell == c
            s.u[k] -= s.u[k].mean()
        s.a = s.S / s.sd                      # what one unit of reading does to u
        s.order = np.argsort(s.cell, kind="stable")

    def shuffles(s, rng, n):
        """misses in units of their own spread, dealt again among discs of like distance and same camera"""
        o = np.empty((len(s.u), n))
        for c in np.unique(s.cell):
            k = np.flatnonzero(s.cell == c)
            for q in range(n):
                o[k, q] = s.u[rng.permutation(k)]
        return o


def pairs(t, r=None):
    q = cKDTree(t["pos"]).query_pairs(40, output_type="ndarray")
    d = np.linalg.norm(t["pos"][q[:, 0]] - t["pos"][q[:, 1]], axis=1)
    n = len(t["pos"])
    return [csr_matrix((np.ones(k.sum(), np.float32), (q[k, 0], q[k, 1])), (n, n)) for a, b in EDGE for k in [(d > a) & (d <= b)]]


def count(m, G, U, pick=(1, 2, 3)):
    """C in each step of separation and 2 to 20 Mpc together, for the columns of U"""
    U = U.reshape(len(m.u), -1)
    q, z = m.a[:, None] * U, m.a ** 2
    top = np.array([np.einsum("ij,ij->j", q, g @ q) for g in G])
    low = np.array([z @ (g @ z) for g in G])
    return np.vstack([top / low[:, None], top[list(pick)].sum(0) / low[list(pick)].sum()])


def tilt(m, U, flow=False):
    Z = m.a[:, None] * m.t["n"]
    if flow:
        Z = np.hstack([Z, (m.SD / m.sd / m.t["D"] * 100)[:, None] * m.t["n"]])
    N = m.N / m.sd[:, None]
    Z = Z - N @ np.linalg.lstsq(N, Z, rcond=None)[0]
    return np.linalg.solve(Z.T @ Z, Z.T @ U.reshape(len(m.u), -1))


def crowd(t):
    """2MRS galaxies brighter than M_K = -24 within 8 Mpc, over the mean at like distance"""
    a = np.genfromtxt(M2, delimiter=",", names=True)
    l, b = math.radians(264.02), math.radians(48.25)
    c = 369.8 * GAL.T @ np.array([math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])
    n = unit(a["RAJ2000"], a["DEJ2000"])
    D = (a["cz"] + n @ c) / 70
    k = (D > 5) & (D < 140)
    k[k] &= a["Ktmag"][k] - 5 * L10(D[k] * 1e5) < -24
    T = cKDTree(n[k] * D[k][:, None])
    N = np.array([len(q) for q in T.query_ball_point(t["pos"], 8)], float)
    use = (t["D"] > 20) & (t["D"] < 120)
    mean = np.polyval(np.polyfit(t["D"][use], N[use], 2), t["D"])
    return N, N / np.maximum(mean, .1), use, int(k.sum())


def link(m, U, x, use):
    Z = (m.a * x)[use]
    N = np.hstack([m.N, m.S[:, None]])[use] / m.sd[use][:, None]
    N = N[:, abs(N).sum(0) > 0]
    Z = Z - N @ np.linalg.lstsq(N, Z, rcond=None)[0]
    return Z @ U.reshape(len(m.u), -1)[use] / (Z @ Z)


def q1(m, G, rng, n=NSH, sh=None):
    sh = m.shuffles(rng, n) if sh is None else sh
    R, S = count(m, G, m.u)[:, 0], count(m, G, sh)
    er = S.std(1)
    return dict(C=R, mean=S.mean(1), err=er, z=(R - S.mean(1)) / er, lim=np.sqrt(np.maximum(R - S.mean(1), 0) + 1.645 * er))


def q2(m, rng, sh, flow=False):
    d, S = tilt(m, m.u, flow)[:, 0], tilt(m, sh, flow)
    S = S - S.mean(1)[:, None]
    ch = lambda v, C: np.einsum("ij,ij->j", v, np.linalg.solve(C, v))
    C = np.cov(S[:3])
    c, cs = float(ch(d[:3, None], C)[0]), ch(S[:3], C)
    # planted tilts of random direction: the size that beats the seen one in 95 of 100
    g = rng.normal(size=(3, 4000))
    g /= np.linalg.norm(g, axis=0)
    no = S[:3][:, rng.integers(0, S.shape[1], 4000)]
    seen = np.linalg.norm(d[:3])
    lim = next((a for a in np.arange(0, .5, .001) if np.mean(np.linalg.norm(a * g + no, axis=0) > seen) >= .95), np.nan)
    v = GAL @ (d[:3] / seen)
    o = dict(d=d, size=seen, chi2=c, p=float(np.mean(cs >= c)), err=np.sqrt(np.diag(C)), lim=lim, l=float(np.degrees(np.arctan2(v[1], v[0])) % 360), b=float(np.degrees(np.arcsin(v[2]))))
    if flow:
        C6 = np.cov(S)
        o["flow"] = d[3:]
        o["flow_err"] = np.sqrt(np.diag(C6)[3:])
        o["flow_p"] = float(np.mean(ch(S[3:], C6[3:, 3:]) >= ch(d[3:, None], C6[3:, 3:])[0]))
    return o


pct = lambda a: 100 * (10 ** a - 1)


def show(say, r, c, q, tag):
    say(f"  [{tag}] Q1 neighbours, C x 1e4 (err) z: " + "; ".join(f"{a}-{b} Mpc {1e4 * r['C'][i]:+.1f} ({1e4 * r['err'][i]:.1f}) {r['z'][i]:+.1f}" for i, (a, b) in enumerate(EDGE)))
    say(f"  [{tag}]    2 to 20 Mpc: C {1e4 * r['C'][-1]:+.2f}e-4 +- {1e4 * r['err'][-1]:.2f}e-4, z {r['z'][-1]:+.2f}; rms of the reading below {r['lim'][-1]:.3f} dex = {pct(r['lim'][-1]):.1f} per cent in kappa, {pct(2 * r['lim'][-1]):.1f} per cent in dark energy by R1")
    say(f"  [{tag}] Q2 tilt {c['size']:.4f} dex ({pct(c['size']):.1f} per cent) toward l {c['l']:.0f} b {c['b']:.0f}; errors {c['err'].round(4).tolist()}; chi2 {c['chi2']:.1f} for 3, p {c['p']:.3f}; 95 per cent limit {c['lim']:.3f} dex = {pct(c['lim']):.1f} per cent")
    if q:
        say(f"  [{tag}] Q3 crowding, {q['n']} discs: slope {q['q']:+.3f} +- {q['err']:.3f}, z {q['z']:+.2f}; (information: on log of number + 1/2 over mean {q['q2']:+.3f} +- {q['err2']:.3f})")


def lane(t, ft, rng, say, tag, G=None, cr=None, **kw):
    m = Map(t, ft, **kw)
    G = pairs(t) if G is None else G
    sh = m.shuffles(rng, NSH)
    r, c = q1(m, G, rng, sh=sh), q2(m, rng, sh)
    N, x, use, nn = crowd(t) if cr is None else cr
    q = dict(n=int(use.sum()))
    for a, y in (("q", L10(1 + x)), ("q2", L10(x + .5 / max(N[use].mean(), .1)))):
        v, s = link(m, m.u, y, use)[0], link(m, sh, y, use)
        q[a], q["err" + a[1:]] = float(v), float(s.std())
        q["z" + a[1:]] = float((v - s.mean()) / s.std())
    show(say, r, c, q, tag)
    fire = dict(Q1=bool(r["z"][-1] >= 3), Q2=bool(c["p"] < .003), Q3=bool(abs(q["z"]) >= 3))
    return m, G, sh, dict(q1=r, q2=c, q3=q, fire=fire)


class Out:
    def __init__(s): s.L = []
    def __call__(s, *a):
        l = " ".join(map(str, a)); s.L.append(l); print(l, flush=True)
    def save(s, R, name):
        d = lambda v: v.tolist() if hasattr(v, "tolist") else str(v)
        json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=d)
        open(os.path.join(HERE, name + ".out"), "w").write("\n".join(s.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")


def ok():
    q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip()
    return bool(q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md")) and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md")


def waves(rng, pos, rms=.05):
    """a smooth made-up field: 60 plane waves of 40 to 80 Mpc"""
    k = rng.normal(size=(60, 3))
    k *= (2 * np.pi / rng.uniform(40, 80, 60) / np.linalg.norm(k, axis=1))[:, None]
    f = np.cos(pos @ k.T + rng.uniform(0, 2 * np.pi, 60)).sum(1)
    return rms * f / f.std()


if __name__ == "__main__":
    c, say, R = sys.argv[1], Out(), {}
    if not ok():
        sys.exit("the rules are not committed: nothing is run")
    t = discs()
    if c == "check":
        m, rng = Map(t, "canonical"), np.random.default_rng(5101)
        G, sh = pairs(t), m.shuffles(rng, 460)
        S, no = count(m, G, sh[:, :400])[-1], sh[:, 400:]
        z0 = (count(m, G, no[:, :40])[-1] - S.mean()) / S.std()
        say(f"{len(m.u)} discs; S middle {np.median(m.S):.3f}, spread of one disc {np.median(m.sd):.3f} dex in speed = {np.median(m.sd / m.S):.2f} dex in the reading; shuffled misses only below")
        say(f"  1. shuffled: z over 40 trials mean {z0.mean():+.2f}, spread {z0.std():.2f}, largest {abs(z0).max():.2f}")
        d0 = tilt(m, sh[:, :400]); C = np.cov(d0)
        ch = lambda v: np.einsum("ij,ij->j", v, np.linalg.solve(C, v))
        th = np.quantile(ch(d0 - d0.mean(1)[:, None]), .997)
        for amp in (.04, .05, .06, .07, .08):
            w = np.stack([waves(rng, t["pos"], amp) for _ in range(60)], 1)
            z = (count(m, G, m.a[:, None] * w + no)[-1] - S.mean()) / S.std()
            g = rng.normal(size=(3, 60)); g /= np.linalg.norm(g, axis=0)
            y = ch(tilt(m, m.a[:, None] * (amp * t["n"] @ g) + no))
            R[f"{amp}"] = dict(field=int((z >= 3).sum()), tilt=int((y > th).sum()), z=float(np.median(z)))
            say(f"  2. MUTATE planted {amp:.2f} dex: field found in {(z >= 3).sum()} of 60 (z middle {np.median(z):+.1f}); tilt found in {(y > th).sum()} of 60")
        say.save(R, "kmp1_check")
    elif c == "run":
        ta = discs("alfalfa")
        say(f"FASHI {len(t['v'])} discs; ALFALFA {len(ta['v'])} discs")
        G, cr, Ga, cra = pairs(t), crowd(t), pairs(ta), crowd(ta)
        say(f"pairs {[int(g.nnz) for g in G]} and {[int(g.nnz) for g in Ga]}; 2MRS galaxies brighter than -24: {cr[3]}; middle number within 8 Mpc {np.median(cr[0][cr[2]]):.0f}")
        for ft in A0:
            m, _, sh, R[ft] = lane(t, ft, np.random.default_rng(5102), say, ft + ", FASHI", G, cr)
            ma, _, sha, R[ft + "|alfalfa"] = lane(ta, ft, np.random.default_rng(5103), say, ft + ", ALFALFA", Ga, cra)
            # section 5
            q = cKDTree(t["pos"]).sparse_distance_matrix(cKDTree(ta["pos"]), 20, output_type="coo_matrix")
            k = q.data > 2
            g = csr_matrix((np.ones(k.sum()), (q.row[k], q.col[k])), q.shape)
            low = m.a ** 2 @ (g @ ma.a ** 2)
            xx = lambda U, V: np.einsum("ij,ij->j", m.a[:, None] * U, g @ (ma.a[:, None] * V)) / low
            v, s = xx(m.u[:, None], ma.u[:, None])[0], xx(sh, sha)
            R[ft]["cross"] = dict(C=v, err=s.std(), z=(v - s.mean()) / s.std(), n=int(k.sum()))
            say(f"  [{ft}] FASHI against ALFALFA, {int(k.sum())} pairs 2 to 20 Mpc: C {1e4 * v:+.2f}e-4 +- {1e4 * s.std():.2f}e-4, z {R[ft]['cross']['z']:+.2f}")
            h = t["D"] < np.median(t["D"]); R[ft]["halves"] = []
            for lab, k in (("near", h), ("far", ~h)):
                w = np.where(k, 1.0, 0.0); a = m.a.copy(); m.a = a * w
                r = q1(m, G, None, sh=sh); m.a = a; R[ft]["halves"].append(r)
                say(f"  [{ft}] {lab} half (middle {np.median(t['D'][k]):.0f} Mpc): C {1e4 * r['C'][-1]:+.2f}e-4 +- {1e4 * r['err'][-1]:.2f}e-4, z {r['z'][-1]:+.2f}")
            f = q2(m, np.random.default_rng(5104), sh, True); R[ft]["with_flow"] = f
            say(f"  [{ft}] tilt with streams beside it: {f['size']:.4f} dex, p {f['p']:.3f}; stream term {(f['flow'] * 100 * 70 * A.D.P.LN).round(0).tolist()} +- {(f['flow_err'] * 100 * 70 * A.D.P.LN).round(0).tolist()} km/s, p {f['flow_p']:.3f}")
            say(f"  [{ft}] FIRES: {R[ft]['fire']}")
        say.save(R, "kmp1")
    elif c == "variants":
        V = {1: ("no camera step", {}, dict(camera=False)), 2: ("dec and its square out too", {}, dict(decl=True)), 3: ("beyond 60 Mpc", dict(dmin=60), {}), 4: ("signal to noise 30", dict(snr=30), {}), 5: ("tilt 60 to 80", dict(lo=60), {}), 6: ("cut at 2.5 spreads", {}, dict(cut=2.5))}
        for j, (lab, a, b) in V.items():
            u = discs(**a) if a else t; G, cr = pairs(u), crowd(u)
            say(f"v{j} {lab}: {len(u['v'])} discs")
            for ft in A0:
                R[f"v{j}|{ft}"] = lane(u, ft, np.random.default_rng(5110 + j), say, f"v{j} {ft}", G, cr, **b)[3]
                say(f"  FIRES: {R[f'v{j}|{ft}']['fire']}")
        say.save(R, "kmp1_variants")
