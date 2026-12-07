#!/usr/bin/env python3
"""MAS2 D1 (POST RESULT). Departures in MAS2_D1.md, committed alone before this script ran. The frozen engines are
imported read-only (mas2.py; MAS1's mas1.py and mas1_d1.py); the law's f is replaced at run time by its stable form
(D1g, the same function). Units G = a0 = 1, isolated (E0). kappa = 1/2 FITTED. Adopts nothing.
  --cutoff-mutant   the frozen cutoff rule on MAS1 E0 best; Q7 must FAIL there (exit 1); outputs mas2_d1_MUTATE.*
  --only a,b,...    blocks to run: controls, partA, mas1best, pair, ring8, pairdeep (default: all)
  env MAS2_NPROC    worker processes (default 8)"""
import sys, os, json, math, time
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mas2                                  # puts MAS1 on the path; mas2.mas1, mas2.mas1_d1
mas1, mas1_d1 = mas2.mas1, mas2.mas1_d1

def f_stable(y):
    """the law's |F|/a0 = sqrt(y^2/4 + y) - y/2, written without the subtraction (D1g)."""
    y = np.maximum(np.asarray(y, float), 1e-300)
    return 1.0 / (np.sqrt(0.25 + 1.0 / y) + 0.5)
mas1.f_law = f_stable                        # module global: mas1.f_engine and mas2's calls now use it

CUT_MUT = "--cutoff-mutant" in sys.argv
ONLY = sys.argv[sys.argv.index("--only") + 1].split(",") if "--only" in sys.argv else None
NPROC = int(os.environ.get("MAS2_NPROC", "8"))
TAG = "mas2_d1_MUTATE" if CUT_MUT else ("mas2_d1" + ("_" + "_".join(ONLY) if ONLY else ""))
S = 1e4
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

DIRS26 = np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1) if (a, b, c) != (0, 0, 0)], float)
DIRS26 /= np.linalg.norm(DIRS26, axis=1)[:, None]

def rmin_d1(pos, eps):
    if CUT_MUT:   # the frozen rule (mas2.quads): 1e-3 x the smallest member spacing
        sp = [np.min(np.linalg.norm(pos - p, axis=1)[np.linalg.norm(pos - p, axis=1) > 0]) for p in pos]
        return 1e-3 * float(min(sp))
    return 1e-5 * float(np.min(eps))        # D1a
def rmax_d1(pos):
    return 1e3 * max(2.0, float(np.ptp(pos, 0).max()))   # as frozen

SPECS = {"screen": (5, 150, 1.0), "mid": (10, 300, 1.0), "fine": (20, 2000, 1.0), "q4": (40, 8000, 1.0), "q7": (20, 2000, 0.01)}

# ---------------- worker side
_W = {}
def _init(pos, m, eps, rmin, rmax):
    os.environ["OMP_NUM_THREADS"] = "1"
    _W.clear(); _W.update(pos=np.asarray(pos, float), m=np.asarray(m, float), eps=np.asarray(eps, float),
                          rmin=rmin, rmax=rmax, q={})
def _q(key):
    if key not in _W["q"]:
        pd, nd, f = SPECS[key]; _W["q"][key] = mas2.Quad(_W["rmin"] * f, _W["rmax"], pd, nd)
    return _W["q"][key]
def _val(key, x):
    return float(np.linalg.norm(_q(key).extra(np.asarray(x, float), _W["pos"], _W["m"], _W["eps"])))
def _vec(key, x):
    return _q(key).extra(np.asarray(x, float), _W["pos"], _W["m"], _W["eps"]).tolist()
def _screen(xs):
    return [_val("screen", x) for x in xs]
def _mid(x):
    return _val("mid", x)
def _partial(args):
    """the shell sum of mas2.Quad.extra over shells lo..hi (same arithmetic), for one evaluation split over workers."""
    key, x, lo, hi = args; q = _q(key); x = np.asarray(x, float)
    pts = []; ns = []
    for lr, D in zip(q.lr[lo:hi], q.dirs[lo:hi]):
        pts.append(x[None, :] - math.exp(lr) * D); ns.append(D)
    Y = np.concatenate(pts); N = np.concatenate(ns)
    F, A = mas2.fields(Y, _W["pos"], _W["m"], _W["eps"], True); R = F - A
    Rn = np.sum(R * N, 1)
    return (R - 3 * Rn[:, None] * N).sum(0)
def _nm(args):
    x0, scale, key, maxiter, cons = args; x0 = np.asarray(x0, float)
    def obj(z):
        if cons is not None and np.min(np.linalg.norm(_W["pos"] - z, axis=1) / _W["eps"]) < cons:
            return 0.0
        return -_val(key, z)
    res = minimize(obj, x0, method="Nelder-Mead",
                   options={"xatol": 1e-3 * scale, "fatol": 1e-5, "maxiter": maxiter,
                            "initial_simplex": x0 + scale * np.vstack([np.zeros(3), np.eye(3)])})
    return float(-res.fun), res.x.tolist()

# ---------------- main side
class Row:
    def __init__(self, pos, m, eps):
        self.pos, self.m, self.eps = np.asarray(pos, float), np.asarray(m, float), np.asarray(eps, float)
        self.rmin, self.rmax = rmin_d1(self.pos, self.eps), rmax_d1(self.pos)
        self.pool = Pool(NPROC, initializer=_init, initargs=(self.pos, self.m, self.eps, self.rmin, self.rmax))
        self.qmain = {}
    def close(self):
        self.pool.close(); self.pool.join()
    def extra(self, key, x):
        """one evaluation of the quadrature 'key' at x, shells split over the workers."""
        if key not in self.qmain:
            pd, nd, f = SPECS[key]; self.qmain[key] = mas2.Quad(self.rmin * f, self.rmax, pd, nd)
        q = self.qmain[key]; x = np.asarray(x, float); n = len(q.lr)
        cuts = np.linspace(0, n, NPROC + 1).astype(int)
        parts = self.pool.map(_partial, [(key, x.tolist(), int(cuts[i]), int(cuts[i + 1])) for i in range(NPROC) if cuts[i + 1] > cuts[i]])
        integ = np.sum(parts, 0) * q.dl / q.ndir
        F0, A0 = mas2.fields(x[None, :], self.pos, self.m, self.eps, True)
        return (F0[0] - A0[0]) / 3.0 + integ + A0[0]
    def A(self, key, x):
        return float(np.linalg.norm(self.extra(key, x)))

def nn_dist(pos, j):
    d = np.linalg.norm(pos - pos[j], axis=1); d[j] = np.inf; return float(d.min())

def Fown(x, p, mj, ej):
    d = np.asarray(x) - p; r2 = d @ d; g = mj * math.sqrt(r2) / (r2 + ej * ej) ** 1.5
    return -float(f_stable(g)) / g * mj / (r2 + ej * ej) ** 1.5 * d

def peak_row(label, pos, m, eps, members, info=True):
    t0 = time.time(); R = Row(pos, m, eps); pos = R.pos; eps = R.eps
    dj = {j: nn_dist(pos, j) for j in members}
    C = np.array([pos[j] + f * dj[j] * u for j in members for f in (0.5, 1.0, 2.0) for u in DIRS26] +
                 [pos[j] + k * eps[j] * u for j in members for k in (1, 2, 5) for u in DIRS26])
    chunks = np.array_split(C, max(1, min(len(C) // 40, 50 * NPROC)))
    sc = np.concatenate(R.pool.map(_screen, [c.tolist() for c in chunks]))
    top = np.argsort(-sc)[:50]
    mid = np.array(R.pool.map(_mid, C[top].tolist()))
    order = np.argsort(-mid)[:10]
    scale = 0.2 * float(min(dj.values()))
    nm = R.pool.map(_nm, [(C[top][i].tolist(), scale, "mid", 200, None) for i in order])
    ends = [x for _, x in nm] + [C[top][order[0]].tolist()]
    mids = [a for a, _ in nm] + [float(mid[order[0]])]
    fines = [R.A("fine", x) for x in ends]
    k = int(np.argmax(fines)); A, x, Amid = fines[k], np.array(ends[k]), mids[k]
    refined = False
    if abs(A - Amid) > 0.01:
        a2, x2 = R.pool.apply(_nm, ((x.tolist(), scale, "fine", 60, None),))
        if a2 > A: A, x = a2, np.array(x2)
        refined = True
    A4 = R.A("q4", x); A7 = R.A("q7", x)
    Q4, Q7 = abs(A4 - A), abs(A7 - A)
    row = {"N": len(pos), "A": A, "at": x.tolist(), "A_mid_at_end": Amid, "fine_refined": refined, "Q4": Q4, "Q7": Q7,
           "Q4_pass": Q4 <= 0.01, "Q7_pass": Q7 <= 0.01, "rmin": R.rmin, "n_candidates": len(C)}
    jn = int(np.argmin(np.linalg.norm(pos - x, axis=1))); row["peak_member"] = jn
    row["peak_dist_over_eps"] = float(np.linalg.norm(pos[jn] - x) / eps[jn])
    if info:
        # member picture at the peak's member: C from 6 points at 1 eps
        Cs = []
        for ax in np.eye(3):
            for sg in (1, -1):
                xx = pos[jn] + sg * eps[jn] * ax; Cs.append(R.extra("fine", xx) - Fown(xx, pos[jn], R.m[jn], eps[jn]))
        Cm = np.mean(Cs, 0); row["one_plus_C"] = 1 + float(np.linalg.norm(Cm))
        row["C_spread"] = float(max(np.linalg.norm(c - Cm) for c in Cs))
        # A_out: >= 5 eps_j from every member centre
        feas = np.array([np.min(np.linalg.norm(pos - c, axis=1) / eps) >= 5.0 for c in C])
        if feas.any():
            fi = np.where(feas)[0]; topf = fi[np.argsort(-sc[fi])[:20]]
            midf = np.array(R.pool.map(_mid, C[topf].tolist())); of = np.argsort(-midf)[:5]
            nmf = R.pool.map(_nm, [(C[topf][i].tolist(), scale, "mid", 200, 5.0) for i in of])
            endsf = [xx for _, xx in nmf] + [C[topf][of[0]].tolist()]
            fo = [R.A("fine", xx) if np.min(np.linalg.norm(pos - np.array(xx), axis=1) / eps) >= 5.0 else 0.0 for xx in endsf]
            ko = int(np.argmax(fo)); row["A_out"] = fo[ko]; row["A_out_at"] = endsf[ko]
    R.close(); row["seconds"] = time.time() - t0
    P(f"  {label:26s} N {len(pos):4d}: A = {A:.4f}  Q4 {Q4:.4f} Q7 {Q7:.4f} {'PASS' if (Q4 <= 0.01 and Q7 <= 0.01) else 'FAIL'}"
      f"  | peak {row['peak_dist_over_eps']:.3g} eps from member {jn}"
      + (f"; 1+|C| {row['one_plus_C']:.4f} (spread {row['C_spread']:.3f}); A_out {row.get('A_out', float('nan')):.4f}" if info else "")
      + f"  [{row['seconds']:.0f} s]")
    return row

def hierarchy_d1(motif_pos, motif_m, lam, D, s):
    """as mas2.hierarchy, but level 1 keeps the motif's mass ratios at every depth (D1f)."""
    c = np.sum(motif_pos * motif_m[:, None], 0) / motif_m.sum(); mp = motif_pos - c
    pos = mp.copy(); m = motif_m / motif_m.sum() * s; size = 1.0
    for lev in range(2, D + 1):
        size *= lam
        pos = np.concatenate([p + size * mp for p in pos]); m = np.repeat(m / len(mp), len(mp))
    return pos, m, np.full(len(pos), 0.05 * size), size

def word_B(a1, a2, a3):
    if a2 - a1 >= 0.10 and a3 - a2 >= 0.10: return "GROWS PER LEVEL"
    if a3 - a1 <= 0.10: return "SATURATES"
    return "SLOW GROWTH"

# ---------------- controls
def controls(J):
    P("\n== Controls ==")
    # Q1, Q2: the frozen definitions, rerun with the stable f
    q = mas2.Quad(1e-4, 1e4, 20, 2000)
    x = np.array([0.3, 0.0, 0.0]); e = q.extra(x, np.zeros((1, 3)), np.array([S]), np.array([0.05]), subtract=False)
    ref = np.array(mas1.plummer_F(np.array([0.3]), np.array([0.0]), np.array([0.0]), (0, 0, 0), S, 0.05, f=mas1.f_law)).ravel()
    J["Q1"] = float(np.linalg.norm(e - ref)); P(f"Q1 lone Plummer, no subtraction: {J['Q1']:.2e} (line 1e-3) -> {'PASS' if J['Q1'] <= 1e-3 else 'FAIL'}")
    a = 0.5
    def Fk(Y):
        zs = np.where(Y[:, 2] >= 0, Y[:, 2] + a, Y[:, 2] - a); rr = np.sqrt(Y[:, 0] ** 2 + Y[:, 1] ** 2 + zs ** 2)
        g = np.stack([-S * Y[:, 0] / rr ** 3, -S * Y[:, 1] / rr ** 3, -S * zs / rr ** 3], 1)
        return np.stack(mas1.Fvec(g[:, 0], g[:, 1], g[:, 2], f=mas1.f_law), 1)
    def quadP(q, x, Ffun):
        pts = []; ns = []
        for lr, Dd in zip(q.lr, q.dirs):
            pts.append(x[None, :] - math.exp(lr) * Dd); ns.append(Dd)
        Y = np.concatenate(pts); N = np.concatenate(ns); Rr = Ffun(Y); Rn = np.sum(Rr * N, 1)
        return Ffun(x[None, :])[0] / 3 + (Rr - 3 * Rn[:, None] * N).sum(0) * q.dl / q.ndir
    J["Q2"] = max(float(np.linalg.norm(quadP(q, np.array(x), Fk) - Fk(np.array([x]))[0]))
                  for x in ([0.4, 0.0, 0.3], [0.0, 0.8, -0.5], [1.2, -0.3, 0.6]))
    P(f"Q2 Kuzmin, no subtraction: {J['Q2']:.2e} (line 1e-2) -> {'PASS' if J['Q2'] <= 1e-2 else 'FAIL'}")
    # Q6: exact constructed field with a radial-unit centre
    c0 = np.array([0.1, -0.2, 0.05])
    def Ft(Y):
        rho = Y - c0; r = np.linalg.norm(rho, axis=1); rh = rho / np.maximum(r, 1e-300)[:, None]
        w = np.exp(-(r / 0.3) ** 2); zx = np.stack([-rh[:, 1], rh[:, 0], np.zeros(len(rh))], 1)
        return w[:, None] * (-rh + zx)
    def exact(x):
        rho = x - c0; r = np.linalg.norm(rho); return -math.exp(-(r / 0.3) ** 2) * rho / r
    q6 = mas2.Quad(1e-5 * 0.05, 2e3, 20, 2000)
    U = np.random.default_rng(3).normal(size=(4, 3)); U /= np.linalg.norm(U, axis=1)[:, None]
    J["Q6"] = {}
    for d in (5e-6, 1e-4, 1e-2, 0.1, 0.5, 1e-6, 1e-7):
        err = max(float(np.linalg.norm(quadP(q6, c0 + d * u, Ft) - exact(c0 + d * u))) for u in U)
        J["Q6"][f"{d:g}"] = err
        tag = "graded" if d >= 5e-6 else "information"
        P(f"Q6 constructed field, d {d:g} ({tag}): max error {err:.2e}")
    J["Q6_max_graded"] = max(v for k, v in J["Q6"].items() if float(k) >= 5e-6)
    P(f"Q6 graded max {J['Q6_max_graded']:.2e} (line 1e-2) -> {'PASS' if J['Q6_max_graded'] <= 1e-2 else 'FAIL'}")
    # extra_par self-check (shell split over workers = mas2.Quad.extra)
    D1 = json.load(open(os.path.join(HERE, "..", "MAS1_mass_arrangement_search", "mas1_d1.json")))
    cfg = D1["E0"]["cfg"]; mpos = np.array(cfg["pos"]); mm = np.array(cfg["m"]); meps = np.array(cfg["eps"])
    R = Row(mpos, mm, meps); xt = mpos[0] + np.array([0.03, -0.02, 0.01])
    d_sc = float(np.linalg.norm(R.extra("fine", xt) - mas2.Quad(R.rmin, R.rmax, 20, 2000).extra(xt, mpos, mm, meps)))
    R.close(); J["split_check"] = d_sc; P(f"shell-split self-check: |split - serial| = {d_sc:.1e}")
    # Q3': pointwise cross-engine at FFT grid points
    A_ = json.load(open(os.path.join(HERE, "mas2_A.json")))["A"]["s1e4_N32"]
    cases = [("MAS1 E0 best, eps 0.05", mpos, mm, 0.05), ("MAS1 E0 best, eps 0.15", mpos, mm, 0.15),
             ("Part A s1e4 N32 best, eps 0.05", np.array(A_["pos"]), np.array(A_["m"]), 0.05)]
    J["Q3p"] = {}
    for lab, pos, m, e in cases:
        eps = np.full(len(pos), e)
        _, _, (X, Y, Z, ex, ey, ez) = mas1_d1.extra_field_v2([tuple(p) for p in pos], m, list(eps), None, 160, 4.0)
        x0 = pos[0]; d2 = (X - x0[0]) ** 2 + (Y - x0[1]) ** 2 + (Z - x0[2]) ** 2
        idx = np.argwhere(d2 <= 0.5 ** 2)
        sel = idx[np.random.default_rng(1).choice(len(idx), size=min(60, len(idx)), replace=False)]
        R = Row(pos, m, eps); rows = []
        for i, j, k in sel:
            xg = np.array([X[i, j, k], Y[i, j, k], Z[i, j, k]]); vf = np.array([ex[i, j, k], ey[i, j, k], ez[i, j, k]])
            vq = R.extra("fine", xg)
            rows.append((float(np.min(np.linalg.norm(pos - xg, axis=1)) / e), float(np.linalg.norm(vq - vf))))
        R.close(); rows = np.array(rows); outside = rows[:, 0] >= 2.0
        mo = float(rows[outside, 1].max()) if outside.any() else float("nan")
        mi = float(rows[~outside, 1].max()) if (~outside).any() else float("nan")
        J["Q3p"][lab] = {"outside_max": mo, "inside_max": mi, "n_out": int(outside.sum()), "n_in": int((~outside).sum())}
        P(f"Q3' {lab}: outside 2 eps ({int(outside.sum())} pts) max |quad - FFT| {mo:.4f} (line 0.03) -> "
          f"{'PASS' if mo <= 0.03 else 'FAIL'}; inside 2 eps ({int((~outside).sum())} pts) max {mi:.4f} (not graded)")
    J["Q3p_pass"] = all(v["outside_max"] <= 0.03 for v in J["Q3p"].values())
    J["controls_pass"] = J["Q1"] <= 1e-3 and J["Q2"] <= 1e-2 and J["Q6_max_graded"] <= 1e-2 and J["Q3p_pass"] and d_sc < 1e-9
    P(f"controls (Q1, Q2, Q6, Q3', split check): {'ALL PASS' if J['controls_pass'] else 'A CONTROL FAILED -> GRADER FAILED'}")

def part_A(J):
    P("\n== Part A re-read with the quadrature engine (D1h) ==")
    A_ = json.load(open(os.path.join(HERE, "mas2_A.json")))["A"]; J["A"] = {}
    for rule in ("s1e4", "slog"):
        for N in (2, 4, 8, 16, 32):
            r = A_[f"{rule}_N{N}"]; pos = np.array(r["pos"]); m = np.array(r["m"])
            row = peak_row(f"{rule} N {N} (grid {r['ladder'][2]:.4f})", pos, m, np.full(N, 0.05), list(range(N)))
            row["grid160"] = r["ladder"][2]; J["A"][f"{rule}_N{N}"] = row
        a8, a32 = J["A"][f"{rule}_N8"], J["A"][f"{rule}_N32"]
        ok = all(J["A"][f"{rule}_N{n}"]["Q4_pass"] and J["A"][f"{rule}_N{n}"]["Q7_pass"] for n in (8, 32))
        w = ("SATURATES" if a32["A"] - a8["A"] <= 0.10 else "GROWS WITH N") if ok else "NOT EVALUABLE"
        J["A"][f"word_{rule}"] = w
        P(f"  -> Part A ({rule}), quadrature: {w}  (A(32) - A(8) = {a32['A'] - a8['A']:+.4f}); frozen grid word beside")

MOTIFS = None
def motifs():
    D1 = json.load(open(os.path.join(HERE, "..", "MAS1_mass_arrangement_search", "mas1_d1.json")))
    cfg = D1["E0"]["cfg"]
    return {"mas1best": (np.array(cfg["pos"]), np.array(cfg["m"])),
            "pair": (np.array([[0, 0, -.5], [0, 0, .5]]), np.array([1.0, 1.0])),
            "ring8": (np.stack([np.cos(2 * np.pi * np.arange(8) / 8), np.sin(2 * np.pi * np.arange(8) / 8), np.zeros(8)], 1), np.ones(8))}

def members_for(name, N, D):
    if name == "ring8": return list(range(8 ** (D - 1)))      # D1e: subtree of top-level member 0 (8-fold rotation)
    if name == "pair": return list(range(2 ** (D - 1)))       # D1e: mirror z -> -z
    return list(range(N))

def part_B(J, name, depths=(1, 2, 3), key="B"):
    mp, mm = motifs()[name]; J.setdefault(key, {})
    for lam in (0.1, 0.03):
        row = {}
        for D in depths:
            if D == 1 and lam == 0.03 and f"{name}_0.1" in J[key] and "1" in J[key][f"{name}_0.1"]["rows"]:
                row["1"] = J[key][f"{name}_0.1"]["rows"]["1"]; continue
            pos, m, eps, size = hierarchy_d1(mp, mm, lam, D, S)
            row[str(D)] = peak_row(f"{name} lambda {lam} D {D}", pos, m, eps, members_for(name, len(pos), D))
        ent = {"rows": row}
        if key == "B":
            a = [row[str(d)]["A"] for d in (1, 2, 3)]
            ok = all(row[str(d)]["Q4_pass"] and row[str(d)]["Q7_pass"] for d in (1, 2, 3))
            ent["word"] = word_B(*a) if ok else "NOT EVALUABLE"
            ent["slope_per_decade"] = (a[2] - a[0]) / (2 * math.log10(1 / lam))
            P(f"  -> {name} lambda {lam}: {ent['word']}; A(1/2/3) = {a[0]:.4f} / {a[1]:.4f} / {a[2]:.4f}; "
              f"per level {a[1] - a[0]:+.4f}, {a[2] - a[1]:+.4f}; slope {ent['slope_per_decade']:+.4f} a0 per decade")
        else:
            a = [row[str(d)]["A"] for d in depths]
            P(f"  -> {name} lambda {lam} (information, beyond the frozen depth): A = " + " / ".join(f"{v:.4f}" for v in a))
        J[key][f"{name}_{lam}"] = ent

def main():
    J = {"cutoff_mutant": CUT_MUT, "nproc": NPROC}
    P(f"MAS2 D1 {'CUTOFF MUTANT ' if CUT_MUT else ''}run; blocks {ONLY or 'all'}; {NPROC} workers")
    if CUT_MUT:
        mp, mm = motifs()["mas1best"]
        D1 = json.load(open(os.path.join(HERE, "..", "MAS1_mass_arrangement_search", "mas1_d1.json")))
        row = peak_row("MAS1 E0 best (frozen cutoff)", mp, mm, np.array(D1["E0"]["cfg"]["eps"]), list(range(len(mp))), info=False)
        J["E0"] = row
        P(f"MUTANT: Q7 {row['Q7']:.4f} -> {'PASS (mutant NOT caught)' if row['Q7_pass'] else 'FAIL (caught, as required)'}")
        json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n")
        sys.exit(0 if row["Q7_pass"] else 1)
    run = lambda b: ONLY is None or b in ONLY
    def dump():
        json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n")
    if run("controls"): controls(J); dump()
    if run("partA"): part_A(J); dump()
    if run("pair") or run("mas1best") or run("ring8"):
        P("\n== Part B with the D1 engine (refined cutoff, D1 search) ==")
    for name in ("pair", "mas1best", "ring8"):
        if run(name): part_B(J, name); dump()
    if run("pairdeep"):
        P("\n== Pair hierarchy beyond the frozen depth (information) ==")
        part_B(J, "pair", depths=(4, 5), key="B_deep"); dump()
    P("D1 run complete"); dump()

if __name__ == "__main__":
    main()
