"""PKW1: the added pull of the peaked window law in the plane of the 175 SPARC galaxies.
  python3 -B sparc.py solve [--workers 4] | python3 -B sparc.py grade [--mutate]     PKW1_MUTATE=1 with solve: deep constant of e times 2/3 (parts_MUTATE)
kappa = 1/2 FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_07", "SPD1_sparc_primary_distances")); sys.path.insert(0, HERE)
import spd1 as SP, disc as D, eofu as EU
Q8 = SP.Q8; A = Q8.A; FOOT = SP.FOOT; NODES = Q8.NODES; MS = (3, 4, 0); SM = os.environ.get("PKW1_SMOOTH", "0"); SMOOTH = SM == "1"; FIX = os.environ.get("PKW1_FIX", "0") == "1"      # SM: 1 smooth gas for TWICE, 2 for all galaxies; FIX: doubled windows and nodes on unchanged matter
PARTS = os.path.join(HERE, "parts" + ("_MUTATE" if EU.MUT else {"1": "_SMOOTH", "2": "_ALLSMOOTH"}.get(SM, "_FIX" if FIX else "")))
JOBS = [(k, A.a0_kpc(FOOT[f]), f, m) for f in FOOT for m in MS for k in range(len(NODES))]


def gas_weights(q, g, dep):
    """QX8's own gas fit (components(), unedited), read back ring by ring from its mass array; returns ring edges and ring masses (both halves of the disc)."""
    comp = Q8.components(q, g, dep)
    R = q["R"]; ed = np.concatenate([[0.0], np.sqrt(R[:-1] * R[1:]), [1.1 * R[-1]]])
    if not np.any(comp["Mg"] > 0): return comp, ed, np.zeros(len(ed) - 1)
    ones = np.array([dep(lambda Rx, z, a=a, b=b: ((Rx >= a) & (Rx < b)) / (np.pi * (b * b - a * a)) / (2 * Q8.ZG * np.cosh(np.clip(z / Q8.ZG, -50, 50)) ** 2)) for a, b in zip(ed[:-1], ed[1:])]).reshape(len(ed) - 1, -1)
    M = np.linalg.lstsq(ones.T, comp["Mg"].ravel(), rcond=None)[0]; bad = float(np.max(np.abs(ones.T @ M - comp["Mg"].ravel())) / np.max(comp["Mg"])); assert bad < 1e-6, bad
    return comp, ed, np.where(np.abs(M) < 1e-9 * np.abs(M).max(), 0, M)


REFIT = ["UGC02953"]                                                      # the one ring fit that ran away (gas_check.out)
TWICE = ["NGC2841", "NGC5005", "UGC02953", "UGC05750", "UGC05999", "UGC06787", "UGC11914"]        # gas more than twice 1.33 M_HI: smooth fit as a sensitivity run


def smooth_gas(q, g, dep, comp):
    """Bounded smooth fit: ring densities between 0 and 100 Msun/pc^2, second differences penalised; the strongest penalty that keeps the gas curve within 5 per cent rms of its peak
    (if none does, the best curve). The catalogue mass is not used."""
    from scipy.optimize import lsq_linear
    R = q["R"]; ed = np.concatenate([[0.0], np.sqrt(R[:-1] * R[1:]), [1.1 * R[-1]]]); n = len(ed) - 1; lu = Q8.spla.splu(A.assemble(g, np.zeros((g.nr, g.nt)), 1.0, True).tocsc()); area = np.pi * np.diff(ed ** 2); Ms, B = [], []
    for a, b in zip(ed[:-1], ed[1:]):
        M = dep(lambda Rx, z: ((Rx >= a) & (Rx < b)) * 1e6 / (2 * Q8.ZG * np.cosh(np.clip(z / Q8.ZG, -50, 50)) ** 2)); Ms.append(M); B.append(Q8.vc2(g, lu.solve(4 * np.pi * A.G * M.ravel()).reshape(g.nr, g.nt), R))
    B = np.array(B).T; y = np.sign(q["Vgas"]) * q["Vgas"] ** 2; pk = np.abs(y).max(); D2 = np.diff(np.eye(n), 2, axis=0); best = None
    for lam in 10.0 ** np.arange(2, -6.01, -0.5):
        x = lsq_linear(np.vstack([B / pk, lam * D2]), np.concatenate([y / pk, np.zeros(n - 2)]), bounds=(0, 100.)).x; rms = float(np.sqrt(np.mean((B @ x - y) ** 2)) / pk)
        if best is None or rms < best[0]: best = (rms, lam, x)
        if rms <= 0.05: break
    rms, lam, x = best; comp = dict(comp, Mg=np.tensordot(x, np.array(Ms), axes=1), v2=dict(comp["v2"], gas=B @ x)); return comp, ed, x * area * 1e6, dict(rms=rms, lam=float(lam), ratio=float((x * area * 1e6).sum() / (1.33e9 * q["meta"]["MHI"])), maxS=float(x.max()))


def matter(q, ed, Mg):
    """QX8's baryons as disc.py parts: gas, stellar disc (U = 1), bulge (U = 1)."""
    R = q["R"]; Rd = max(q["meta"]["Rdisk"], 0.05); zd = 0.196 * Rd ** 0.633; Rl = R[-1]; SB = np.asarray(q["SBd"], float) * 1e6; pos = SB > 0; P, C = [], []
    sg = Mg / (np.pi * np.diff(ed ** 2)); P.append(D.Sep(lambda x: sg[np.clip(np.searchsorted(ed, x, side="right") - 1, 0, len(sg) - 1)], D.SechZ(Q8.ZG), ed[-1], ed)); C.append("g")
    if pos.sum() >= 2:
        lR, lS = R[pos], np.log(SB[pos]); top = max(lR[-1] + 6 * Rd, lR[-1])
        P.append(D.Sep(lambda x: np.exp(np.where(x <= lR[-1], np.interp(x, lR, lS), lS[-1] - (x - lR[-1]) / Rd)), D.ExpZ(zd), top, lR)); C.append("d")
    Vb = np.asarray(q["Vbul"], float)
    if np.any(Vb > 0):
        MM = np.concatenate([[0.0], np.maximum.accumulate(np.maximum(Vb ** 2 * R / A.G, 0.0))]); rr = np.concatenate([[0.0], R]); P.append(D.Balls(R, np.diff(MM) / (4 / 3 * np.pi * np.diff(rr ** 3)))); C.append("b")
    return P, C, zd


def solve_one(t):
    gi, ladder = t; out = os.path.join(PARTS, f"{gi:03d}.npz")
    if os.path.exists(out): return out
    global ES
    try: ES
    except NameError: ES = {m: EU.E(m) for m in MS}
    q = Q8.load_sparc()[gi]; t0 = time.time(); rec = {}; a0k = {f: A.a0_kpc(FOOT[f]) for f in FOOT}
    for f in ((1, 2) if ladder and not EU.MUT else (1,)):
        g = Q8.grid_for(q, Q8.GRID if f == 1 or FIX else Q8.LADDER); comp, ed, Mg = gas_weights(q, g, Q8.Dep(g))
        if (SM == "2" and len(q["R"]) >= 4 and np.any(comp["Mg"] > 0)) or q["name"] in (TWICE if SMOOTH else REFIT):
            sm = smooth_gas(q, g, Q8.Dep(g), comp)
            if SM != "2" or sm[3]["rms"] <= 0.10: comp, ed, Mg = sm[:3]                          # the smooth fit that misses the gas curve by more than 10 per cent (dense molecular gas) is not used in the all-galaxy run
        P, C, zd = matter(q, ed, Mg); v2 = comp["v2"]; R = q["R"]
        mix = [[{"g": 1., "d": U, "b": 1.4 * U}[c] for c in C] for U in NODES]; jobs = [(k, a, ("m", m, ES[m])) for k, a, _, m in JOBS]
        if f == 1 and not EU.MUT: mix += [[1. if c == x else 0. for c in C] for x in C]; jobs += [(len(NODES) + i, 1., ("N",)) for i in range(len(C))] + [(1, 1., ("C",))]
        add = D.pull(P, mix, jobs, R, D.Res(f), 0.15 * min(zd, Q8.ZG), 30 * max(R[-1], 5 * q["meta"]["Rdisk"]))
        T = np.zeros((len(JOBS), len(R))); neg = 0
        for j, (k, a, ft, m) in enumerate(JOBS):
            U = NODES[k]; gN = (v2["gas"] + U * v2["disk"] + 1.4 * U * v2["bul"]) / R; gx = gN + add[j]; ok = (gx > 0) & (gN > 0)
            T[j] = np.where(ok, np.log10(np.where(ok, gx, 1.) / np.where(ok, Q8.nu(gN / a) * gN, 1.)), 0.); neg += int((~ok).sum())
        n = len(JOBS); rec["T" if f == 1 else "T2"] = T; rec["add" if f == 1 else "add2"] = add[:n]
        if f == 1:
            key = {"g": "gas", "d": "disk", "b": "bul"}; rec.update(neg=neg, mass=np.array([p.mass() for p in P]), names=np.array(C), mass_half=np.array([comp[{"g": "Mg", "d": "Md", "b": "Mb"}[c]].sum() for c in C]), gNq=np.array([v2[key[c]] / R for c in C]))
            if not EU.MUT: rec.update(newton=add[n:n + len(C)], third=add[-1])
    rec["dt"] = time.time() - t0; os.makedirs(PARTS, exist_ok=True); np.savez(out + ".tmp.npz", **rec); os.replace(out + ".tmp.npz", out); return out


if __name__ == "__main__" and sys.argv[1] == "solve":
    from multiprocessing import Pool
    G = Q8.load_sparc(); sub = set(Q8.subset_idx(len(G))) | {109}; T = [(i, i in sub) for i in range(len(G))]; T.sort(key=lambda t: (-t[1], -len(G[t[0]]["R"])))
    if SMOOTH: T = [(i, False) for i, q in enumerate(G) if q["name"] in TWICE]
    if FIX: T = [t for t in T if t[1]]
    if "--only" in sys.argv: T = [(int(x), int(x) in sub) for x in sys.argv[sys.argv.index("--only") + 1].split(",")]
    t0 = time.time()
    with Pool(int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 4) as p:
        for k, _ in enumerate(p.imap_unordered(solve_one, T, chunksize=1), 1):
            if k % 10 == 0 or k == len(T): print(f"{k}/{len(T)} [{time.time() - t0:.0f} s]", flush=True)
