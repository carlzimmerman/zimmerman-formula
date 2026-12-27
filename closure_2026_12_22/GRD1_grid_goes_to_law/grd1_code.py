#!/usr/bin/env python3
"""GRD1: is the energy of the Lean file the energy of the code? On the real grids of every graded disc solve of DRV1 A10 (rows SPARC, HUD, AGC 114905, Milky Way; both footings use the same grids).
E1 = drv1_a10_var.energy / 2 pi (the solver's own function and operators, unchanged). E2 = Grid.energy of GRD1_Statement.lean, written again from the Lean definitions (Row.d, c, next, gap, slope, mid, wl, toFace, ring,
faceR, facez, plane) and nothing else. States, wall values and cell masses are random numbers of the size of the real ones, so a wrong weight or a wrong neighbour anywhere shows.
Also: the solver's cell masses against Grid.gauss of GRD1_Statement2.lean, and the two numbers of `Fine` for each grid. Each grid is rebuilt with HLZ1's own code and must have the number of cells the graded solve recorded.
    python3 grd1_code.py sparc|hud0|hud1|hud2|rest [mutate]"""
import csv, json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); D10 = os.path.join(REPO, "closure_2026_12_10")
HLZ, DRV = os.path.join(D10, "HLZ1_helmholtz_curl_term"), os.path.join(D10, "DRV1_derivation_spine"); sys.path[:0] = [HLZ, DRV]
import hlz1_core as C, drv1_a10_var as V  # noqa: E402
PART = sys.argv[1]; MUT = sys.argv[2] if len(sys.argv) > 2 else ""


class Row:                                                   # GRD1.Row
    def __init__(s, f):
        s.f = np.asarray(f, float); s.N = len(f) - 1; s.L = s.f[-1]
        s.d = s.f[1:] - s.f[:-1]; s.c = (s.f[:-1] + s.f[1:]) / 2; s.next = np.append(s.c[1:], s.L); s.gap = s.next - s.c
        s.wl = (s.f[1:-1] - s.c[:-1]) / (s.c[1:] - s.c[:-1])
    def slope(s, u, b): return (np.concatenate([u[1:], b[None]]) - u) / s.gap[:, None]          # u i, wall value b
    def mid(s, u):
        o = np.empty_like(u); c = s.c
        o[0] = (u[1] - u[0]) / (c[1] + c[0]); o[1:-1] = (u[2:] - u[:-2]) / (c[2:] - c[:-2])[:, None]; o[-1] = (u[-1] - u[-2]) / (c[-1] - c[-2])
        return o
    def toFace(s, x):
        o = x.copy(); w = s.wl[:, None]; o[:-1] = (1 - w) * x[:-1] + w * x[1:]; return o


def lean_energy(R, z, Pf, bR, bz, M, v):                     # GRD1.Grid.energy: bR j = b (X, c j), bz i = b (c i, Z)
    ring = (R.f[1:] ** 2 - R.f[:-1] ** 2) / 2
    gz, gR = z.mid(v.T).T, R.mid(v)
    fR = Pf(R.slope(v, bR), R.toFace(gz)); fz = Pf(z.toFace(gR.T).T, z.slope(v.T, bz).T); pl = Pf(gR[:, 0], 0.0)
    half = 1.0 if MUT == "M1" else 0.5
    wR = half * R.f[1:, None] * R.gap[:, None] * z.d[None, :]
    return float(np.sum(wR * fR) + np.sum(0.5 * ring[:, None] * z.gap[None, :] * fz) + np.sum(0.5 * ring * z.c[0] * pl) + np.sum(M * v))


def gauss(R, z, rho):                                        # GRD1.Grid.gauss
    gx, gw = (-math.sqrt(3 / 5), 0.0, math.sqrt(3 / 5)), (5 / 9, 8 / 9, 5 / 9); o = 0
    for a in range(3):
        for b in range(3):
            r = (R.c + gx[a] * R.d / 2)[:, None]; t = (z.c + gx[b] * z.d / 2)[None, :]
            o = o + gw[a] * gw[b] / 4 * (rho(r, t) * r) * R.d[:, None] * z.d[None, :]
    return o


def grids():
    """(name, grid, cells recorded by the graded solve); the graded settings come from HLZ1's own source, only the solves are left out."""
    class Got(Exception): pass
    real = C.Grid
    def rec(*a, **k): raise Got(real(*a, **k))
    src = open(os.path.join(HLZ, "hlz1_run.py")).read(); head = src.split("# ===================================================================== SPARC K3")[0]
    old = 'HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))'; assert old in head
    ns = {"__name__": "hlz1_settings", "__file__": os.path.join(HLZ, "hlz1_run.py"), "sys": sys}
    av, sys.argv = sys.argv, ["hlz1_run.py"]
    lines = [l for l in head.replace(old, f"HERE = {HLZ!r}; REPO = {REPO!r}").splitlines()]
    exec(compile("\n".join(l for l in lines if "os.makedirs(" not in l), "hlz1_run.py (settings only)", "exec"), ns); sys.argv = av
    ns["ck"] = lambda key, fn: fn()
    cells = lambda key: json.load(open(os.path.join(DRV, "a10_rerun", "work", key + ".json")))["cells"]
    def got(fn):
        C.Grid = rec
        try: fn()
        except Got as e: return e.args[0]
        finally: C.Grid = real
        raise RuntimeError("no grid was made")
    VAR, wang = ns["VARIANTS"], ns["R_HI_wang"]
    if PART.startswith("hud"):
        rows = ns["hud_rows"]()
        for i, o in enumerate(rows):
            if i % 3 != int(PART[3]): continue
            for vn, (qz, rgm) in VAR.items():
                Rg = rgm * wang(o["Mg"] / 1.33) / 3; Rs = o["ah"] / 1.678
                yield f"hud {vn} {i:03d}", got(lambda: ns["galaxy_solve"]("x", o["Ms"], Rs, o["Mg"], Rg, qz, o["R"], C.A0["canonical"], o["R"])), cells(f"hud_canonical_{vn}_{i:03d}")
    elif PART == "sparc":
        names = sorted(f.replace("_rotmod.dat", "") for f in os.listdir(os.path.join(REPO, "real_research/data/sparc_data")) if f.endswith("_rotmod.dat"))
        tab = {}
        for line in open(os.path.join(REPO, "real_research/data/SPARC_Lelli2016c.mrt")):
            tok = line.split()
            if len(tok) == 19:
                try: tab[tok[0]] = [float(t) for t in tok[1:18]]
                except ValueError: pass
        for gi in range(0, 175, 15):
            nm = str(np.load(os.path.join(REPO, f"closure_2026_11_06/QX8_sparc_exact_field/parts/canonical/{gi:03d}.npz"), allow_pickle=True)["name"])
            R = np.genfromtxt(os.path.join(REPO, f"real_research/data/sparc_data/{nm}_rotmod.dat"), comments="#")[:, 0]
            Rd = max(tab[nm][9], 0.05); zd = 0.196 * Rd ** 0.633; Rl = R[-1]
            yield f"sparc {nm}", real(dR=min(Rd / 15, R[0] / 2), R_u=1.3 * Rl, dz0=min(zd, 0.15) / 6, fmax=300 * Rl, growth=1.05), cells(f"sparc_canonical_{gi:03d}")
    else:
        Vb, Rg9 = 21.4, 9.9; Mg = Vb * Vb * Rg9 / C.G - 1.4e8
        for vn, (qz, rgm) in VAR.items():
            yield f"agc {vn}", got(lambda: ns["galaxy_solve"]("x", 1.4e8, 1.79, Mg, rgm * wang(Mg / 1.33) / 3, qz, 12.0, C.A0["canonical"], 9.9)), cells(f"agc_canonical_{vn}")
        yield "milky way", real(dR=0.1, R_u=20.0, dz0=0.01, fmax=3000.0, growth=1.04, z_u=0.0), cells("mw_canonical_mcm")


def main():
    rng = np.random.default_rng(20261222); a0 = C.A0["canonical"]; c = a0 * a0 / (8 * math.pi * C.G); Pf = lambda n, t: c * V.fB(np.hypot(n, t) / a0)
    worst = wm = 0.0; q = []; n = 0; bad = 0
    for name, g, cells in grids():
        if g.N != cells: bad += 1; print("OTHER GRID than the graded solve:", name, g.N, cells)
        R, z = Row(g.Rf), Row(g.zf); sc = 2e4
        phib = {"R": rng.normal(size=g.nz) * sc, "z": rng.normal(size=g.nR) * sc}; op = V.operators(g, phib); M = rng.normal(size=(g.nR, g.nz)) * 1e5
        for v in (rng.normal(size=(g.nR, g.nz)) * sc, -sc / np.sqrt(1 + g.Rc[:, None] ** 2 + g.zc[None, :] ** 2)):
            e1 = V.energy(op, v.ravel(), (2 * math.pi * M).ravel(), a0, C.G) / (2 * math.pi); e2 = lean_energy(R, z, Pf, phib["R"], phib["z"], M, v); worst = max(worst, abs(e1 - e2) / abs(e1))
        h = float(np.median(g.Rc)); rho = lambda r, t: np.exp(-r / h - np.abs(t) / h) * (r < 1.7 * h)
        m1, m2 = g.cell_mass(rho) / (2 * math.pi), gauss(R, z, rho); wm = max(wm, float(np.max(np.abs(m1 - m2)) / np.max(np.abs(m1))))
        q.append(max(float(np.max(np.abs(np.diff(r.d)) / r.d[:-1])) for r in (R, z))); n += 1
    print(f"{PART} {MUT or 'as frozen'}: {n} grids, {bad} differ from the graded solve's; energy, worst relative difference {worst:.1e} (line 1e-12: {'PASS' if worst <= 1e-12 and not bad else 'FAIL'}); "
          f"cell masses, worst relative difference {wm:.1e}; neighbouring cells differ in width by at most {max(q):.3f}")


if __name__ == "__main__":
    main()
