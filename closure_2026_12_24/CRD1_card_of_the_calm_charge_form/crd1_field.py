#!/usr/bin/env python3
"""CRD1: the Milky Way's field in the calm-charge form, for a flat body: div[mu(g/a0) g] = -4 pi G rho_ordinary, mu(x) = x/(1+x) - eps (FROZEN_CRITERIA.md, section 1).
PSR1's grid, baryon rows and linear solver are used read-only; only mu carries eps. Writes field_FOOT_MODEL_EPS.npz into _external_data/crd1.
  python3 -B crd1_field.py run [workers]      all solves
Information only; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, time, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); OUT = os.path.join(REPO, "_external_data", "crd1"); PSR = os.path.join(REPO, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations"); os.makedirs(OUT, exist_ok=True)
def load(name, path, argv=None):
    a, sys.argv = sys.argv, argv or [path]; s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m; s.loader.exec_module(m); sys.argv = a; return m
FB = load("psr1_field", os.path.join(PSR, "psr1_field.py"))
FT = ("canonical", "alt"); ROWS = ("R_Lian_F_Lia", "R_Lian_F_Val", "R_APO_L_Lia", "R_APO_L_Val"); WT = dict(zip(("s-", "s-/2", "s1", "s+/2", "s+"), (0.8950276243093923, 0.9475138121546961, 1.0, 1.0524861878453038, 1.1049723756906078)))
def density(model):
    if model in ROWS: return FB.census_density(model)[0]
    s = WT[model]; return lambda R, z: s * FB.rho_stars_mcm(R, z) + FB.rho_gas(R, z)      # CFG553's B1 baryons: the stars weighed, the gas kept
def ball(M=5e10, b=1.5): return lambda R, z: 3 * M / (4 * np.pi * b ** 3) * (1 + (R * R + z * z) / b ** 2) ** -2.5
def solve(rho, a0, eps, f=2, tol=1e-6):
    """the field on PSR1's grid; the far boundary is the law of a ball with the same eps. Beyond the let-go radius (x below 0.08) calm charge does not rest and eps is faded out: that place is outside 100 kpc and only the far edge of the grid feels it"""
    gr = FB.Grid(f); M = gr.cell_mass(rho); FB.mu_law = (lambda x: x / (1 + x) - eps * np.minimum(1, (x / .08) ** 2)) if a0 else FB.mu_law; r = FB.solve(gr, M, a0, tol=tol) if a0 else FB.solve(gr, M)
    one = FB.solve(gr, M); A, bR, bZ = gr.matrix(np.ones_like(gr.AR), np.ones_like(gr.AZ), np.ones(gr.nz), np.ones(gr.nR)); L = (A @ (r["Phi"] - one["Phi"]).ravel()).reshape(gr.nR, gr.nz) / (4 * np.pi * FB.G)      # mass left over per cell (2 pi R dR dz, one side), last ring and cap belong to the boundary
    vol = (gr.Rc * gr.dR)[:, None] * gr.dz[None, :]; return dict(R=gr.Rc, z=gr.zc, gR=-r["dPdR"], gz=-r["dPdz"], cold=L / vol, ordinary=M / vol, vol=vol, it=r["it"], change=r["change"], Mtot=r["Mtot"])
def one(job):
    foot, model, eps = job; p = os.path.join(OUT, "field_%s_%s_%g.npz" % (foot, model.replace("/", "h"), eps)); t = time.time()
    if not os.path.exists(p):
        a0 = None if foot == "newton" else FB.A0_SI[foot] / FB.ACC; np.savez(p, **solve(ball() if model == "ball" else density(model), a0, eps))
    d = np.load(p); return "%s %s eps %g: %d steps, last change %.1e, %.0f s" % (foot, model, eps, int(d["it"]), float(d["change"]), time.time() - t)
JOBS = [(f, m, e) for f in FT for m in (*ROWS, *WT, "ball") for e in (0.003, 0.0)] + [("newton", m, 0.0) for m in (*ROWS, *WT)]
if __name__ == "__main__" and sys.argv[1] == "run":
    from multiprocessing import Pool
    with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 10) as p:
        for i, s in enumerate(p.imap_unordered(one, JOBS), 1): print("%d of %d | %s" % (i, len(JOBS), s), flush=True)
