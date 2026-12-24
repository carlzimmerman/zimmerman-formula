#!/usr/bin/env python3
"""MWF1: fields of Milky Ways with other star discs, columns, bulges and gas, for the table the fit reads (FROZEN_CRITERIA.md).
  python3 -B mwf1_field.py run [workers]     writes _external_data/mwf1/tab_FOOT.npz (ratios of the exact field to the plain law) and newton.npz
Information only; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import importlib.util, itertools, json, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); OUT = os.path.join(REPO, "_external_data", "mwf1"); os.makedirs(OUT, exist_ok=True)
def load(name, path): s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m; s.loader.exec_module(m); return m
R3 = load("rkz3_field", os.path.join(REPO, "closure_2026_12_07/RKZ3_vertical_bracket_settled_census/rkz3_field.py")); FB, SH = R3.PF, R3.SH; FT = ("canonical", "alt"); R0, G = FB.R0, FB.G; A0 = {f: FB.A0_SI[f] / FB.ACC for f in FT}
RIN, ROFF = np.array([R0, 20., 50.]), np.linspace(4.4, 9.4, 11); ZK = 1.1                       # speeds in the plane; pulls 1.1 kpc up
AX = dict(Rd=(1.7, 2.1, 2.6, 3.2), S=(25., 33., 41.), Mb=(.4e10, 1.3e10, 2.2e10), g=(.7, 1.3)); GRIDS = {}
def grid():
    if "g" not in GRIDS: GRIDS["g"] = FB.Grid(2)
    return GRIDS["g"]
def comps(Rd):
    """mass per cell of the star disc for 1 Msun/pc^2 at the Sun, of the bulge for 1 Msun, and of McMillan's gas"""
    k = ("c", Rd)
    if k not in GRIDS: gr = grid(); GRIDS[k] = (gr.cell_mass(SH.make_comp("E", 1.0, 0.0, Rd)), gr.cell_mass(lambda R, z: 1e10 * SH.M.bulge_unit(R, z)) / 1e10, gr.cell_mass(FB.rho_gas))
    return GRIDS[k]
def mix(p): d, b, g = comps(p[0]); return p[1] * d + p[2] * b + p[3] * g
def field(M, a0=None, eps=.003, tol=1e-6):
    gr = grid()
    if a0: FB.mu_law = lambda x: x / (1 + x) - eps * np.minimum(1, (x / .08) ** 2)
    s = FB.solve(gr, M, a0, tol=tol) if a0 else FB.solve(gr, M); return gr.Rc, gr.zc, -s["dPdR"], -s["dPdz"]
def at(F, R, z):
    from scipy.interpolate import RegularGridInterpolator as I
    Rc, zc, gR, gz = F; Rm, zm = np.r_[-Rc[0], Rc], np.r_[-zc[0], zc]; a = np.block([[-gR[:1, :1], -gR[:1]], [gR[:, :1], gR]]); b = np.block([[-gz[:1, :1], gz[:1]], [-gz[:, :1], gz]]); p = np.stack(np.broadcast_arrays(np.asarray(R, float), np.abs(np.asarray(z, float))), -1); return I((Rm, zm), a)(p), I((Rm, zm), b)(p) * np.sign(z)
def law(gN, a0, eps=.003): b = gN + eps * a0; return .5 * (b + np.sqrt(b * b + 4 * (1 - eps) * gN * a0)) / (1 - eps)
def reads(F): a = at(F, RIN, 0.)[0]; b, c = at(F, ROFF, ZK); return np.r_[-a, -b, -c]              # pull inward at 3 places; inward and down at 11 places off the plane
def one(job):
    kind, foot, p = job
    if kind == "N":                                                                               # Newton, one component at a time, at one disc length
        gr = grid(); c = comps(p); return job, np.array([reads(field(x)) for x in c])
    return job, reads(field(mix(p), A0[foot]))
if __name__ == "__main__" and sys.argv[1] == "run":
    from multiprocessing import Pool
    t = time.time(); RN = (1.6, 1.7, 1.9, 2.1, 2.3, 2.6, 2.9, 3.2, 3.6); P = list(itertools.product(*AX.values())); J = [("N", None, r) for r in RN] + [("L", f, p) for f in FT for p in P]; T = {f: np.zeros((len(P), 25)) for f in FT}; N = np.zeros((len(RN), 3, 25))
    with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 10) as q:
        for i, ((k, f, p), v) in enumerate(q.imap_unordered(one, J), 1):
            if k == "N": N[RN.index(p)] = v
            else: T[f][P.index(p)] = v
            if i % 20 == 0: print("%d of %d, %.0f s" % (i, len(J), time.time() - t), flush=True)
    np.savez(os.path.join(OUT, "newton.npz"), Rd=RN, N=N); [np.savez(os.path.join(OUT, "tab_%s.npz" % f), P=np.array(P), T=T[f]) for f in FT]; print("done %.0f s" % (time.time() - t))
