"""GRG1, second program: GRH6B's groups and clusters, with a choice of start and of its redshift. FROZEN_CRITERIA.md. Changes nothing in the older folders.
start 'fo': the program's own (tcl2_lib.start), first order; 'ex': a round shell's exact solution for the same linear excess.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_27", "GRH6B_blind_second_program"))
import numpy as np, grh6b_lib as B
W7 = sys.modules["gwp7_lib"]; T = sys.modules["tcl2_lib"]; GG = W7.GG; OWN = T.start; RR = np.array(T.RAD, float)
TH = np.linspace(1e-3, np.pi, 400001); DL = .6 * (.75 * (TH - np.sin(TH))) ** (2 / 3)
def exact(M, d, t): th = np.interp(d, DL, TH); b = t / (th - np.sin(th)); a = np.cbrt(T.G * M * b * b); return a * (1 - np.cos(th)), a / b * np.sin(th) / (1 - np.cos(th))
def start_ex(kind, e, nc=(12000, 4000), nb=(2250, 750), zi=30.):
    b = T.BODY[kind]; M0 = (1 + T.F) * b["Mt"]; ai, aobs = 1 / (1 + zi), 1 / (1 + b["z"]); g = T.grow(ai) / T.grow(aobs)
    def sh(n):
        ed = np.concatenate([np.linspace(0, M0, n[0] + 1), np.linspace(M0, 6 * M0, n[1] + 1)[1:]]); M = .5 * (ed[1:] + ed[:-1]); return (*exact(M, 1.686 * (np.maximum(M, .02 * M0) / M0) ** -e * g, T.tofa(ai)), np.diff(ed))
    r, v, m = sh(nc); rb, vb, mb = sh(nb); return ai, aobs, [np.ascontiguousarray(x) for x in (r, v, m * T.F / (1 + T.F), rb, vb, mb / (1 + T.F))]
START = dict(fo=OWN, ex=start_ex)
def run(foot, kind, e, start="fo", wb=750., seed=1, zi=30.):
    T.start = lambda k, h, nc, nb: START[start](k, h, nc, nb, zi)
    try: return B.cluster({"XCOP": "xcop", "CLASH": "clash"}.get(kind, kind), foot, e, seed=seed, wb=wb)
    finally: T.start = OWN
def one(a):
    foot, kind, e, start, wb, seed, zi = a; z = run(*a); q = np.array(z["q"]); assert z["done"], a
    return dict(miss=float(GG.miss(foot, q, int(kind[-1]))) if kind.startswith("group") else None, q=[float(np.interp(math.log(x), np.log(RR), q)) for x in (100., 200., 300., 500.)], breakings=float(z["CN1"]), all_q=z["q"])
