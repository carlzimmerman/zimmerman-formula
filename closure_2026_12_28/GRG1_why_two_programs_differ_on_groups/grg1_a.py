"""GRG1, first program: GRH5's groups and clusters (GWP14B's model.py with grh5v/shell.so), with a choice of start. FROZEN_CRITERIA.md. Changes nothing in the older folders.
start 'ex': the program's own, a round shell's exact solution; 'fo': first order, density 1 + d, speed H r (1 - f d/3), as TCL2's program writes it.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, ctypes as C; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); X = os.path.join(ROOT, "_external_data")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"))
import numpy as np, model as M, groups as GG
ZI = 30.; EXACT = M.start; AI = 1 / (1 + ZI); RM = M.RC * M.Om; FG = (M.Om / AI ** 3 / (M.Om / AI ** 3 + M.OL)) ** .55
def first_order(m, d, t):
    assert abs(t / M.age(ZI) - 1) < 1e-12; r = (3 * m / (4 * np.pi * RM / AI ** 3 * (1 + d))) ** (1 / 3); return r, M.H(ZI) * r * (1 - FG * d / 3)
START = dict(ex=EXACT, fo=first_order); LIB = C.CDLL(X + "/grh5v/shell.so"); LIB.grh_set.argtypes = [C.c_double] + [C.c_int] * 3; LIB.heal_set.argtypes = [C.c_int, C.c_int, C.c_double]
def run(foot, kind, e, start="ex", wb=750., seed=1):
    """as grh5_run.one, row main; kind XCOP, CLASH, group1, group2"""
    M.lib = LIB; LIB.grh_set(.0752, 0, 1, 1); LIB.heal_set(1, 0, .5); S = {**M.SETTING, "law": 3, "wb": wb, "seed": seed}; M.start = START[start]
    try:
        if kind in M.KIND: o = M.cluster(kind, foot, e, **S)
        else: t, Mt = GG.body(int(kind[-1]))[:2]; o = M.cluster("XCOP", foot, e, table=t, Mt=Mt, Rb0=2000., R=GG.GRID, z=.02, **S)
    finally: M.start = EXACT
    return dict(K=o[0], b=o[1], led=M.call.led.copy())
def miss(o, kind, foot):
    """groups.miss, the same sums: mean of log10(measured/model) over all points, at R2500, at R500"""
    st = int(kind[-1]); a = M.A0[foot]; q = (o["K"] / M.Klaw(o["b"])).mean(0); d = []
    for x in GG.GR:
        for p in x["pts"]: u = a * p["r_kpc"] ** 2 / M.G; b = p["M_gas"] * st / 1e12 / u; d.append(np.log10(p["M_obs"] / 1e12 / u / (b + np.interp(p["r_kpc"], GG.GRID, q) * M.Klaw(b))))
    return [float(np.mean(d)), float(np.mean(d[0::2])), float(np.mean(d[1::2]))]
def ratio(o, kind):
    """cold mass over the law's at 100, 200, 300, 500 kpc"""
    R = GG.GRID if kind.startswith("group") else M.RAD; q = (o["K"] / M.Klaw(o["b"])).mean(0); return [float(np.interp(x, R, q)) for x in (100., 200., 300., 500.)]
def one(a):
    foot, kind, e, start, wb, seed = a; o = run(foot, kind, e, start, wb, seed); return dict(miss=miss(o, kind, foot) if kind.startswith("group") else None, q=ratio(o, kind), breakings=float(o["led"][3]), meetings=float(o["led"][2]))
