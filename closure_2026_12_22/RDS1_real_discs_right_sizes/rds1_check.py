"""RDS1 step 2: do the new programs give back the stored numbers of SYN14 and of its blind repeat at the OLD sizes (R_d = TH50/0.941, height as stored)? And do series and mesh agree at each height? python3 -B rds1_check.py -> .out. Prints fits only at the old sizes, which are SYN14's own published numbers."""
from rds1_lib import *; import time; t0 = time.time(); O = open(os.path.join(HERE, "rds1_check.out"), "w"); BAD = 0
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
Bn = np.load(ED + "/bend.npz"); pc = lambda v: np.percentile(v, [2.5, 16, 50, 84, 97.5]).round(3); new = {}
for foot in FOOT:
    for g in (0.5, 1.0):
        b = new[foot, g] = bends(foot, 0.2, g, M0, R0, rs0, k=0.941)
        for md, nm in (("rigid", "rigid"), ("live1", "live")): r = b[md] / Bn[f"{foot}|{g}|{nm}"]; ck(abs(np.median(r) - 1) < 0.01 and np.mean(np.abs(r - 1) < 0.05) > 0.95, f"{foot} slope {g} {md}: new over SYN14's stored bend {pc(r)}")
        z = np.load(S14 + f"/repeat/repeat_live_{foot}.npz"); o = np.argsort(z["idx"]); s = {0.5: "05", 1.0: "1"}[g]; old = (z[f"w1_live_{s}"] / z[f"w1_rigid_{s}"])[o]; Rd = size(0.941); r_, l_, c2 = bend2(foot, Mb, Rd, M0, R0, rs0, g, table("mesh", 0.3), 0.941); q = (l_ / r_ / old); q = q[np.isfinite(q)]; ck(abs(np.median(q) - 1) < 0.03, f"{foot} slope {g} live 2 over rigid: new over the blind program's stored ratio {pc(q)} (its height is 0.28, table here 0.3)"); P(f"   live 2 over rigid (16, 50, 84) {np.percentile(l_/r_,[16,50,84]).round(3)}, live 1 over rigid {np.percentile(b['live1']/b['rigid'],[16,50,84]).round(3)}")
for h in HS:
    b = bends("canonical", h, 0.5, M0, R0, rs0); r = b["mesh_rigid"] / b["rigid"]; ck(abs(np.median(r) - 1) < 0.10, f"height {h}, right sizes, rigid halo: mesh over series {pc(r)}")
P(f"[{time.time()-t0:.0f} s]")
for foot in FOOT:
    F = fitter(foot, "real"); w, e = F["data"]("r"); rng = np.random.default_rng(14); held = np.median(np.linalg.norm(F["dA"]("main", 8), axis=2), 1) < 0.5 * largest(Mb, size(0.941), M0, R0, rs0); ck((held == F["held"]).all(), f"{foot}: the same {held.sum()} discs held")
    for md, A_, E_ in (("rigid", {"canonical": 0.0044, "alt": None}[foot], 0.0165), ("live1", {"canonical": -0.0077, "alt": -0.0127}[foot], 0.035)):
        a = F["dA"]("main", 8)[:, :, 0] * new[foot, 0.5][md][:, None]; A, er, ef, _, _ = F["fit"](w, e, a.mean(1), a.std(1), held, 1000, rng); E = max(er, ef); ref = [l for l in open(S14 + f"/syn14_fit_real_{foot}.out") if l.startswith("   all ") and f"n  8 slope 0.5 {'rigid' if md=='rigid' else 'live '}" in l][0]; A_ = float(ref.split("A = ")[1].split()[0]); E_ = float(ref.split("+- ")[1].split()[0]); ck(abs(A - A_) < 0.01 and abs(E - E_) < 0.01, f"{foot} {md}, old sizes, old noise bins: A = {A:+.4f} +- {E:.4f}; SYN14 {A_:+.4f} +- {E_:.4f}")
P(f"[{time.time()-t0:.0f} s]"); P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(1 if BAD else 0)
