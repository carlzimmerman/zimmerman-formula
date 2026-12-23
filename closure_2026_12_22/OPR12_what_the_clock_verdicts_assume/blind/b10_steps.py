"""Are the leftover differences to the stored rows a matter of the step? The stored runs use one step of 0.004 Gyr for all pairs; near passages (softened at 5 kpc) need less. ln width of ring 1 to 4, all 13 draws' mean, clock over no clock, one stiffness 3.5, canonical."""
from b0 import *; import b5_move as B5
from concurrent.futures import ProcessPoolExecutor
z = np.load(EXT + "/wgh1/score.npz"); T, orph = B5.start("asis"); st = lambda x: " ".join(f"{y:+.3f}" for y in x); RO = {"main": {}, "held 3": dict(held=3.), "late": dict(ton=.5)}
def lib(a): n, dt = a; q = M.run(T, 3.8, mu=None if n == "none" else 3.5, foot="canonical", dt=dt, **(RO[n] if n != "none" else {})); return B5.wid(q, orph, (1.,))[:, 0]
if __name__ == "__main__":
    P = Out("b10_steps.out"); J = [(n, dt) for dt in (.004, .001) for n in ("none", "main", "held 3", "late")]
    with ProcessPoolExecutor(4) as ex: R = dict(zip(J, ex.map(lib, J)))
    for i, n in enumerate(("main", "held 3", "late")):
        P(n); s = np.log(z["p"][0, i, 6] / z["p"][0, i, 0]); P("  stored           ", st(s[0]), "|", st(s[1:].mean(0)))
        for dt in (.004, .001): d = np.log(R[n, dt] / R["none", dt]); P(f"  MGP1's run, {dt:g} ", st(d[0]), "|", st(d[1:].mean(0)))
        for eta, DT in ((.02, .004), (.005, .001)): k = dict(held=3. if n == "held 3" else 0., ton=.5 if n == "late" else 0., eta=eta, DT=DT); d = np.log(B5.wid(B5.move(T, 3.8, 3.5, 1, "canonical", **k)[0], orph, (1.,))[:, 0] / B5.wid(B5.move(T, eta=eta, DT=DT)[0], orph, (1.,))[:, 0]); P(f"  mine, {eta:g}       ", st(d[0]), "|", st(d[1:].mean(0)))
    P.close()
