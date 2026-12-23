"""Step 3b, 4: the true pairs moved for 3.8 Gyr without and with a clock, own integrator (move.c). python3 b5_move.py asis|fast|strip [check]. -> move_<speeds>.npz: for each run and each of 13 draws the pairs seen from six random sides (index, R, speed), kept as widths for the skies: pair weights 1, 0 (OUT), 1/2 (HALF)."""
from b0 import *
import ctypes, time
L = ctypes.CDLL(BIG + "/move.dylib"); pd = lambda x: x.ctypes.data_as(ctypes.POINTER(ctypes.c_double)); cd = ctypes.c_double
z_ = np.linspace(0, 1, 4001); E_ = np.sqrt(.3 * (1 + z_) ** 3 + .7); LB = np.r_[0, np.cumsum(.5 * (1 / E_[1:] / (1 + z_[1:]) + 1 / E_[:-1] / (1 + z_[:-1])) * np.diff(z_))] * 977.792 / 70; zat = lambda t: np.interp(np.interp(.5, z_, LB) - t, LB, z_)
MT = np.geomspace(.0035, 1.7, 100); MT = MT[MT < 1]; TB = np.ascontiguousarray(np.load(EXT + "/kwh1/left_0.5.npy")); LMT = np.ascontiguousarray(np.log(MT)); assert TB.shape == (len(MT), 1001)
AL = (1., .876, .852); FRN = ("main", "held 3", "late", "back")
def move(T, t=3.8, mu=0., kind=0, foot="canonical", held=0., ton=0., DT=.004, eta=.02):
    c = lambda x: np.ascontiguousarray(np.array(x, float)); b1, b2 = c(1.3 * 10 ** T["l1"]), c(1.3 * 10 ** T["l2"]); A0 = M.A0[foot]; r, v = c(T["r"]), c(T["v"]); nb = int(round(t / DT)); zt = c((1 + zat(np.arange(nb + 1) * t / nb)) ** 1.5); md = np.zeros(len(r))
    a = [c(T[k]) for k in ("M1", "M2", "Rv1", "Rv2")] + [b1, b2, c(M.m6(b1, foot)), c(M.m6(b2, foot)), c(np.sqrt(M.G * b1 / A0)), c(np.sqrt(M.G * b2 / A0))]
    L.move(len(r), pd(r), pd(v), *[pd(x) for x in a], cd(A0), cd(mu / 1e3), kind, cd(held), cd(ton), nb, cd(t / nb), pd(zt), pd(TB), len(MT), 1001, pd(LMT), cd(M.OL * M.H0 ** 2), cd(eta), cd(M.GYR), pd(md)); return dict(T, r=r, v=v), md
def fat(T, al): return dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3))
def seen(T, seed):
    """MGP1's six sides with the pair's number kept"""
    rng = np.random.default_rng(seed); out = []; d2 = (T["r"] ** 2).sum(1)
    for _ in range(6):
        u = rng.normal(size=T["r"].shape); u /= np.sqrt((u * u).sum(1))[:, None]; s = (T["r"] * u).sum(1); w = (T["v"] * u).sum(1) + rng.normal(0, 15, len(s)); R = np.sqrt(np.maximum(d2 - s * s, 0)); k = np.flatnonzero((R >= 50) & (R < 500) & (np.abs(w) < 1000)); out.append((k, R[k], w[k]))
    k, R, w = (np.concatenate(x) for x in zip(*out)); return k, dict(R=R, dv=w, l1=T["l1"][k], l2=T["l2"][k], W=1000.)
def wid(T, orph, us=(1., 0., .5)):
    o = np.zeros((13, len(us), 4))
    for d in range(13):
        k, S = seen(T, 5 if d == 0 else 4 + d)
        for j, u in enumerate(us): o[d, j] = M.widths(S, np.where(orph[k], u, 1.))[0][0]
    return o
def start(kind):
    T = M.truepairs(); t = np.load(BIG + "/true.npz")
    if kind != "asis":
        import b3_skies; g = b3_skies.base(kind); T = dict(T, v=(g["V"][t["B"]] - g["V"][t["A"]]).astype(float) + M.HZ * T["r"])
    return T, t["orph"]
CL = [(1, m) for m in (0., 2., 3.5)] + [(2, m) for m in (3.5, 5., 6.3, 8., 10.)]
if __name__ == "__main__":
    kind = sys.argv[1]; T, orph = start(kind)
    part = [int(x) for x in os.environ.get("PART", "0,1").split(",")]
    if len(sys.argv) == 2 and os.path.exists(BIG + f"/move_{kind}_{part[0]}.npz"): sys.exit()          # made already
    if len(sys.argv) > 2:
        P = Out("b5_check.out"); t0 = time.time(); a, md = move(T); P(f"one run {time.time() - t0:.1f} s; pairs that came inside 50 kpc {np.mean(md < 50):.3f}, 5 kpc {np.mean(md < 5):.3f}")
        b = M.run(T, 3.8, dt=.004); e = np.abs(a["r"] - b["r"]).max(1); P(f"no clock, against mgp1_lib.run: median difference {np.median(e):.2e} kpc, share above 5 kpc {np.mean(e > 5):.3f} (close passages)"); print(np.log(wid(a, orph, (1.,))[0] / M.widths(M.project(b, seed=5))[0][0]))
        for f in FT: a, _ = move(T, .4, 2., 1, f); b = M.run(T, .4, mu=2., foot=f, dt=.001); e = np.abs(a["r"] - b["r"]).max(1); P(f"{f}, one stiffness 2, 0.4 Gyr, against mgp1_lib.run at 0.001: 99th percentile {np.percentile(e, 99):.2e} kpc")
        a, _ = move(T); b, _ = move(T, eta=.005, DT=.002); P("step four times finer, no clock: ln width by ring", " ".join(f"{x:+.4f}" for x in np.log(wid(a, orph, (1.,))[0, 0] / wid(b, orph, (1.,))[0, 0])))
        a, _ = move(T, 3.8, 5., 2, "alt"); b, _ = move(T, 3.8, 5., 2, "alt", eta=.005, DT=.002); P("the same, KWH1's clock at 5, alt:", " ".join(f"{x:+.4f}" for x in np.log(wid(a, orph, (1.,))[0, 0] / wid(b, orph, (1.,))[0, 0])))
        # energy without the clock is kept where the pull is a function of distance alone
        P.close(); sys.exit()
    R = {}; wid = (lambda w0: lambda T, q: w0(T, q, (1., 0., .5) if kind == 'asis' else (1.,)))(wid)      # OUT and HALF are weights on the ASIS pairs
    b = dict(T, v=-T["v"]); b, _ = move(b); b["v"] = -b["v"]; ST = {"main": T, "held 3": T, "late": T, "back": b}
    for n in ("main", "back"): R[f"none|{n}"] = wid(move(ST[n])[0], orph)
    for al in AL[1:]: R[f"none|{al}"] = wid(move(fat(T, al))[0], orph)
    R["start|main"] = wid(T, orph)
    for i, (k, m) in enumerate(CL):
        if i % part[1] != part[0]: continue
        for f in FT:
            for n in FRN: R[f"{f}|{k}|{m:g}|{n}"] = wid(move(ST[n], 3.8, m, k, f, held=3. if n == "held 3" else 0., ton=.5 if n == "late" else 0.)[0], orph)
            for al in AL[1:]: R[f"{f}|{k}|{m:g}|{al}"] = wid(move(fat(T, al), 3.8, m, k, f)[0], orph)
        print(kind, k, m, "done", flush=True)
    np.savez(BIG + f"/move_{kind}_{part[0]}.npz", **R)
