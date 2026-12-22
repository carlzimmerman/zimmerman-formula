"""NWT33 addition by the coordinating session, after the lane closed (post hoc, unreviewed): the lane's best curve on SYN14's 3,968 edge-on discs, by the rules of ../FROZEN_ADDENDUM_JOIN_DISCS.md.
    nice -n 10 python3 -B nwt33_add_discs.py FOOT PART    PART: control | curve | uniform | limit      -> printed; collected in nwt33_add_discs.out
The kept share thins the halo at its own size (keep times the enclosed cold mass). SYN14's 'halo x 0.1' is another case: a smaller halo of normal density.
SYN14's programs are read and run unedited up to their own mode switch. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json
HERE_ = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE_, "..", "..", "SYN_joins_and_outside_equations", "SYN14_real_discs"); foot, part = sys.argv[1:3]; sys.path[:0] = [D, os.path.join(D, "..")]
sys.argv = ["x", "mock0", foot]; src = open(D + "/syn14_fit.py").read().split('if mode == "mock":')[0].replace('open(os.path.join(HERE, f"syn14_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("HERE = os.path.dirname(os.path.abspath(__file__))", "HERE = D")
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, "syn14_fit", "exec"))
b_ = open(D + "/syn14_bend.py").read().split('if __name__ == "__main__":')[0].replace('open(os.path.join(HERE, "syn14_bend.out"), "w")', 'open(os.devnull, "w")'); B_ = {"__name__": "b", "__file__": D + "/syn14_bend.py"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(b_, "syn14_bend", "exec"), B_)
med = np.median(np.linalg.norm(dA("main", 8), axis=2), 1); CNT_ = json.load(open(os.path.join(HERE_, "nwt33_count.json"))); LGB, LGL = np.array(CNT_["gal_lgMb"]), np.array(CNT_["gal_lgM200"])
def vesc(M): c = 5.71 * (M / (2e12 / 0.7)) ** -0.084; R = (3 * M / (800 * np.pi * RC)) ** (1 / 3); return c, R, np.sqrt(2 * G_ * M / R * c ** 2 / (1 + c) / (np.log(1 + c) - c / (1 + c)))
RC = 3 * 0.07 ** 2 / (8 * np.pi * G_)                                     # Msun/kpc^3 at h 0.7; km/s
def topf(Mh, R2, rs_, g):
    f = x ** -g * (1 + x) ** (g - 3) * x ** 3; m = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(np.log(x)))]) + f[0] / (3 - g)
    return np.array([np.max(np.interp(x * a, x * a, m) / np.interp(R, x * a, m) * M / ((x * a) ** 2 + (1.7 * d) ** 2)) for a, R, M, d in zip(rs_, R2, Mh, Rd)]) * G_ * 1e6 / 3.0857e19 * (1 + Mb / Mh)
# the second, blind live halo (repeat/live.py), run on the same thinned halo; as in syn14_compare_live.py its ratio live / rigid multiplies the first program's rigid bend. Needs SYN14R_OUT (stiff.npz from repeat/stiff.py)
sys.path.insert(0, D + "/repeat"); import live as L2
assert np.mean(np.abs(L2.Rd * 1e3 / Rd - 1) < 1e-3) > 0.99 and np.array_equal(L2.own, own) and np.allclose(L2.M200, M200, rtol=1e-3); L2.Rd[:] = Rd * 1e-3; K0 = [L2.M200.copy(), L2.R200.copy(), L2.rs.copy()]; Q2 = dict(np.load(os.environ["SYN14R_OUT"] + "/stiff.npz")); P2 = L2.project(1.)[0]
def second(Mh, R2, rs_, g):
    L2.M200[:] = Mh; L2.R200[:] = R2 * 1e-3; L2.rs[:] = rs_ * 1e-3; o = np.array([L2.bends(i, g, foot, Q2, P2, False)[:7] for i in range(len(I))]); L2.M200[:], L2.R200[:], L2.rs[:] = K0
    return o[:, 1] / o[:, 0], np.abs((o[:, 4] - o[:, 6]) / (1 - o[:, 6]) - 1) > 0.05
def run(tag, Mh, R2, rs_, g=0.5, plant=False):
    h_ = med < 0.5 * topf(Mh, R2, rs_, g); B = lambda md: np.array([B_["bend"](B_["GM"] * Mb[i] / (Rd[i] * 1e-3) ** 2 / B_["A0"][foot], Mb[i], Rd[i], Mh[i], R2[i], rs_[i], g, md) for i in range(len(I))])
    vl, vr = B("live"), B("rigid"); t2, bad2 = second(Mh, R2, rs_, g); no = np.zeros(len(I), bool)
    for md, u, lost in (("live, 1st", vl[:, 0], np.abs(vl[:, 1] - 1) > 0.05), ("live, 2nd", vr[:, 0] * t2, bad2), ("rigid", vr[:, 0], no)):
        vb = u * Bn["ob"]; k = h_ & ~lost & np.isfinite(vb); a = dA("main", 8)[:, :, 0] * np.nan_to_num(vb)[:, None]; r = np.random.default_rng(14); w_ = w + (a[np.arange(len(w)), r.integers(0, a.shape[1], len(w))] if plant else 0)
        F = np.abs(a.mean(1)); z = []
        for kk in (k, k & (F < np.percentile(F[k], 99))): A, er, ef, _, _ = fit(w_, e, a.mean(1), a.std(1), kk, 300, r); E = max(er, ef); z.append((A, E, (0.55 - A) / E, 0.55 / E))
        A, E, zz, pw = z[0]; W = "DISCS CANNOT TELL" if pw < 3 or k.sum() < 500 else "DISCS REJECT" if zz >= 5 else "DISCS STRAIN" if zz >= 3 else "DISCS ALLOW"
        print(f"[{foot}] {tag:66s} slope {g} {md:9s}: held {h_.sum()} of {len(I)}, lost {(h_ & lost).sum():3d}; median forecast {np.median(F[k]):.1e}; A = {A:+.3f} +- {E:.3f}; 0.55/error {pw:4.1f}; (0.55 - A)/error {zz:4.1f} (top 1 per cent out {z[1][2]:4.1f})  {W}", flush=True)
c_ = 1 / 3
if part == "control":
    run("control: the paper's halo, share 1", M200, R200, rs); run("control: SYN14's halo x 0.1 (smaller, not thinner)", 0.1 * M200, R200 * 0.1 ** c_, rs * 0.1 ** c_); run("MUTATE: share 1 with a planted full signal", M200, R200, rs, 0.5, True)
if part == "curve":
    rec = json.load(open(os.path.join(HERE_, "nwt33_curve.json")))[foot + "|law|v"]["b"]["0"]["rec"]; b, x0, n = rec[2], np.exp(rec[3]), rec[4]; S_ = lambda M: b + (1 - b) / (1 + (x0 / vesc(M)[2]) ** n)
    s = S_(M200); run(f"best curve, paper's halo (share {np.percentile(s, 5):.2f} to {np.percentile(s, 95):.2f})", s * M200, R200, rs)
    Mc = Mb * 10 ** np.interp(np.log10(Mb), LGB, LGL - LGB); c, R, _ = vesc(Mc); s = S_(Mc); [run(f"best curve, NWT28's counted halo (share {np.percentile(s, 5):.2f} to {np.percentile(s, 95):.2f})", s * Mc * 5.41 / 6.41, R, R / c, g) for g in (1.0, 0.5)]
if part == "uniform":
    for s in (0.5, 0.35, 0.1): run(f"share {s} for every disc, paper's halo", s * M200, R200, rs)
if part == "limit":
    Mc = Mb * 10 ** np.interp(np.log10(Mb), LGB, LGL - LGB); c, R, _ = vesc(Mc)
    for s in (0.12, 0.08, 0.05, 0.03): run(f"share {s} for every disc, NWT28's counted halo", s * Mc * 5.41 / 6.41, R, R / c, 1.0)
