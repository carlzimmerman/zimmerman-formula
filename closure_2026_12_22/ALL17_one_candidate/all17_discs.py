#!/usr/bin/env python3
"""ALL17 beside the gates: the candidate's cold component on SYN14's 3,968 edge-on discs, first live halo, SYN14's own rule (FROZEN_CRITERIA.md section 3).
    nice -n 10 python3 -B all17_discs.py canonical|alt lens|mw|control     -> all17_discs_<foot>_<curve>.out
The lump is the counted one (as in NWT33); the kept share and puff are those of all17_rows' curve. SYN14's programs are read and run unedited up to their own mode switch, as NWT33's addition did; its second live halo is not run here.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, time, contextlib, io
import all17_lib as A7
T0 = time.time(); foot, name = sys.argv[1:3]; H7 = A7.HERE; D = os.path.join(A7.L.REPO, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN14_real_discs"); sys.path[:0] = [D, os.path.join(D, "..")]; LINES = []
def P7(s): LINES.append(s); print(s, flush=True)
sys.argv = ["x", "mock0", foot]; src = open(D + "/syn14_fit.py").read().split('if mode == "mock":')[0].replace('open(os.path.join(HERE, f"syn14_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("HERE = os.path.dirname(os.path.abspath(__file__))", "HERE = D")
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, "syn14_fit", "exec"))
b_ = open(D + "/syn14_bend.py").read().split('if __name__ == "__main__":')[0].replace('open(os.path.join(HERE, "syn14_bend.out"), "w")', 'open(os.devnull, "w")'); B_ = {"__name__": "b", "__file__": D + "/syn14_bend.py"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(b_, "syn14_bend", "exec"), B_)
med = np.median(np.linalg.norm(dA("main", 8), axis=2), 1); LGB, LGL = A7.L.LGB, A7.L.LGL; RC = 3 * 0.07 ** 2 / (8 * np.pi * G_)
def vesc(M): c = 5.71 * (M / (2e12 / 0.7)) ** -0.084; R = (3 * M / (800 * np.pi * RC)) ** (1 / 3); return c, R, np.sqrt(2 * G_ * M / R * c ** 2 / (1 + c) / (np.log(1 + c) - c / (1 + c)))
def topf(Mh, R2, rs_, g):
    f = x ** -g * (1 + x) ** (g - 3) * x ** 3; m = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(np.log(x)))]) + f[0] / (3 - g)
    return np.array([np.max(np.interp(x * a, x * a, m) / np.interp(R, x * a, m) * M / ((x * a) ** 2 + (1.7 * d) ** 2)) for a, R, M, d in zip(rs_, R2, Mh, Rd)]) * G_ * 1e6 / 3.0857e19 * (1 + Mb / Mh)
def run(tag, Mh, R2, rs_, g):
    h_ = med < 0.5 * topf(Mh, R2, rs_, g); B = lambda md: np.array([B_["bend"](B_["GM"] * Mb[i] / (Rd[i] * 1e-3) ** 2 / B_["A0"][foot], Mb[i], Rd[i], Mh[i], R2[i], rs_[i], g, md) for i in range(len(I))]); vl = B("live")
    for md, u, lost in (("live, 1st", vl[:, 0], np.abs(vl[:, 1] - 1) > 0.05),):
        vb = u * Bn["ob"]; k = h_ & ~lost & np.isfinite(vb); a = dA("main", 8)[:, :, 0] * np.nan_to_num(vb)[:, None]; r = np.random.default_rng(14); F = np.abs(a.mean(1)); z = []
        for kk in (k, k & (F < np.percentile(F[k], 99))): A, er, ef, _, _ = fit(w, e, a.mean(1), a.std(1), kk, 300, r); E = max(er, ef); z.append((A, E, (0.55 - A) / E, 0.55 / E))
        A, E, zz, pw = z[0]; W = "DISCS CANNOT TELL" if pw < 3 or k.sum() < 500 else "DISCS REJECT" if zz >= 5 else "DISCS STRAIN" if zz >= 3 else "DISCS ALLOW"
        P7(f"[{foot}] {tag} slope {g} {md:9s}: held {h_.sum()} of {len(I)}, lost {(h_ & lost).sum()}; median forecast {np.median(F[k]):.1e}; A = {A:+.3f} +- {E:.3f}; 0.55/error {pw:.1f}; (0.55 - A)/error {zz:.1f} (top 1 per cent out {z[1][2]:.1f})  {W}   {time.time() - T0:.0f} s")
if name == "control": run("control: the paper's halo, share 1,", M200, R200, rs, 0.5)
else:
    q = A7.pick(foot, name)[2]; Mc = Mb * 10 ** np.interp(np.log10(Mb), LGB, LGL - LGB); c, R, v = vesc(Mc); s, p = A7.sp(foot, q, v)
    P7(f"[{foot}] curve {name}: discs' escape speeds {np.percentile(v, 5):.0f} to {np.percentile(v, 95):.0f} km/s, kept share {np.percentile(s, 5):.2f} to {np.percentile(s, 95):.2f}, puff {np.percentile(p, 5):.2f} to {np.percentile(p, 95):.2f} (5 to 95 per cent)")
    for g in (1.0, 0.5): run(f"{name}, counted halo,", s * Mc * 5.41 / 6.41, p * R, p * R / c, g)
open(os.path.join(H7, f"all17_discs_{foot}_{name}.out"), "w").write("\n".join(LINES) + "\n")
