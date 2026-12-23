"""MELT step 3b: lone pairs. WGH1's draws and score and KWH1's program, imported unchanged; what pushes is new. Weight of the pairs as WGH1 measured.
kinds: "all" every charge pushes (the plain wave action, KWH1's frozen count with the reach (1 + mu d) exp(-mu d)); "core:<edge>" only the calm core of each galaxy pushes and is pushed; "fade:<n>" the healthy fade of melt_core.py C.
python3 -B melt_pairs.py run <part> <of> | grade -> parts on disk in _external_data/ckp1_melt, melt_pairs.json, .out"""
import sys, os; _m = sys.argv[1:]; sys.argv = ["x", "none"]; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); UP2 = os.path.dirname(os.path.dirname(ME)); sys.path[:0] = [os.path.join(UP2, "KWH1_whole_halo_of_the_soft_clock")]
from kwh1_pairs import *; import kwh1_pairs as KP; STO = os.path.join(REPO, "_external_data", "ckp1_melt"); os.makedirs(STO, exist_ok=True); LG = []
def P(s=""): print(s, flush=True); LG.append(s)
ED_ = {"1.33 r_M": ("r", 1.333), "4 r_M": ("r", 4.), "50 kpc": ("k", 50.), "100 kpc": ("k", 100.), "170 kpc": ("k", 170.), "300 kpc": ("k", 300.)}
z_p = np.load(ME + "/melt_push.npz") if os.path.exists(ME + "/melt_push.npz") else None
def share(n, mu, M, d):
    """pushing share inside d from melt_core.py C, bilinear in ln M and ln d"""
    t = z_p["s"][list(z_p["n"]).index(n), :, list(z_p["mu"]).index(mu)]; a = np.clip(np.interp(np.log(M), np.log(z_p["M"]), np.arange(len(z_p["M"]))), 0, len(z_p["M"]) - 1.001); b = np.clip(np.interp(np.log(d), np.log(z_p["d"]), np.arange(len(z_p["d"]))), 0, len(z_p["d"]) - 1.001); i, j = a.astype(int), b.astype(int); u, v = a - i, b - j; return (1 - u) * ((1 - v) * t[i, j] + v * t[i, j + 1]) + u * ((1 - v) * t[i + 1, j] + v * t[i + 1, j + 1])
def runM(T, t, mu, foot, kind, ton=0., held=None, dt=.004, power=1.5, eps=5.):
    b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; h6 = (m6(b1, foot), m6(b2, foot)); r, v = T["r"].copy(), T["v"].copy(); n = int(round(t / dt)); h = t / n * GYR; k, _, a = kind.partition(":"); XC = None
    if k == "core": kd, w = ED_[a]; X = lambda b: -.5 + np.sqrt(.25 + ((w if kd == "r" else w / rM(b, foot))) ** 2); XC = X(b1) * np.ones(len(b1)), X(b2) * np.ones(len(b2))
    def acc(r, i):
        d = np.sqrt((r * r).sum(1)); m1, m2 = np.maximum(menc(T["M1"], T["Rv1"], d), b1), np.maximum(menc(T["M2"], T["Rv2"], d), b2); p = m1 + m2
        if i * t / n >= ton - 1e-9:
            u = mu * (1 + Zt(i * t / n)) ** power / 1e3; Q1, Q2 = m1 - b1, m2 - b2
            if k == "core": Q1, Q2 = np.minimum(Q1, XC[0] * b1), np.minimum(Q2, XC[1] * b2)
            if k == "fade": Q1, Q2 = Q1 * share(int(a), mu, T["M1"], d), Q2 * share(int(a), mu, T["M2"], d)
            if held is None: q1, q2 = np.minimum(h6[0], d * np.sqrt(A0K[foot] / (G * np.maximum(Q2, 1e6)))), np.minimum(h6[1], d * np.sqrt(A0K[foot] / (G * np.maximum(Q1, 1e6))))
            else: q1 = q2 = np.full(len(d), float(held))
            if XC: q1, q2 = np.minimum(q1, XC[0]), np.minimum(q2, XC[1])
            p = p - (1 + u * d) * np.exp(-u * d) * (Q1 * q2 / (1 + q2) + Q2 * q1 / (1 + q1))
        return r * (-G * p / (d * d + eps * eps) / d + ML.OL * ML.H0 ** 2)[:, None]
    a_ = acc(r, 0)
    for i in range(n): v += .5 * h * a_; r += h * v; a_ = acc(r, i + 1); v += .5 * h * a_
    return dict(T, r=r, v=v)
def job(j):
    f, nm, mu, al, kind = j; p = f"{STO}/" + "_".join(str(x).replace(" ", "-") for x in j) + ".json"
    if os.path.exists(p): return json.load(open(p))
    if mu is None: v = KP.saved((f, nm, None, al, 0, False))
    else:
        T = ML.truepairs(); T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); o = dict(WS.FR[nm]); b = o.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T; q = runM(T, T8, mu, f, kind, **o); v = [ML.widths(ML.project(q, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD]
    json.dump(v, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return v
CELLS = [("core:" + e, 0.) for e in ("1.33 r_M", "4 r_M", "100 kpc", "300 kpc")] + [("core:100 kpc", 5.), ("fade:4", 5.), ("all", 5.)]      # chosen before any pair number; ROOM runs a finer set of edges at reach 0
JOBS = [(f, n, m, 1., k) for k, m in CELLS for f in FT for n in WS.FR] + [(f, "main", m, al, k) for k, m in CELLS for f in FT for _, al, _e2 in ALPHA] + [("canonical", "main", None, al, "x") for _, al, _e2 in ALPHA]
if __name__ == "__main__":
    if _m[0] == "run":
        import time; t0 = time.time(); i, n = int(_m[1]), int(_m[2])
        for j in JOBS[i::n]:
            if time.time() - t0 > float(os.environ.get("CAP", 90)): print("left over"); break
            job(j)
        print(sum(os.path.exists(f"{STO}/" + "_".join(str(x).replace(" ", "-") for x in j) + ".json") for j in JOBS), "of", len(JOBS)); sys.exit(0)
    R = {(f, n, m, al, 0, k if k != "x" else False): job((f, n, m, al, k)) for f, n, m, al, k in JOBS}; S = {}; L_ = json.load(open(ME + "/melt_light_real.json"))["S"]; P("Lone pairs, errors beyond no slow fall, weakest row; light: kindest row; together. Reach of the push mu per Mpc today")
    for f in FT:
        for k, m in CELLS:
            g = KP.grade(R, f, m, 0, k); s = float(g[0][0]); S[f"{f}|{k}|{m:g}"] = s; li = L_[f].get(k.partition(":")[2], L_[f]["ordinary"]); P(f"{f} {k:14s} mu {m:g}: pairs {s:.2f} (all four {' '.join(f'{c[0]:.2f}' for c in g[1])}) | light {li:.2f} | together {math.hypot(li, s):.2f}")
    P("Ordinary halos through the same programs: pairs 0 by construction (the score counts beyond no slow fall), light as given for 'ordinary'"); P("Termination line: CKP1 MELT; " + K.END); json.dump(S, open(ME + "/melt_pairs.json", "w"), indent=0); open(ME + "/melt_pairs.out", "w").write("\n".join(LG) + "\n")
