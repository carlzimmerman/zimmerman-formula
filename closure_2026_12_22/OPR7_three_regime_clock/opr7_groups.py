"""OPR7 G7: (a) QX5's group gate as in MK1 row 4, with this term solved at each group's measured depth and pull. (b) the law's radius inside a host, and SPARC's Ursa Major galaxies at the depth of their group. Also the SPARC count for halos of the cosmic share (G8)."""
import os, sys, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, os.path.join(HERE, "..", "CLF3_soft_where_held"))
import numpy as np, clf3_term as T
G, MS, KPC, MPC = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e22; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); MUL, THS = (1, 2, 3, 4, 5, 6.3, 8, 10), (0.5, 0.8, 0.95); L = []; bad = 0; R = {}
def P(s): L.append(s); print(s, flush=True)
def ck(ok, s):
    global bad; bad += not ok; P(("PASS " if ok else "FAIL ") + s)
q5 = open(os.path.join(REPO, "closure_2026_11_06", "QX5_cluster_terms", "qx5.py")).read(); Q = dict(os=os, np=np, math=math, DATA=os.path.join(REPO, "real_research", "data")); exec(compile(q5[q5.index("def groups():"):q5.index("XC, SP, EL, LE, GR = ")], "qx5.py", "exec"), Q); GR = Q["groups"]()
for gp in GR:                                                                               # MK1 mk1_rows.py:148-154
    sl = math.log(gp["M5"] / gp["M25"]) / math.log(gp["R5"] / gp["R25"]); rz = 3 * 1.5 * gp["R5"]; rr = np.geomspace(1e-3 * gp["R25"], rz, 4000); g = G * gp["M25"] * (rr / gp["R25"]) ** sl * MS / (rr * KPC) ** 2; seg = 0.5 * (g[1:] + g[:-1]) * np.diff(rr * KPC); gp["p"] = (rr, g, np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]]))
def held(n, s, th):
    a = T.u1of(s, th); X = a * a / (1 + a); lo = 0.5 * ((n - th) + np.sqrt((n - th) ** 2 + 4 * n)); b = (n - th * X) / (1 - th); mid = np.where(b > 0, T.law(np.maximum(b, 0)), 0); return np.where(n >= X, T.law(n), np.where(mid >= X, mid, lo))
def gate(mu, th, a0):
    """th None: constant stiffness (MK1)"""
    out = {}
    for fst in (0.0, 1.0):
        d = []
        for gp in GR:
            rr, g, psi = gp["p"]; S = mu / MPC * psi / a0; u = g / a0
            if th is None: eS = S
            else: a = T.u1of(S, th); X = a * a / (1 + a); eS = np.where(u < a, S * np.clip((a - np.maximum(u, X)) / (a - X), 0, 1), 0)
            f = (rr * KPC) ** 2 * a0 * mu / MPC * eS / G / MS; Mk = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(rr * KPC))])
            for p in gp["pts"]:
                rm = p["r_kpc"]; n = G * (p["M_gas"] * (1 + fst) + np.interp(rm, rr, Mk)) * MS / (rm * KPC) ** 2 / a0; um = float(T.law(n)) if th is None else float(held(n, np.interp(rm, rr, S), th)); d.append(math.log10(p["M_obs"] / (um * a0 * (rm * KPC) ** 2 / G / MS)))
        out[fst] = float(np.mean(d))
    lo, hi = sorted(out.values()); return lo, hi, lo <= 0.05 and hi >= -0.05
if __name__ == "__main__":
    for f, ref in (("canonical", (0.196, 0.359)), ("alt", (0.158, 0.320))): v = gate(1e-6, None, A0[f]); ck(max(abs(v[0] - ref[0]), abs(v[1] - ref[1])) < 2e-3, f"MK1's bracket at mu 0, {f}: {v[0]:+.3f} to {v[1]:+.3f} (stored {ref[0]:+.3f} to {ref[1]:+.3f})")
    for f, e in (("canonical", (0.912, 1.514)), ("alt", (0.759, 1.380))): ok = gate(e[0] * 1.001, None, A0[f])[2] and gate(e[1] * 0.999, None, A0[f])[2] and not gate(e[0] * 0.97, None, A0[f])[2] and not gate(e[1] * 1.03, None, A0[f])[2]; ck(ok, f"MK1's interval for a constant stiffness comes back, {f}: {e[0]} to {e[1]}")
    for f, a0 in A0.items():
        for th in THS:
            row = []
            for mu in MUL: lo, hi, ok = gate(mu, th, a0); R[f"{f}|{th:g}|{mu:g}"] = dict(lo=lo, hi=hi, PASS=bool(ok)); row.append(f"mu {mu:g}: {lo:+.2f} to {hi:+.2f} {'PASS' if ok else 'FAIL'}")
            fine = [m for m in np.geomspace(0.05, 30, 200) if gate(m, th, a0)[2]]; R[f"{f}|{th:g}|interval"] = [min(fine), max(fine)] if fine else None; P(f"(a) {f:9s} theta {th:4g}: log10(measured/model), stars equal to gas to no stars: " + "  ".join(row) + (f"; passes from {min(fine):.2f} to {max(fine):.2f}" if fine else "; passes nowhere from 0.05 to 30"))
    D = os.path.join(REPO, "real_research", "data"); G_ = []
    for line in open(D + "/SPARC_Lelli2016c.mrt"):
        t = line.split()
        if len(t) != 19: continue
        try: v = [float(q) for q in t[1:18]]
        except ValueError: continue
        fn = f"{D}/sparc_data/{t[0]}_rotmod.dat"
        if v[16] > 2 or v[4] < 30 or not os.path.exists(fn): continue
        a = np.loadtxt(fn, comments="#", ndmin=2); a = a[a[:, 1] > 0]; G_.append((t[0], v[3], (0.5 * v[6] + 1.33 * v[12]) * 1e9, a[:, 0], np.maximum(a[:, 3] * np.abs(a[:, 3]) + 0.5 * a[:, 4] ** 2 + 0.7 * a[:, 5] ** 2, 1e-2) * 1e6))
    K = 6.6743e-11 * 1.98892e30 / 3.0856776e19 ** 2; UM = [g for g in G_ if g[1] == 4]; M = np.array([g[2] for g in G_]); Rl = np.array([g[3][-1] for g in G_]); P(f"SPARC: {len(G_)} galaxies pass CLF3's cuts, {len(UM)} of them in Ursa Major")
    for f, a0 in A0.items():
        for sig in (148, 300):
            for mu in (2, 4, 6.3, 10):
                S = mu / MPC * 3 * (sig * 1e3) ** 2 / a0; a = float(T.u1of(S, 0.8)); rl = [math.sqrt(K * m / a0 / (a * a / (1 + a))) for m in (1e9, 1e10, 1e11)]; s = f"(b) {f:9s} host {sig} km/s, mu {mu:g}, theta 0.8: depth S {S:.2f}, law kept only above {a:.2f} a0: out to {rl[0]:.1f} / {rl[1]:.1f} / {rl[2]:.1f} kpc for 1e9 / 1e10 / 1e11 Msun"
                if sig == 148:
                    X = a * a / (1 + a); na = nc = 0
                    for g in UM: n = g[4] / (g[3] * KPC) / a0; na += n[-1] < X; nc += int((np.log10(T.law(n) / held(n, S, 0.8)) > 0.1).sum() >= 3)
                    s += f"; Ursa Major: last point beyond the law {na} of {len(UM)}, pull low at 3 points {nc} of {len(UM)}"; R[f"UMa|{f}|{mu:g}"] = [int(na), int(nc), len(UM)]
                P(s)
        rM = np.sqrt(K * M / a0); c = Rl > math.sqrt(5.41 * 6.41) * rM; P(f"(G8) {f}: a halo of the cosmic share 5.41 M_b ends at 5.89 r_M ({5.889*math.sqrt(K*1e10/a0):.1f} kpc at 1e10 Msun): {int(c.sum())} of {len(M)} SPARC galaxies ({100*c.mean():.1f} per cent) have their last point beyond it"); R[f"share|{f}"] = float(100 * c.mean())
    json.dump(R, open(f"{HERE}/opr7_groups.json", "w"), indent=1); P("CONTROLS PASS" if not bad else f"{bad} CONTROLS FAIL"); open(f"{HERE}/opr7_groups.out", "w").write("\n".join(L) + "\n")
