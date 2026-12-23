"""OPR7B gate G7. python3 -B b7_groups.py. (a) Lovisari's 20 groups at R2500 and R500: H_u(u, S) = pull of baryons + stiffness mass, S = mu |Psi|/a0 with Psi from the measured mass (power law through the two points, zero at 3 R200 = 4.5 R500), stiffness mass = int mu^2 |Psi| W r^2 dr/G. Mean of log10(M_obs/M_model) for stars 0 and stars = gas must reach +-0.05. W at the measured pull (votes); W at the model's own pull printed beside.
(b) law radius with a host's depth 3 sigma^2 added; Ursa Major galaxies of SPARC (distance method 4). Reported."""
import json, sys; from b7_core import *; import b7_sparc as SP
rows = [l.rstrip("\n").split("\t") for l in open(REPO + "/real_research/data/lovisari2015_groups.tsv") if l[0] != "#"]; hd = rows[0]; GR = [{k: v for k, v in zip(hd, r)} for r in rows[1:]]; O = []; P = lambda s: (O.append(s), print(s, flush=True)); vec = lambda f: np.vectorize(f, otypes=[float])
W_, He = vec(L.W_c), vec(L.held_c)
def mean(mu, th, a0, star, own=False):
    d = []; dep = []
    for g in GR:
        R = np.array([float(g["R2500_kpc"]), float(g["R500_kpc"])]); M = np.array([float(g["M2500_1e13"]), float(g["M500_1e13"])]) * 1e13; Mg = np.array([float(g["Mgas2500_1e12"]), float(g["Mgas500_1e12"])]) * 1e12; sl = np.log(M[1] / M[0]) / np.log(R[1] / R[0]); r = np.geomspace(1e-3 * R[0], 4.5 * R[1], 1500); Mr = M[0] * (r / R[0]) ** sl; gr = KM * Mr / r ** 2 / a0; ps = np.r_[np.cumsum((0.5 * (gr[1:] + gr[:-1]) * np.diff(r))[::-1])[::-1], 0]; S = mu / 1e3 * ps
        gs = np.log(Mg[1] / Mg[0]) / np.log(R[1] / R[0]); nb = KM * Mg[0] * (1 + star) * (r / R[0]) ** gs / r ** 2 / a0
        Wt = W_(gr, S, th) if mu > 0 else 0 * S
        for it in range(40 if own else 1):
            f = (mu / 1e3) ** 2 * ps * Wt * r * r; C = np.r_[0, np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(r))]
            if own: n = nb + C / r ** 2; u = He(n, S, th) if mu > 0 else law(n); Wn = W_(u, S, th) if mu > 0 else 0 * S; Wt = 0.5 * (Wt + Wn)
        for j in (0, 1): n = KM * Mg[j] * (1 + star) / R[j] ** 2 / a0 + np.interp(R[j], r, C) / R[j] ** 2; u = L.held_c(n, float(np.interp(R[j], r, S)), th) if mu > 0 else law(n); d.append(np.log10(M[j] * KM / (u * a0 * R[j] ** 2))); dep.append((float(np.interp(R[j], r, S)), float(np.interp(R[j], r, gr))))
    return float(np.mean(d)), np.array(dep)
if __name__ == "__main__":
    if len(sys.argv) > 1:     # where between the grid's members the bracket meets the line (reported, no vote)
        for th in (0.5, 0.8, 0.95):
            for f, a0 in A0.items():
                h = []
                for mu in np.arange(1.6, 3.61, 0.1): b = sorted(mean(float(mu), th, a0, s)[0] for s in (1, 0)); h.append((float(mu), b)); 
                ok = [m for m, b in h if b[0] <= 0.05 and b[1] >= -0.05]; P(f"theta {th} {f}: bracket meets +-0.05 at mu_L " + (f"{min(ok):.1f} to {max(ok):.1f}" if ok else "none of 1.6 to 3.6") + " per Mpc (steps of 0.1)")
        open(HERE + "/b7_groups_fine.out", "w").write("\n".join(O) + "\n"); sys.exit()
    RES = {}; bad = 0
    for f, ref in (("canonical", (0.196, 0.359)), ("alt", (0.158, 0.320))):
        b = [mean(0, 0.5, A0[f], s)[0] for s in (1, 0)]; bad += max(abs(b[0] - ref[0]), abs(b[1] - ref[1])) > 0.002; P(f"{f} at mu 0: bracket {b[0]:+.3f} to {b[1]:+.3f} (record {ref[0]:+.3f} to {ref[1]:+.3f})")
    P("KNOWN ANSWER " + ("FAIL" if bad else "PASS"))
    for th in (0.5, 0.8, 0.95):
        for f, a0 in A0.items():
            for mu in (1, 2, 3, 4, 5, 6.3, 8, 10):
                b = sorted(mean(mu, th, a0, s)[0] for s in (1, 0)); c = sorted(mean(mu, th, a0, s, True)[0] for s in (1, 0)); dp = mean(mu, th, a0, 0)[1]; ok = b[0] <= 0.05 and b[1] >= -0.05; ok2 = c[0] <= 0.05 and c[1] >= -0.05; RES[f"{f}|{th:g}|{mu:g}"] = dict(lo=b[0], hi=b[1], PASS=bool(ok), own=c, own_PASS=bool(ok2)); P(f"theta {th:4g} {f:9s} mu_L {mu:4g}: bracket {b[0]:+.3f} to {b[1]:+.3f} {'PASS' if ok else 'FAIL'}   (switch at the model's own pull {c[0]:+.3f} to {c[1]:+.3f} {'PASS' if ok2 else 'FAIL'}); median depth S {np.median(dp[:,0]):.2f}, pull {np.median(dp[:,1]):.3f} a0")
    json.dump(RES, open(HERE + "/b7_groups.json", "w"), indent=0); open(HERE + "/b7_groups.out", "w").write("\n".join(O) + "\n")
