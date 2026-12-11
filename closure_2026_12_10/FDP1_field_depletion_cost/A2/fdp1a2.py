#!/usr/bin/env python3
"""FDP1 A2 (A2/FROZEN_CRITERIA.md, committed alone first): is FXG13 A3's U-shape a held static state of action (A)? Per
cluster of ZN4's chain (OTA1's driver, read-only, f* 0.034, h0672 canonical / h0686 alt, KiDS + X-COP): split the cold
layout into carrier and phantom (g = nu(y') g_N', g_N' from baryons + carrier), then test C1 carrier positivity and C2 the
held relation rho = rho_0 - (m/K)(Phi - Phi_0), m >= 0. U-shape and the record's layout (control); planted held layout (K);
MUTATE: U-shape without the switch (U's continued law).
    nice -n 15 python3 -I -B fdp1a2.py -> fdp1a2.json / .out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import json, math, os, sys, time, resource
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
T0 = time.time(); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
RES = dict(lane="FDP1 A2", criteria="a401fa7aee", checks={}, layouts={}, words={},
           note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
def save():
    RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30; RES["wall_s"] = time.time() - T0
    json.dump(RES, open(os.path.join(HERE, "fdp1a2.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "fdp1a2.out"), "w").write("\n".join(OUT) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(ok=bool(ok), **kw); P(f"  CHECK {name}: {'PASS' if ok else 'FAIL'} {kw}")
FEET = ("canonical", "alt"); HOF = {"canonical": "h0672", "alt": "h0686"}
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; GN = 6.6743e-11; MPC = 3.0856775814913673e22; KK = 4 * math.pi * GN
P("FDP1 A2: held-state test of U-shape and the record's layout on ZN4's chain. Adopts nothing; changes no gate word.")

# ---------------------------------------------------------------- ZN4's chain via OTA1's driver: dump per-cluster profiles
OTP = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")
OT = open(OTP).read(); OT = OT[:OT.rindex('if __name__ == "__main__":')]
ONS = {"__file__": OTP, "__name__": "ota1_lib"}; exec(compile(OT, OTP, "exec"), ONS)
DUMP = r"""
OTA_STAT = []; OTA_CUR = {"i": -1, "hk": ""}
_D_ORIG = zn1_fn
def zn1_fn(foot, tag, pp, z):
    f = _D_ORIG(foot, tag, pp, z)
    if ZN1_MODE != "fs": return f
    xc = "R500" not in pp; hk = "xcop" if xc else OTA_CUR["hk"]
    if (not xc) and hk != {"canonical": "h0672", "alt": "h0686"}[foot]: return f
    rta = float(pp["rta"]); r = np.geomspace(0.02 * rta, rta, 240)
    OTA_STAT.append(dict(i=(-1 if xc else OTA_CUR["i"]), hk=hk, foot=foot, xcop=xc, rta=rta, r=r.tolist(),
                         Mb=np.interp(r, RM, np.asarray(pp["Mb"], float)).tolist(), Nrec=np.asarray(f(r), float).tolist(),
                         Mbt=float(np.asarray(pp["Mb"], float)[-1]), MT=float(np.asarray(f(np.array([rta])), float)[0])))
    return f
"""
x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(DUMP) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
x += "sub('pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]', 'OTA_CUR[\"i\"] = int(i); OTA_CUR[\"hk\"] = hk; pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]')\n"
t = time.time(); R = ONS["run"]("0.034", "fs", ONS["G5"] + x, ONS["SH"]); ST = R.get("ota1", [])
P(f"  chain run {time.time() - t:.0f} s: {len(ST)} cluster profiles (KiDS at its footing's h cell, X-COP)")
for ft in FEET:
    chk(f"K0_chain_base_unchanged|{ft}", abs(R["footings"][ft]["mean"] - 0.0129) <= 1e-4, xcop_mean=R["footings"][ft]["mean"])

# ---------------------------------------------------------------- the split and the two conditions
def mph(x): x = np.asarray(x, float); return np.sqrt(0.25 + x * x) - 0.5
def split(r, Mb, N, a0):
    Mtot = Mb + N; u = GN * Mtot / (r ** 2 * a0); y = u ** 2 / (u + 1)            # h(y) = u  <=>  y = u^2/(u + 1)
    Mt = r ** 2 * a0 * y / GN; Mrho = Mt - Mb
    rho = np.gradient(Mrho, r) / (4 * math.pi * r ** 2); g = GN * Mtot / r ** 2
    Phi = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(r))])
    return Mrho, rho, g, Phi
def conds(r, rta, rho, Phi):
    s = r >= 0.05 * rta; rr, ph = rho[s], Phi[s]; span = max(rr.max() - rr.min(), 1e-300)
    c1 = bool(rr.min() >= -1e-3 * np.abs(rr).max())
    A = np.vstack([np.ones_like(ph), -ph]).T; coef, *_ = np.linalg.lstsq(A, rr, rcond=None)
    if coef[1] < 0: coef = np.array([rr.mean(), 0.0])
    res = rr - (coef[0] - coef[1] * ph); c2rms = float(np.sqrt(np.mean(res ** 2)) / span)
    m = coef[1] * KK
    return dict(C1=c1, rho_min_over_max=float(rr.min() / np.abs(rr).max()), neg_frac=float(np.mean(rr < 0)), C2=bool(c2rms <= 0.05),
                C2_rms=c2rms, m=float(m), mu_per_Mpc=float(math.sqrt(max(m, 0)) * MPC))
def layout(c, kind):
    r = np.array(c["r"]); Mb = np.array(c["Mb"]); a0 = A0[c["foot"]]; rM = math.sqrt(GN * c["Mbt"] / a0)
    if kind == "record": N = np.array(c["Nrec"]); rs = None
    else:
        N = c["Mbt"] * mph(np.minimum(r, c["rta"]) / rM)
        if kind == "ushape": N = np.minimum(N, c["MT"])
        cc = c["MT"] / c["Mbt"]; rs = math.sqrt((cc + 0.5) ** 2 - 0.25) * rM
    Mrho, rho, g, Phi = split(r, Mb, N, a0); o = conds(r, c["rta"], rho, Phi)
    if kind == "ushape" and rs is not None and rs < c["rta"]:
        z = (r > rs * 1.02) & (r <= c["rta"]); o.update(reached=True, rs_over_rta=rs / c["rta"],
                                                        flat_rho_max_over_max=float(rho[z].max() / np.abs(rho).max()) if z.any() else float("nan"),
                                                        flat_all_negative=bool(z.any() and np.all(rho[z] < 0)))
    elif kind == "ushape": o.update(reached=False)
    return o

# ---------------------------------------------------------------- K: a planted held layout on the first cluster's baryons
c0 = ST[0]; r = np.array(c0["r"]); Mb = np.array(c0["Mb"]); a0 = A0[c0["foot"]]
def planted(m_pl, nit=2000):
    Mrho = np.zeros_like(r)
    with np.errstate(all="ignore"):
        for it in range(nit):
            u_ = GN * (Mb + Mrho) / (r ** 2 * a0); hh = u_ / 2 + np.sqrt(u_ ** 2 / 4 + u_); Mtot = r ** 2 * a0 * hh / GN
            g = GN * Mtot / r ** 2; Phi = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(r))])
            rho = (m_pl / KK) * (1.1 * Phi[-1] - Phi)
            shell = 4 * math.pi * np.concatenate([[r[0] ** 3 / 3 * rho[0]], np.cumsum(0.5 * (rho[1:] * r[1:] ** 2 + rho[:-1] * r[:-1] ** 2) * np.diff(r))])
            if not np.all(np.isfinite(shell)): return None, it + 1
            if np.max(np.abs(shell - Mrho)) <= 1e-10 * np.max(np.abs(shell)): return shell, it + 1
            Mrho = shell
    return None, nit
# D (departure): the frozen planted m = 1/Mpc^2 has no bounded self-consistent held carrier on this family; printed, then mu = 0.3/Mpc
Mr1, it1 = planted((1 / MPC) ** 2); P(f"  planted held layout at mu = 1/Mpc: {'converged' if Mr1 is not None else 'NO BOUNDED SOLUTION (runaway)'} after {it1} iterations")
RES["planted_mu1_bounded"] = Mr1 is not None
m_pl = (0.3 / MPC) ** 2; Mrho, it = planted(m_pl)
u_ = GN * (Mb + Mrho) / (r ** 2 * a0); hh = u_ / 2 + np.sqrt(u_ ** 2 / 4 + u_); Npl = r ** 2 * a0 * hh / GN - Mb
_, rho_k, _, Phi_k = split(r, Mb, Npl, a0); ok = conds(r, c0["rta"], rho_k, Phi_k)
chk("K_planted_held_mu0.3", Mrho is not None and ok["C1"] and ok["C2"] and abs(ok["mu_per_Mpc"] / 0.3 - 1.0) <= 0.05, iterations=it, carrier_over_baryons_rta=float(Mrho[-1] / Mb[-1]), **ok)
_, rho_z, _, Phi_z = split(r, Mb, r ** 2 * a0 * (lambda u: u / 2 + np.sqrt(u ** 2 / 4 + u))(GN * Mb / (r ** 2 * a0)) / GN - Mb, a0)
oz = conds(r, c0["rta"], rho_z, Phi_z); P(f"  phantom-only layout (M_rho = 0): rho max |.| {np.abs(rho_z).max():.2e} kg/m^3 (zero to grid accuracy), fitted m {oz['m']:.2e}")
save()

# ---------------------------------------------------------------- grade
for kind in ("ushape", "record", "MUTATE_noswitch"):
    for ft in FEET:
        for grp, sel in (("KiDS", lambda c: not c["xcop"]), ("X-COP", lambda c: c["xcop"])):
            cs = [c for c in ST if c["foot"] == ft and sel(c)]
            if not cs: continue
            L = [layout(c, "ushape" if kind == "ushape" else ("record" if kind == "record" else "law")) for c in cs]
            a = lambda k: np.array([o[k] for o in L], float)
            o = dict(n=len(L), C1_pass=int(sum(o["C1"] for o in L)), C2_pass=int(sum(o["C2"] for o in L)),
                     both_pass=int(sum(o["C1"] and o["C2"] for o in L)), rho_min_over_max_median=float(np.median(a("rho_min_over_max"))),
                     neg_frac_median=float(np.median(a("neg_frac"))), C2_rms_median=float(np.median(a("C2_rms"))),
                     mu_median=float(np.median(a("mu_per_Mpc"))))
            if kind == "ushape":
                rr = [x for x in L if x.get("reached")]
                o.update(n_reached=len(rr), flat_all_negative=int(sum(x["flat_all_negative"] for x in rr)),
                         rs_over_rta_median=float(np.median([x["rs_over_rta"] for x in rr])) if rr else float("nan"))
            RES["layouts"][f"{kind}|{ft}|{grp}"] = o
            P(f"  [{kind} | {ft} | {grp}] n {o['n']}: C1 {o['C1_pass']}, C2 {o['C2_pass']}, both {o['both_pass']}; rho_min/max median {o['rho_min_over_max_median']:+.3f}, "
              f"negative fraction median {o['neg_frac_median']:.3f}; C2 rms median {o['C2_rms_median']:.3f}; fitted mu median {o['mu_median']:.3f}/Mpc"
              + (f"; switch inside r_ta {o['n_reached']} (r_s/r_ta {o['rs_over_rta_median']:.3f}), flat zone all negative {o['flat_all_negative']}" if kind == "ushape" else ""))
    save()
for ft in FEET:
    u = [RES["layouts"][k] for k in RES["layouts"] if k.startswith(f"ushape|{ft}|")]
    n, nr = sum(x["n"] for x in u), sum(x["n_reached"] for x in u)
    c1_every = nr > 0 and sum(x["flat_all_negative"] for x in u) == nr; c2_maj = sum(x["C2_pass"] for x in u) < n / 2
    allp = sum(x["both_pass"] for x in u) == n
    w = "U-SHAPE IS NOT A HELD STATE" if (c1_every or c2_maj) else ("U-SHAPE IS A HELD STATE" if allp else "NOT DECIDED")
    conds_ = [c for c, b in (("C1 carrier positivity (flat zone)", c1_every), ("C2 held relation", c2_maj)) if b]
    rec = [RES["layouts"][k] for k in RES["layouts"] if k.startswith(f"record|{ft}|")]
    rn = sum(x["n"] for x in rec); rc1 = sum(x["C1_pass"] for x in rec); rc2 = sum(x["C2_pass"] for x in rec); rb = sum(x["both_pass"] for x in rec)
    wr = ("RECORD LAYOUT IS NOT A HELD STATE" if (rc1 < rn / 2 or rc2 < rn / 2) else ("RECORD LAYOUT IS A HELD STATE" if rb == rn else "NOT DECIDED"))
    mu_ = [RES["layouts"][k] for k in RES["layouts"] if k.startswith(f"MUTATE_noswitch|{ft}|")]
    chk(f"MUTATE_noswitch_bites|{ft}", sum(x["C1_pass"] for x in mu_) != sum(x["C1_pass"] for x in u), mutate_C1=sum(x["C1_pass"] for x in mu_), ushape_C1=sum(x["C1_pass"] for x in u))
    RES["words"][ft] = dict(ushape=w, ushape_conditions=conds_, record=wr, record_counts=dict(n=rn, C1=rc1, C2=rc2, both=rb))
    P(f"WORD [{ft}] {w} {conds_}; control: {wr} (n {rn}, C1 {rc1}, C2 {rc2}, both {rb})")
P(f"\nFDP1 A2 done ({time.time() - T0:.0f} s, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB).")
save()
sys.exit(0 if all(c["ok"] for c in RES["checks"].values()) else 1)
