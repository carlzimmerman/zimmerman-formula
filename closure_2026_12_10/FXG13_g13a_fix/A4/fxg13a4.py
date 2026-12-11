#!/usr/bin/env python3
"""FXG13 A4 (FROZEN_CRITERIA.md, committed alone first): can a transient of action (A) hold U-shape's inward layout at
z = 0? 1-D spherical Lagrangian cold shells with a_c = g + S_x, S_x = -(K/m) rho_x (FDP1 A1), carrier from FDP1 A2's split,
gas held at the chain's z = 0 profile, the record's EdS point-seed secondary-infall history. ZN4's chain via OTA1's
driver, read-only (FDP1 A2's dump wrapper, which returns the record's layout unchanged).
    nice -n 15 python3 -I -B fxg13a4.py [MUTATE]  -> fxg13a4.json / .out (MUTATE -> fxg13a4_MUTATE.*)
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import json, math, os, sys, time, resource
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = "MUTATE" in sys.argv[1:]; SUF = "_MUTATE" if MUT else ""
T0W = time.time(); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
RES = dict(lane="FXG13 A4", criteria="0c9cbf6287", mutate_run=MUT, checks={}, runs={}, words={},
           note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
def save():
    RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30; RES["wall_s"] = time.time() - T0W
    json.dump(RES, open(os.path.join(HERE, f"fxg13a4{SUF}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"fxg13a4{SUF}.out"), "w").write("\n".join(OUT) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(ok=bool(ok), **kw); P(f"  CHECK {name}: {'PASS' if ok else 'FAIL'} {kw}")
FEET = ("canonical", "alt"); A0SI = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
GSI = 6.6743e-11; MPC = 3.0856775814913673e22; MSUN = 1.98847e30; GYR = 3.15576e16
G = GSI * MSUN * GYR ** 2 / MPC ** 3                      # Mpc^3 Msun^-1 Gyr^-2
A0 = {k: v * GYR ** 2 / MPC for k, v in A0SI.items()}      # Mpc Gyr^-2
KK = 4 * math.pi * G
RB = (1.42, 3.0)
P(f"FXG13 A4{' MUTATE' if MUT else ''}: transient cold shells in the held gas well. Adopts nothing; changes no gate word.")

# ---------------------------------------------------------------- ZN4's chain via OTA1's driver: per-cluster profiles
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
P(f"  chain run {time.time() - t:.0f} s: {len(ST)} cluster profiles")
for ft in FEET:
    chk(f"K0_chain_base_unchanged|{ft}", abs(R["footings"][ft]["mean"] - 0.0129) <= 1e-4, xcop_mean=R["footings"][ft]["mean"])

def mph(x): x = np.asarray(x, float); return np.sqrt(0.25 + x * x) - 0.5
def prof(c):
    """cluster in Mpc / Msun: baryons, record layout, U-shape and record targets at 1.42 / 3.0 Mpc"""
    r = np.array(c["r"]) / MPC; Mb = np.array(c["Mb"]) / MSUN; Nr = np.array(c["Nrec"]) / MSUN
    rta = c["rta"] / MPC; Mbt = c["Mbt"] / MSUN; Ct = c["MT"] / MSUN; a0 = A0[c["foot"]]; rM = math.sqrt(G * Mbt / a0)
    CS = lambda R_: min(Mbt * float(mph(min(R_, rta) / rM)), Ct)
    Cr = lambda R_: float(np.interp(math.log(R_), np.log(r), Nr)) if R_ >= r[0] else float(Nr[0] * (R_ / r[0]) ** 3)
    xs = math.sqrt((Ct / Mbt + 0.5) ** 2 - 0.25); return dict(r=r, Mb=Mb, Nr=Nr, rta=rta, Mbt=Mbt, Ct=Ct, a0=a0, rM=rM, foot=c["foot"],
        T=[CS(R_) / Ct for R_ in RB], Rec=[Cr(R_) / Ct for R_ in RB], rs=xs * rM)

# ---------------------------------------------------------------- the integrator
NS = 1500; Q0 = 0.02; ETA = 0.02; NB = 80
def run(p, mu=None, stalled=False, gasfree=False, flip=False, nmax=400000, keep=False):
    rta, Ct = p["rta"], p["Ct"]; lr = np.log(p["r"])
    if gasfree:
        Mbf = lambda rr: np.zeros_like(rr); Ctot = Ct + p["Mbt"]
        corec = lambda rr: Q0 * Ctot * np.ones_like(rr)
    else:
        Mbf = lambda rr: np.where(rr >= p["r"][0], np.interp(np.log(np.maximum(rr, 1e-30)), lr, p["Mb"]), p["Mb"][0] * (rr / p["r"][0]) ** 3)
        Ctot = Ct
        Cr = lambda rr: np.where(rr >= p["r"][0], np.interp(np.log(np.maximum(rr, 1e-30)), lr, p["Nr"]), p["Nr"][0] * (rr / p["r"][0]) ** 3)
        corec = lambda rr: np.minimum(Cr(rr), Q0 * Ctot)
    Mtot_ta = (0.0 if gasfree else p["Mbt"]) + Ctot
    t0 = math.pi * math.sqrt(rta ** 3 / (8 * G * Mtot_ta))
    q = Q0 + (np.arange(NS) + 0.5) * (1 - Q0) / NS; dq = (1 - Q0) * Ctot / NS
    rq = rta * q ** (4 / 3); tq = t0 * q ** 1.5 * (0.5 if stalled else 1.0)
    r = rq.copy(); v = np.zeros(NS); peri = np.zeros(NS, bool); rfl = 0.01 * rta
    edges = np.geomspace(0.01 * rta, 1.5 * rta, NB + 1); cen = np.sqrt(edges[1:] * edges[:-1])
    def acc(r, act):
        re = np.maximum(r, rfl); o = np.argsort(r);   # D1: true-r order (ties at the floor flipped the enclosed mass)
        cs = np.empty(NS); cs[o] = np.cumsum(np.full(NS, dq)) - 0.5 * dq
        Menc = Mbf(re) + corec(re) + cs; a = -G * Menc / re ** 2
        if mu is not None:
            C = corec(edges) + np.searchsorted(np.sort(r), edges) * dq; Mbe = Mbf(edges)
            u = G * (Mbe + C) / (edges ** 2 * p["a0"]); y = u ** 2 / (u + 1); Mrho = edges ** 2 * p["a0"] * y / G - Mbe
            k = np.ones(5) / 5; Ms = np.convolve(np.pad(Mrho, 2, mode="edge"), k, "valid")
            rho = np.diff(Ms) / np.diff(edges) / (4 * math.pi * cen ** 2); rho = np.convolve(np.pad(rho, 2, mode="edge"), k, "valid")
            rx = np.gradient(rho, cen); Sx = -(KK / mu ** 2) * rx * (-1.0 if flip else 1.0)
            inr = (r > cen[0]) & (r < cen[-1]); a = a + np.where(inr, np.interp(r, cen, Sx), 0.0)
        a[~act] = 0.0; return a, Menc, re
    t = float(tq.min()); act = tq <= t; a, Menc, re = acc(r, act); n = 0; ok = True
    hist_t, hist_c = [], []
    while t < t0 and n < nmax:
        dt = ETA * float(np.min(np.minimum(np.sqrt(re[act] ** 3 / (G * Menc[act])), re[act] / np.maximum(np.abs(v[act]), 1e-30)))) if act.any() else t0   # D1: Courant limit added
        nxt = tq[tq > t]; dt = min(dt, t0 - t, (float(nxt.min()) - t) if nxt.size else dt)
        dt = max(dt, 1e-7 * t0)
        v[act] += 0.5 * dt * a[act]; r[act] += dt * v[act]
        neg = r < 0; r[neg] = -r[neg]; v[neg] = -v[neg]; peri |= neg
        t += dt; act = tq <= t * (1 + 1e-12)
        vold = v.copy(); a, Menc, re = acc(r, act); v[act] += 0.5 * dt * a[act]
        peri |= act & (vold < 0) & (v >= 0) & (r < rq)
        n += 1
        if t >= 0.5 * t0 and (n % 5 == 0 or t >= t0):
            hist_t.append(t); hist_c.append([(float(corec(np.array([R_]))[0]) + np.sum(r < R_) * dq) / Ctot for R_ in RB])
        if not np.all(np.isfinite(r)) or r.max() > 3 * rta: ok = False; break
    fin = [(float(corec(np.array([R_]))[0]) + np.sum(r < R_) * dq) / Ctot for R_ in RB]
    tot = (float(corec(np.array([10 * rta]))[0]) + NS * dq) / Ctot
    rsp = float(r[peri].max() / rta) if peri.any() else float("nan")
    ht = np.array(hist_t); hc = np.array(hist_c) if hist_c else np.zeros((0, 2))
    p90 = float(np.percentile(r[peri] / rta, 90)) if peri.any() else float("nan")
    fail = None
    if not ok:
        k = int(np.argmax(np.where(np.isfinite(r), r, np.inf))); fail = dict(t_over_t0=t / t0, q=float(q[k]), rq_over_rta=float(rq[k] / rta), v_kms=float(v[k] * MPC / GYR / 1e3))
    return dict(ok=bool(ok and t >= t0 * (1 - 1e-9)), steps=n, t0_Gyr=t0, frac=fin, charge_total=tot, rsp_over_rta=rsp, rsp_p90=p90, ht=ht, hc=hc, fail=fail)

def span(o, T):
    ht, hc = o["ht"], o["hc"]
    if ht.size < 2: return 0.0
    m = (hc[:, 0] >= T[0]) & (hc[:, 1] >= T[1]); dt = np.diff(np.concatenate([[0.5 * o["t0_Gyr"]], ht]))
    return float(np.sum(dt[m]))

# ---------------------------------------------------------------- K1: one shell on a point mass
def k1():
    M = 1e15; r0 = 5.0; tc = math.pi * math.sqrt(r0 ** 3 / (8 * G * M)); r_, v_, t_ = r0, 0.0, 0.0
    while r_ > 0:
        dt = 1e-4 * math.sqrt(max(r_, 1e-3) ** 3 / (G * M)); a_ = -G * M / r_ ** 2; v_ += 0.5 * dt * a_; r_ += dt * v_
        if r_ <= 0: t_ += dt * (r_ - dt * v_) / (-dt * v_) if v_ else dt; break
        a_ = -G * M / r_ ** 2; v_ += 0.5 * dt * a_; t_ += dt
    return t_ / tc - 1
e1 = k1(); chk("K1_point_mass_collapse_time", abs(e1) <= 1e-3, rel_err=e1)

# ---------------------------------------------------------------- clusters
PR = {}
for ft in FEET:
    ks = sorted([c for c in ST if c["foot"] == ft and not c["xcop"]], key=lambda c: c["Mbt"])
    sel = [ks[min(len(ks) - 1, int(round(qq * (len(ks) - 1))))] for qq in (0.1, 0.3, 0.5, 0.7, 0.9)]
    PR[ft] = dict(kids=[prof(c) for c in sel], xcop=[prof(c) for c in ST if c["foot"] == ft and c["xcop"]])
    for j, p in enumerate(PR[ft]["kids"]):
        P(f"  [{ft}] KiDS q{(0.1, 0.3, 0.5, 0.7, 0.9)[j]}: M_b,t {p['Mbt']:.3e}, r_ta {p['rta']:.2f} Mpc, C_tot/M_b,t {p['Ct'] / p['Mbt']:.2f}, "
          f"r_s {p['rs']:.2f} Mpc; target T {p['T'][0]:.3f} / {p['T'][1]:.3f}, record {p['Rec'][0]:.3f} / {p['Rec'][1]:.3f}, lift {p['T'][0] - p['Rec'][0]:+.3f} / {p['T'][1] - p['Rec'][1]:+.3f}")

# K3: gas-free collisionless history, splashback
o3 = run(PR["canonical"]["kids"][2], None, gasfree=True)
chk("K3_splashback_0.364", o3["ok"] and abs(o3["rsp_over_rta"] / 0.364 - 1) <= 0.10, rsp_over_rta=o3["rsp_over_rta"], steps=o3["steps"])
RES["K3"] = dict(rsp_over_rta=o3["rsp_over_rta"], frac=o3["frac"])
# D2 (information, in no word): K3's outermost-shell statistic against the shell count, and the 90th percentile
if not MUT:
    _NS0 = NS; RES["K3_convergence"] = {}
    for ns in (1500, 3000, 6000):
        NS = ns; _o = run(PR["canonical"]["kids"][2], None, gasfree=True, keep=True); NS = _NS0
        RES["K3_convergence"][ns] = dict(rsp_max=_o["rsp_over_rta"], rsp_p90=_o["rsp_p90"], frac=_o["frac"])
        P(f"  K3 convergence NS {ns}: outermost post-pericentre shell {_o['rsp_over_rta']:.3f} r_ta, 90th percentile {_o['rsp_p90']:.3f}")
save()

MUS = (None, 3.0, 1.0, 0.3)
mname = lambda m: "inf" if m is None else f"{m:g}"
if not MUT:
    for ft in FEET:
        for grp in ("kids", "xcop"):
            for j, p in enumerate(PR[ft][grp]):
                for mu in MUS + (("stalled", 10.0) if grp == "kids" else ()):   # D2: mu = 10 per Mpc, information only
                    st = mu == "stalled"; o = run(p, None if st else mu, stalled=st)
                    key = f"{ft}|{grp}{j}|{'stalled' if st else 'mu' + mname(mu)}"
                    reach = o["ok"] and o["frac"][0] >= p["T"][0] and o["frac"][1] >= p["T"][1]
                    rec = dict(ok=o["ok"], steps=o["steps"], t0_Gyr=o["t0_Gyr"], frac=o["frac"], T=p["T"], Rec=p["Rec"],
                               lift=[o["frac"][i] - p["Rec"][i] for i in (0, 1)], need=[p["T"][i] - p["Rec"][i] for i in (0, 1)],
                               reach=bool(reach), span_Gyr=span(o, p["T"]), charge_err=o["charge_total"] - 1, rsp_over_rta=o["rsp_over_rta"], fail=o["fail"])
                    RES["runs"][key] = rec
                    P(f"  {key}: ok {o['ok']} steps {o['steps']} t0 {o['t0_Gyr']:.2f} Gyr; C(<1.42, 3.0)/C_tot {o['frac'][0]:.3f} / {o['frac'][1]:.3f} "
                      f"(U-shape {p['T'][0]:.3f} / {p['T'][1]:.3f}; record {p['Rec'][0]:.3f} / {p['Rec'][1]:.3f}); lift {rec['lift'][0]:+.3f} / {rec['lift'][1]:+.3f} "
                      f"vs need {rec['need'][0]:+.3f} / {rec['need'][1]:+.3f}; reach {reach}, span {rec['span_Gyr']:.2f} Gyr" + (f"; INVALID {o['fail']}" if o['fail'] else ""))
                save()
    chk("K2_charge_conserved", all(abs(v["charge_err"]) <= 1e-12 for v in RES["runs"].values()), max_err=max(abs(v["charge_err"]) for v in RES["runs"].values()))
    for ft in FEET:
        valid_all = True; reach_mu = []; best = None
        for mu in MUS:
            ks = [RES["runs"][f"{ft}|kids{j}|mu{mname(mu)}"] for j in range(5)]
            valid_all &= all(k["ok"] for k in ks)
            nr = sum(k["reach"] for k in ks)
            if nr >= 3 and all(k["ok"] for k in ks): reach_mu.append(mname(mu))
            ml = [float(np.median([k["lift"][i] for k in ks])) for i in (0, 1)]
            if best is None or ml[0] > best[1][0]: best = (mname(mu), ml)
        need = [float(np.median([RES["runs"][f"{ft}|kids{j}|muinf"]["need"][i] for j in range(5)])) for i in (0, 1)]
        w = "TRANSIENT REACHES U-SHAPE" if reach_mu else ("FALLS SHORT" if valid_all else "NOT DECIDED")
        stl = [RES["runs"][f"{ft}|kids{j}|stalled"] for j in range(5)]
        RES["words"][ft] = dict(word=w, reach_mu=reach_mu, best_mu=best[0], best_lift_median=best[1], need_median=need,
                                short_by=[need[i] - best[1][i] for i in (0, 1)],
                                stalled_reach=sum(s["reach"] for s in stl), stalled_lift_median=[float(np.median([s["lift"][i] for s in stl])) for i in (0, 1)],
                                spans_Gyr_max=max(RES["runs"][k]["span_Gyr"] for k in RES["runs"] if k.startswith(ft + "|kids")))
        P(f"WORD [{ft}] {w}: best mu {best[0]} lift (median of 5) {best[1][0]:+.3f} / {best[1][1]:+.3f} vs needed {need[0]:+.3f} / {need[1]:+.3f}; "
          f"short by {need[0] - best[1][0]:.3f} / {need[1] - best[1][1]:.3f}; stalled bracket reaches {RES['words'][ft]['stalled_reach']} of 5")
    save()
else:
    for ft in FEET:
        p = PR[ft]["kids"][2]; a = run(p, 1.0); b = run(p, 1.0, flip=True); d = b["frac"][0] - a["frac"][0]
        chk(f"MUTATE_flip_push_bites|{ft}", abs(d) > 0.01, base=a["frac"], flipped=b["frac"], delta_1p42=d)
        RES["runs"][f"{ft}|median|mu1"] = dict(frac=a["frac"], ok=a["ok"]); RES["runs"][f"{ft}|median|mu1_flipped"] = dict(frac=b["frac"], ok=b["ok"])
P(f"\nFXG13 A4 done ({time.time() - T0W:.0f} s, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB).")
save()
sys.exit(0 if all(c["ok"] for c in RES["checks"].values()) else 1)
