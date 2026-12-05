#!/usr/bin/env python3
"""XF2 known answers (FROZEN_CRITERIA.md e301144cbb section 7; DEPARTURES.md D1, D2), before any grid number.

  KA1  XF1's own code (copy xf1_hydro_ka1.py, output folder only changed) rerun on two XF1 rows: snapshots against XF1's
       committed parts/<tag>/snap_04.npz, and a Gauss swept fraction from them
  KA3  (a) isolated Plummer sphere and point mass: static solve vs the law; (b) hosted point mass: nonlinear static charge
       in a far shell vs XF1's linear static start (FVForces.static_start); (c) isolated disc in-plane rotation curve at
       5 R_d vs the algebraic law on the in-plane g_N; (d) the hosted and isolated static boosts at 5 R_d per cell
  KA4  planted tracer ring, every force off: centroid speed vs w (from the hydro run's done.json); the planted hedgehog
       with every force off: f(t) (information)
  KA2 is graded from the C1 runs by xf2_grade.py.
  python3 -B xf2_ka.py -> xf2_ka.out, xf2_ka.json
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import os, sys, json, math
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, HERE)
import xf2_kernel as K                                                         # noqa: E402
import xf1_field as XF                                                         # noqa: E402  (unchanged copy of XF1's)

L = []; RES = dict(criteria="e301144cbb", departures=["D1", "D2", "D3", "D4"], note="POST HOC, information only; adopts nothing")
def P(s=""): print(s, flush=True); L.append(str(s))
P("XF2 known answers. POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.")
CJ = json.load(open(os.path.join(HERE, "xf2_cells.json"))); FOOTS = ("canonical", "alt")

# ------------------------------------------------------------------ KA1
P("\n=== KA1: XF1's own code rerun on two XF1 rows (copy; output folder only changed, xf1_hydro_ka1.diff) ===")
XF1P = os.path.join(REPO, "closure_2026_11_08", "XF1_moving_host_field", "parts")
REC = {"B1_canonical_r0_V1_transmit_hedgehog_coarse_d10": dict(eps=3.505e-4, swept=0.9998, rr=1.0),
       "B2_canonical_r6_V1_transmit_hedgehog_coarse_d10": dict(eps=1.512e-3, swept=0.9998, rr=1.0)}
ka1 = {}
for tag, rec in REC.items():
    a = np.load(os.path.join(HERE, "work", "xf1_parts", tag, "snap_04.npz")); b = np.load(os.path.join(XF1P, tag, "snap_04.npz"))
    st = np.load(os.path.join(XF1P, tag, "static.npz"))
    rel = {k: float(np.max(np.abs(a[k] - b[k])) / max(float(np.max(np.abs(b[k]))), 1e-300)) for k in ("q", "u", "v", "s")}
    o = K.Ops(a["re"], a["te"]); par = json.loads(str(a["par"])); rr = float(par["r_read_code"][0])
    dq_end = (a["q"] - 1.0) + a["s"]; dq0 = st["s"]
    q_end = K.q_enclosed(o, dq_end.ravel(), np.zeros(o.NT), [rr])[0]; q0 = K.q_enclosed(o, dq0.ravel(), np.zeros(o.NT), [rr])[0]
    swept = 1 - q_end / q0
    ok = max(rel.values()) <= 1e-9 and swept >= 0.998 and abs(swept - rec["swept"]) <= 1e-3
    ka1[tag] = dict(max_rel_diff=rel, gauss_swept=swept, recorded=rec, ok=bool(ok))
    P(f"  {tag}: max rel diff vs XF1's committed snap_04 {rel}; Gauss swept fraction inside r = {rr:g} a: {swept:.5f} (XF1 recorded {rec['swept']}) -> {'PASS' if ok else 'FAIL'}")
RES["KA1"] = dict(rows=ka1, ok=all(v["ok"] for v in ka1.values()))

# ------------------------------------------------------------------ KA3
def grid(c, res="A", rout=None):
    dln, NT = {"A": (0.05, 80), "B": (0.075, 54)}[res]; ro = c["r_out"] if rout is None else rout
    NR = int(round(math.log(ro / c["r_in"]) / dln)); return K.Ops(c["r_in"] * np.exp(dln * np.arange(NR + 1)), np.linspace(0, np.pi, NT + 1))
def law(gN, a0): return 0.5 * gN * (1 + np.sqrt(1 + 4 * a0 / gN))
P("\n=== KA3 (a): isolated (x_e = 0) static solve vs the law g = (g_N/2)(1 + sqrt(1 + 4 a0/g_N)), sphere average, line 1 % ===")
ka3a = {}
for f in FOOTS:
    c = CJ["cells"][f]["M1e+10_w250"]; o = grid(c); nl = K.Nonlinear(o, c["a0_code"], 0.0); rr = np.array(list(c["r_read"].values()))
    a_ = c["Rd_over_RA"]
    for body in ("plummer", "point"):
        if body == "point":
            sig = np.zeros(o.n); fin = np.full(o.NT, 0.5 / o.re[0] ** 2); mfr = lambda r: np.ones_like(r)
        else:
            rc = o.rc[:, None] * np.ones((1, o.NT)); sig = (1.5 / a_ ** 3 * (1 + (rc / a_) ** 2) ** -2.5).ravel()
            mfr = lambda r: (r / a_) ** 3 / (1 + (r / a_) ** 2) ** 1.5
            fin = np.full(o.NT, 0.5 * mfr(o.re[0]) / o.re[0] ** 2)
        u, kdq, dF0, info = K.static_solve(o, nl, sig, fin)
        Q = K.q_enclosed(o, kdq, dF0, rr)
        # g_N on the sphere from the discrete source (Gauss): the body's enclosed flux
        shell = 2 * np.pi * (sig.reshape(o.NR, o.NT) * o.vol).sum(1); Mb_enc = 2 * np.pi * np.sum(fin * o.AR[0]) + np.concatenate([[0.0], np.cumsum(shell)])
        gN = np.interp(np.log(rr), np.log(o.re), Mb_enc) / (4 * np.pi * rr ** 2)
        g = gN + Q / (4 * np.pi * rr ** 2); ratio = g / law(gN, c["a0_code"])
        ok = bool(np.max(np.abs(ratio - 1)) <= 0.01)
        ka3a[f"{f}|{body}"] = dict(ratio=dict(zip(c["r_read"], ratio.tolist())), newton=info["newton_it"], res=info["res"], ok=ok)
        P(f"  [{f}] {body:7s}: g/law at {list(c['r_read'])} = {np.round(ratio, 5).tolist()} (Newton {info['newton_it']}, res {info['res']:.1e}) -> {'PASS' if ok else 'FAIL'}")
RES["KA3a"] = dict(rows=ka3a, ok=all(v["ok"] for v in ka3a.values()))

P("\n=== KA3 (b) [D4; the D2 and D3 versions FAILED, see DEPARTURES.md]: the kernel's linear limit ===")
P("    (i) Jacobian at grad u = 0 vs XF1's FVPoisson D operator (line 1e-9 rel); (ii) weak point mass (f_in x 1e-6): nonlinear vs XF1 linear phi_t")
P("    radial gradient on the rings 1, 3, 10, 30 R_A (line 1 %, max over angles); (iii) reported: full mass, A_h reversed (D3 comparison)")
ka3b = {}
for f in FOOTS:
    c = CJ["cells"][f]["M1e+10_w250"]; o = grid(c, rout=300.0); nl = K.Nonlinear(o, c["a0_code"], c["x_e"])
    Pd = XF.FVPoisson(XF.Grid(o.re, o.te), 1 / (1 + c["x_e"]) ** 2, 1 / (1 + c["x_e"]))
    Jd = nl.jac(np.zeros(o.n)); jrel = float(abs(Jd - Pd.A).max() / abs(Pd.A).max())
    FV = XF.FVForces(XF.Grid(o.re, o.te), c["x_e"], c["kappa_q"])
    eps = 1e-6; fin = np.full(o.NT, eps * 0.5 / o.re[0] ** 2)
    u, kdq, dF0, info = K.static_solve(o, nl, np.zeros(o.n), fin)
    _, phit = FV.static_start(np.zeros((o.NR, o.NT)), eps * 0.5 / o.re[0] ** 2)
    gn, _ = o.centroid_grad(u); gl, _ = o.centroid_grad(phit.ravel())
    devs = {}
    for r_ in (1.0, 3.0, 10.0, 30.0):
        i = int(np.argmin(np.abs(o.rc - r_))); devs[f"{r_:g}RA"] = float(np.max(np.abs(gn[i] / gl[i] - 1)))
    ok = jrel <= 1e-9 and max(devs.values()) <= 0.01
    # (iii) full mass, A_h along +z and reversed: ratios on the axes at the ring nearest 90 R_A
    sw = {}
    for sgn in (1.0, -1.0):
        nl2 = K.Nonlinear(o, c["a0_code"], sgn * c["x_e"]); u2, _, _, _ = K.static_solve(o, nl2, np.zeros(o.n), np.full(o.NT, 0.5 / o.re[0] ** 2))
        _, pt2 = FV.static_start(np.zeros((o.NR, o.NT)), 0.5 / o.re[0] ** 2)
        g2, _ = o.centroid_grad(u2); gl2, _ = o.centroid_grad(pt2.ravel()); i = int(np.argmin(np.abs(o.rc - 90.0)))
        sw["+z" if sgn > 0 else "-z"] = dict(up=float(g2[i, 0] / gl2[i, 0]), eq=float(g2[i, o.NT // 2] / gl2[i, o.NT // 2]), down=float(g2[i, -1] / gl2[i, -1]))
    ka3b[f] = dict(jac_rel=jrel, weak_max_dev=devs, gN_over_gext_rin=eps * 0.5 / o.re[0] ** 2 / (c["x_e"] * c["a0_code"]), ok=bool(ok), reversed_Ah=sw,
                   first_runs=dict(D2_shell_ratio={"canonical": 0.4250, "alt": 0.4207}[f], D3_axis_up_eq_down={"canonical": [1.0961, 1.0007, 0.8547], "alt": [1.0982, 1.0005, 0.8523]}[f], word="FAIL"))
    P(f"  [{f}] (i) Jacobian vs XF1 D operator: max rel {jrel:.2e}; (ii) weak mass (g_N/g_ext at r_in {ka3b[f]['gN_over_gext_rin']:.1e}): max |g_nl/g_lin - 1| {devs} -> {'PASS' if ok else 'FAIL'}")
    P(f"       (iii) full mass at 90 R_A, A_h +z: up {sw['+z']['up']:.4f} eq {sw['+z']['eq']:.4f} down {sw['+z']['down']:.4f}; A_h -z: up {sw['-z']['up']:.4f} eq {sw['-z']['eq']:.4f} down {sw['-z']['down']:.4f}")
RES["KA3b"] = dict(rows=ka3b, ok=all(v["ok"] for v in ka3b.values()))

P("\n=== KA3 (c): isolated disc, in-plane rotation curve of the static solve at 5 R_d vs the algebraic law on the in-plane g_N, line 5 % ===")
P("=== KA3 (d): the static boost g/g_N at 5 R_d, hosted (x_e of the group) and isolated, per cell (reported) ===")
ka3c = {}; ka3d = {}
def inplane(o, field, r):
    gr, _ = o.centroid_grad(field); j = [o.NT // 2 - 1, o.NT // 2]
    return float(np.interp(math.log(r), np.log(o.rc), gr[:, j].mean(1)))
for f in FOOTS:
    for k, c in CJ["cells"][f].items():
        o = grid(c); Rd = c["Rd_over_RA"]; r5 = c["r_read"]["5Rd"]
        sig, fin, _ = K.disc_source(o, Rd, 0.15 * Rd)
        phib = o.poisson(sig + o.inner_source(fin)); gNp = inplane(o, phib, r5)
        out = {}
        for xe, lab in ((0.0, "isolated"), (c["x_e"], "hosted")):
            nl = K.Nonlinear(o, c["a0_code"], xe); u, kdq, dF0, info = K.static_solve(o, nl, sig, fin)
            gp = inplane(o, u, r5)
            Q = K.q_enclosed(o, kdq, dF0, [r5])[0]
            shell = 2 * np.pi * (sig.reshape(o.NR, o.NT) * o.vol).sum(1); Mb_enc = 2 * np.pi * np.sum(fin * o.AR[0]) + np.concatenate([[0.0], np.cumsum(shell)])
            gNs = float(np.interp(math.log(r5), np.log(o.re), Mb_enc)) / (4 * np.pi * r5 ** 2)
            out[lab] = dict(inplane_boost=gp / gNp, sphere_boost=(gNs + Q / (4 * np.pi * r5 ** 2)) / gNs, newton=info["newton_it"])
        lawb = law(gNp, c["a0_code"]) / gNp; rc_ratio = math.sqrt(out["isolated"]["inplane_boost"] / lawb)
        ok = abs(rc_ratio - 1) <= 0.05
        ka3c[f"{f}|{k}"] = dict(V_static_over_V_law=rc_ratio, law_boost=lawb, ok=bool(ok))
        ka3d[f"{f}|{k}"] = dict(gpar=c["gpar"], law_boost_inplane=lawb, **{f"{lab}_{q_}": out[lab][q_] for lab in out for q_ in ("inplane_boost", "sphere_boost")})
        P(f"  [{f}] {k:12s} gpar {c['gpar']:.3f}: in-plane at 5 R_d: law boost {lawb:.3f}; static isolated {out['isolated']['inplane_boost']:.3f} "
          f"(V/V_law {rc_ratio:.4f} -> {'PASS' if ok else 'FAIL'}); hosted {out['hosted']['inplane_boost']:.3f}; sphere: isolated {out['isolated']['sphere_boost']:.3f}, hosted {out['hosted']['sphere_boost']:.3f}")
RES["KA3c"] = dict(rows=ka3c, ok=all(v["ok"] for v in ka3c.values())); RES["KA3d"] = ka3d

# ------------------------------------------------------------------ KA4
P("\n=== KA4: every force off; planted tracer ring (D1): centroid speed vs w, line 2 %; planted hedgehog f(t) (information) ===")
d = json.load(open(os.path.join(HERE, "work", "parts", "M1e+10_w250_canonical_RING_A_NOGRAV_t15", "done.json")))
t = np.array([x["t"] for x in d["ts"]]); zc = np.array([x["zc"] for x in d["ts"]])
sl = np.polyfit(t, zc, 1)[0]; ok4 = abs(-sl - 1) <= 0.02
P(f"  ring centroid: z from {zc[0]:.3f} to {zc[-1]:.3f} over t 0-{t[-1]:.1f}; fitted speed {-sl:.4f} w (line |speed - 1| <= 0.02) -> {'PASS' if ok4 else 'FAIL'}")
h = json.load(open(os.path.join(HERE, "work", "parts", "M1e+10_w250_canonical_H_A_NOGRAV_t100", "done.json")))
keys = h["readout_keys"]; th = [x["t"] for x in h["ts"]]
for tt in (0, 10, 20, 40, 60, 100):
    i = int(np.argmin(np.abs(np.array(th) - tt))); P(f"  planted hedgehog, forces off, t {th[i]:6.1f}: f {dict(zip(keys, np.round(h['ts'][i]['f'], 4).tolist()))}")
RES["KA4"] = dict(ring_speed=-sl, ok=bool(ok4), hedgehog_f=[dict(t=x["t"], f=x["f"]) for x in h["ts"][::20]])

ok_all = RES["KA1"]["ok"] and RES["KA3a"]["ok"] and RES["KA3b"]["ok"] and RES["KA3c"]["ok"] and RES["KA4"]["ok"]
RES["all_ok"] = bool(ok_all)
P(f"\nKA1 {RES['KA1']['ok']}, KA3a {RES['KA3a']['ok']}, KA3b {RES['KA3b']['ok']}, KA3c {RES['KA3c']['ok']}, KA4 {RES['KA4']['ok']} -> "
  f"{'ALL PASS (KA2 is graded from the C1 runs)' if ok_all else 'A KNOWN ANSWER FAILED: the lane stops before any grid number'}")
P("POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, "xf2_ka.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "xf2_ka.out"), "w").write("\n".join(L) + "\n")
