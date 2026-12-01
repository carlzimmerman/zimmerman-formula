#!/usr/bin/env python3
"""XFI1 grade (FROZEN_CRITERIA.md + AMENDMENTS.md A1): readouts, per-cell words, footing verdicts, known answers, twins.
  python3 xfi1_grade.py -> xfi1.out / xfi1.json
Footings never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, json, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import xfi1_readout as X  # noqa: E402
C = json.load(open(os.path.join(HERE, "xfi1_cells.json"))); OUT = []; J = dict(lane="XFI1", footings={})
def P(s=""): OUT.append(s); print(s)
RR = [2.878, 5.755, 8.633]


def run(tag):
    d = os.path.join(HERE, "parts", tag)
    snaps = sorted(glob.glob(os.path.join(d, "snap_*.npz")))
    if not os.path.exists(os.path.join(d, "done.json")) or len(snaps) < 5:
        return None
    done = json.load(open(os.path.join(d, "done.json")))
    series = []
    for s in snaps:
        par, t, o = X.readout(s, RR); series.append((t, o))
    fin = series[-1][1]
    Ds = np.array([[o["D"] for o in oo] for _, oo in series]); Rs = np.array([[o["R"] for o in oo] for _, oo in series])
    steady = float(np.max(Ds.max(axis=0) - Ds.min(axis=0)))
    if steady > 0.01:                                  # NOT STEADY: graded on the envelope end that retains most phantom
        D = Ds.max(axis=0); R = Rs.max(axis=0)
    else:
        D = Ds[-1]; R = Rs[-1]
    # capped faces at r >= 1 a in the graded snapshots (A1d), and the run's all-face maximum
    z = np.load(snaps[-1]); g = X.XF.Grid(z["re"], z["te"]); mp = X.XF.Multipole(g); PL = X.cell_legendre(z["te"])
    capped_out = 0
    for s in snaps:
        z = np.load(s); dq = z["q"] - 1 + z["s"]; mom = mp.moments(dq * g.dV, Pl=PL)
        ar, at = mp.accel(mom, g.rc, g.re, g.tc, extra_point=float(z["core"]))
        x = np.hypot(ar, at) * float(z["kq"]) / (4 * np.pi) / float(z["a0c"])
        capped_out = max(capped_out, int(np.sum(x[g.re >= 1.0] > 0.99)))
    nfaces = int(x.size)
    f = done["forces"]
    return dict(tag=tag, D=[float(v) for v in D], R=[float(v) for v in R], S=[float(1 - v) for v in R], steady_change=steady,
                hemi=[o["D_hemi"] for o in fin], r_code=[o["r_code"] for o in fin], wall_s=done["wall_s"], steps=done["steps"],
                peak_rss_mb=done["peak_rss_mb"], capped_all_max=f.get("capped_faces_max"), capped_out_snaps=capped_out, faces=nfaces,
                q_max=float(np.load(snaps[-1])["q"].max()))


def words(D, S):
    if min(D) >= -0.03: return "KEEPS"
    if min(S) >= 0.90 and max(D) < -0.10: return "SWEPT NEWTONIAN"
    return "PARTIAL"


P("XFI1 grade: an isolated Hernquist galaxy moving through the cosmic khronon (literal wind), both footings, never pooled.")
P(open(os.path.join(HERE, "xfi1_stageA.out")).read().strip().splitlines()[-1])
ka2 = open(os.path.join(HERE, "ka_xf1", "ka_xf1.out")).read().strip(); P(ka2)
KA2 = "KA2 PASS" in ka2
walls = []
for f in ("canonical", "alt"):
    cells = C["cells"][f]; FJ = dict(cells=[], known=[], twins=[], reported=[]); J["footings"][f] = FJ
    P(f"\n=== [{f}] a0 {C['a0'][f]:.4e} ===")
    bad_cap = False; ka_ok = True
    for i, c in enumerate(cells):
        tag = f"{f}_m{c['logM']:g}_V{c['V_kms']:g}_hedgehog_coarse"; r = run(tag)
        if r is None:
            st = "STALLED (A2/A3), NOT EVALUABLE" if os.path.exists(os.path.join(HERE, "parts", tag, "state.npz")) else "MISSING"
            P(f"  logM {c['logM']:4} V {c['V_kms']:4.0f}: {st}"); FJ["cells"].append(dict(tag=tag, missing=True, logM=c["logM"], V_kms=c["V_kms"], words=st))
            if c["logM"] < 10 and c["V_kms"] in (150.0, 300.0): ka_ok = False
            continue
        walls.append(r["wall_s"]); w_ = words(r["D"], r["S"])
        if r["capped_out_snaps"] > 0.01 * r["faces"]: bad_cap = True
        r.update(logM=c["logM"], V_kms=c["V_kms"], words=w_, D_newton=[o["D_newton"] for o in c["readouts"]])
        med = run(f"{f}_m{c['logM']:g}_V{c['V_kms']:g}_hedgehog_medium")
        if med:
            dd = max(abs(a_ - b_) for a_, b_ in zip(r["D"], med["D"])); r["medium"] = dict(D=med["D"], dD=dd, words=words(med["D"], med["S"]), wall_s=med["wall_s"])
            walls.append(med["wall_s"])
            if dd > 0.02: r["words"] = "NO VERDICT (convergence)"
        FJ["cells"].append(r)
        P(f"  logM {c['logM']:4} V {c['V_kms']:4.0f}: D(2,4,6 R_d) {r['D'][0]:+.4f} {r['D'][1]:+.4f} {r['D'][2]:+.4f} | Newton {r['D_newton'][0]:+.3f} {r['D_newton'][1]:+.3f} {r['D_newton'][2]:+.3f} "
          f"| swept S {r['S'][0]:.4f} {r['S'][1]:.4f} {r['S'][2]:.4f} | steady {r['steady_change']:.1e} | cap(all max {r['capped_all_max']}, r>=a {r['capped_out_snaps']}/{r['faces']}) "
          f"| {r['wall_s']:.0f}s -> {r['words']}" + (f" | medium D {med['D'][0]:+.4f} {med['D'][1]:+.4f} {med['D'][2]:+.4f} (dD {r['medium']['dD']:.1e})" if med else ""))
        P(f"        hemispheres at 4 R_d (up/side/down D): {r['hemi'][1]['up']:+.4f} / {r['hemi'][1]['side']:+.4f} / {r['hemi'][1]['down']:+.4f}")
    # footing verdict
    six = [x for x in FJ["cells"] if not x.get("missing") and x["logM"] in (8.5, 9.0, 9.5) and x["V_kms"] in (150.0, 300.0)]
    ws = [x["words"] for x in six]
    if not KA2 or bad_cap:
        V = "NOT EVALUABLE"
    elif len(six) == 6 and all(w_ == "SWEPT NEWTONIAN" for w_ in ws): V = "ISOLATED DWARF SWEPT NEWTONIAN"
    elif len(six) == 6 and all(w_ == "KEEPS" for w_ in ws): V = "ISOLATED DWARF KEEPS ITS HALO"
    else: V = "PARTIAL"
    # known answers
    P(f"  -- known answers [{f}]")
    for lm in (8.5, 9.0, 9.5, 10.8):
        r = run(f"{f}_m{lm:g}_V150_hedgehog_coarse_NOWIND")
        if r is None:
            if lm == 10.8:                                   # A2 removed the control's cell-13 holds; A3's list re-ran it and it STALLED
                P(f"   KA1 hold logM 10.8: STALLED (A3 4 h cap; A2 had removed this hold with the control at 150 km/s): reported, not required"); continue
            P(f"   KA1 hold logM {lm}: MISSING"); ka_ok = False; continue
        ok = max(abs(v) for v in r["D"]) <= 1e-3
        # the static start's readout (rebuilt with the hydro's formula on the grid)
        c = [x for x in cells if x["logM"] == lm and x["V_kms"] == 150.0][0]
        z = np.load(sorted(glob.glob(os.path.join(HERE, "parts", r["tag"], "snap_*.npz")))[-1]); re = z["re"]; a0c = c["a0_code"]; kq = c["kappa_q"]
        gN = c["gpar"] / (re + 1) ** 2; g = 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0c)); gq = g * a0c / (a0c + g); Me = 4 * np.pi * gq * re ** 2 / kq
        s0 = (np.diff(Me) / (4 * np.pi / 3 * (re[1:] ** 3 - re[:-1] ** 3)))[:, None] * np.ones((1, len(z["te"]) - 1))
        tmp = os.path.join(HERE, "parts", "_static_tmp.npz"); np.savez(tmp, q=np.ones_like(s0), s=s0, re=re, te=z["te"], kq=kq, a0c=a0c, gpar=c["gpar"], core=float(Me[0]), t=0.0, par=json.dumps({}))
        _, _, o0 = X.readout(tmp, RR); os.remove(tmp); d0 = max(abs(o["D"]) for o in o0)
        ok0 = d0 <= 1e-4; ka_ok = ka_ok and ok and ok0
        FJ["known"].append(dict(name=f"KA1 logM {lm}", hold_D=r["D"], static_D_max=d0, pass_=bool(ok and ok0)))
        P(f"   KA1 logM {lm}: no-wind hold at t_end D {r['D'][0]:+.2e} {r['D'][1]:+.2e} {r['D'][2]:+.2e} (line 1e-3); static start max|D| {d0:.1e} (line 1e-4): {'PASS' if ok and ok0 else 'FAIL'}")
    sn3 = sorted(glob.glob(os.path.join(HERE, "parts", f"{f}_m9_V150_uniform_coarse_NOGRAV", "snap_*.npz")))
    if len(sn3) == 5:
        z = np.load(sn3[-1]); g_ = X.XF.Grid(z["re"], z["te"])
        m_ = g_.rc >= 2.5 * 0.05; dqm = float(np.max(np.abs(z["q"][m_] - 1))); ok = dqm <= 1e-2; ka_ok = ka_ok and ok
        FJ["known"].append(dict(name="KA3", max_dq=dqm, pass_=bool(ok))); P(f"   KA3 gravity and charge off: max|q - 1| (r >= 2.5 r_in) {dqm:.2e} (line 1e-2): {'PASS' if ok else 'FAIL'}")
    else: ka_ok = False; P("   KA3 MISSING")
    P(f"   KA2 (XF1 hosted row, footing-independent): {'PASS' if KA2 else 'FAIL'}")
    sn3m = sorted(glob.glob(os.path.join(HERE, "parts", f"{f}_m9_V150_uniform_medium_NOGRAV", "snap_*.npz")))
    if len(sn3m) == 5:                                          # POST HOC A4: KA3 on the medium grid, as XF1's KB3 line was applied
        z = np.load(sn3m[-1]); g_ = X.XF.Grid(z["re"], z["te"]); dqm = float(np.max(np.abs(z["q"][g_.rc >= 0.125] - 1)))
        FJ["posthoc_A4_KA3_medium"] = dqm; FJ["posthoc_A4_KA3_pass"] = bool(dqm <= 1e-2)
        P(f"   POST HOC A4: KA3 on the medium grid (XF1 KB3's convention): max|q - 1| {dqm:.2e} (line 1e-2): {'PASS' if dqm <= 1e-2 else 'FAIL'}")
    if not ka_ok: V = "NOT EVALUABLE"
    # twins
    P(f"  -- wrong twins [{f}]")
    for lm in (8.5, 9.0, 9.5, 10.8):
        r = run(f"{f}_m{lm:g}_V150_hedgehog_coarse_T1NOADVECT"); tr = [x for x in FJ["cells"] if not x.get("missing") and x["logM"] == lm and x["V_kms"] == 150.0]
        if r is None or not tr: P(f"   T1 logM {lm}: MISSING"); continue
        rem = min(r["D"]) >= -1e-3; tw = words(r["D"], r["S"]); bites = rem and tw != tr[0]["words"]
        FJ["twins"].append(dict(name=f"T1 logM {lm}", D=r["D"], words=tw, true_words=tr[0]["words"], bites=bool(bites)))
        P(f"   T1 advection off logM {lm} V 150: D {r['D'][0]:+.2e} {r['D'][1]:+.2e} {r['D'][2]:+.2e} -> {tw} (true run: {tr[0]['words']}): {'BITES' if bites else ('NO POWER' if tr[0]['words'] == 'KEEPS' else 'DOES NOT BITE')}")
    r = run(f"{f}_m9_V150_hedgehog_coarse_NOWIND_T2NOCHARGEGRAV")
    if r:
        dm = max(abs(v) for v in r["D"]); bites = dm > 1e-2
        FJ["twins"].append(dict(name="T2 logM 9.0 hold", D=r["D"], bites=bool(bites)))
        P(f"   T2 charge gravity dropped, logM 9.0 hold: D {r['D'][0]:+.3f} {r['D'][1]:+.3f} {r['D'][2]:+.3f}; fails KA1 by > 1e-2: {'BITES' if bites else 'DOES NOT BITE'}")
    # reported
    P(f"  -- reported [{f}] UNIFORM start at 150 km/s and the q_inf x 200 bracket")
    for lm in (8.5, 9.0, 9.5, 10.8):
        r = run(f"{f}_m{lm:g}_V150_uniform_coarse")
        if r: FJ["reported"].append(dict(name=f"UNIFORM logM {lm}", D=r["D"], R=r["R"])); P(f"   UNIFORM logM {lm} V 150: D {r['D'][0]:+.4f} {r['D'][1]:+.4f} {r['D'][2]:+.4f}; built fraction of the static phantom {r['R'][0]:+.2e} {r['R'][1]:+.2e} {r['R'][2]:+.2e}")
    r = run(f"{f}_m9_V150_hedgehog_coarse_q200")
    if r: FJ["reported"].append(dict(name="q_inf x 200 logM 9.0 V150", D=r["D"], S=r["S"])); P(f"   q_inf x 200, logM 9.0 V 150: D {r['D'][0]:+.4f} {r['D'][1]:+.4f} {r['D'][2]:+.4f}")
    FJ["verdict"] = V
    P(f"  VERDICT [{f}] (dwarfs 8.5-9.5 at 150 and 300 km/s, literal wind), AS FROZEN: {V}; six cells: {ws}")
    if V == "NOT EVALUABLE" and FJ.get("posthoc_A4_KA3_pass") and KA2 and not bad_cap:
        k1 = all(k["pass_"] for k in FJ["known"] if k["name"].startswith("KA1"))
        if k1 and len(six) == 6 and all(w_ == "SWEPT NEWTONIAN" for w_ in ws):
            FJ["posthoc_A4_reading"] = "ISOLATED DWARF SWEPT NEWTONIAN"
            P(f"  POST HOC A4 reading [{f}] (KA3 read on the medium grid): ISOLATED DWARF SWEPT NEWTONIAN")
J["wall_s_sum_graded_and_medium"] = float(sum(walls))
P(f"\nwind words (Stage A): THE ACTION'S WIND IS NOT v_pec (xfi1_stageA.out). Sum of run walls in the graded and medium HEDGEHOG runs: {sum(walls)/3600:.2f} h.")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.")
open(os.path.join(HERE, "xfi1.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE, "xfi1.json"), "w"), indent=1, default=float)
